/*
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Daniel Abele
*
* Contact: Martin J. Kuehn <Martin.Kuehn@DLR.de>
*
* Licensed under the Apache License, Version 2.0 (the "License");
* you may not use this file except in compliance with the License.
* You may obtain a copy of the License at
*
*     http://www.apache.org/licenses/LICENSE-2.0
*
* Unless required by applicable law or agreed to in writing, software
* distributed under the License is distributed on an "AS IS" BASIS,
* WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
* See the License for the specific language governing permissions and
* limitations under the License.
*/
#ifndef METAPOPULATION_MOBILITY_INSTANT_H
#define METAPOPULATION_MOBILITY_INSTANT_H

#include "memilio/compartments/simulation.h"
#include "memilio/epidemiology/contact_matrix.h"
#include "memilio/epidemiology/dynamic_npis.h"
#include "memilio/math/runge_kutta.h"
#include "memilio/math/eigen.h"
#include "memilio/math/euler.h"
#include "memilio/math/eigen_util.h"
#include "memilio/math/floating_point.h"
#include "memilio/mobility/graph_simulation.h"
#include "memilio/utils/compiler_diagnostics.h"
#include "memilio/utils/logging.h"
#include "memilio/utils/time_series.h"

#include <utility>
#include <vector>

namespace mio
{

/**
 * @brief Check whether a simulation can access the stages of the integration steps, which are required for the
 * stage-aligned Runge-Kutta scheme to compute the updated mobile populations (based on
 * https://doi.org/10.1016/j.matcom.2026.08.029).
 *
 * The idea is that the recorded stage values (obtained from integrating the total population) are reused when
 * computing the transition rates of the mobile populations. Therefore, the integrator needs to be accessible to check
 * whether the stages are recorded. A FlowSimulation integrates the accumulated flows, so its stage values are converted
 * to the population of the node first.
 * @tparam Sim A type that may or may not be a compartmental model simulation.
 * @tparam FP A floating point type, e.g., double.
 */
template <class Sim, typename FP>
concept SupportsStageAlignedMobility = requires(Sim& sim, const Sim& const_sim) {
    requires IsCompartmentalModel<typename Sim::Model, FP>;
    { sim.get_integrator_core() } -> std::convertible_to<OdeIntegratorCore<FP>&>;
    { const_sim.get_integrator_core() } -> std::convertible_to<const OdeIntegratorCore<FP>&>;
    { sim.get_model() } -> std::convertible_to<const typename Sim::Model&>;
};

/**
 * represents the simulation in one node of the graph.
 */
template <typename FP, class Sim>
class SimulationNode
{
public:
    using Simulation = Sim;

    template <class... Args>
    requires std::is_constructible_v<Sim, Args...> SimulationNode(Args&&... args)
        : m_simulation(std::forward<Args>(args)...)
        , m_last_state(m_simulation.get_result().get_last_value())
        , m_t0(m_simulation.get_result().get_last_time())
    {
    }

    /**
     * get the result of the simulation in this node.
     * @{
     */
    decltype(auto) get_result() const
    {
        return m_simulation.get_result();
    }
    decltype(auto) get_result()
    {
        return m_simulation.get_result();
    }
    /**@}*/

    /**
     * get the the simulation in this node.
     * @{
     */
    Sim& get_simulation()
    {
        return m_simulation;
    }
    const Sim& get_simulation() const
    {
        return m_simulation;
    }
    /**@}*/

    Eigen::Ref<const Eigen::VectorX<FP>> get_last_state() const
    {
        return m_last_state;
    }

    FP get_t0() const
    {
        return m_t0;
    }

    /**
     * @brief Advance the simulation of this node from t to t + dt.
     * If the integrator records the stages, its stage history is reset, so that it contains only the steps
     * from t to t + dt.
     * @param[in] t Current time.
     * @param[in] dt Time step to advance.
     * @param[in] args Further arguments for the advance function of the simulation, e.g., the feedback time step of a
     * FeedbackSimulation.
     */
    template <class... Args>
    void advance(FP t, FP dt, Args&&... args)
    {
        if constexpr (SupportsStageAlignedMobility<Sim, FP>) {
            if (has_stage_history()) {
                get_runge_kutta_core().reset_stage_history();
            }
        }
        m_simulation.advance(t + dt, std::forward<Args>(args)...);
        // the cached transition rates are from the previous stages. They are recomputed when required.
        m_stage_rates_computed = false;
        m_last_state           = m_simulation.get_result().get_last_value();
    }

    /// @brief Checks if the simulation integrates with an RKIntegratorCore that is recording the stages.
    bool has_stage_history() const
    {
        if constexpr (SupportsStageAlignedMobility<Sim, FP>) {
            auto rk_core = dynamic_cast<const RKIntegratorCore<FP>*>(&m_simulation.get_integrator_core());
            return rk_core && rk_core->is_recording_stages();
        }
        else {
            return false;
        }
    }

    /**
     * @brief Stages of the integration steps made in the last advance.
     */
    const RungeKuttaStageHistory<FP>& get_stage_history() const requires SupportsStageAlignedMobility<Sim, FP>
    {
        assert(has_stage_history());
        return get_runge_kutta_core().get_stage_history();
    }

    /**
     * @brief Advance a mobile population that is located in this node with the stage-aligned Runge-Kutta scheme.
     *
     * For flow models, the transition rates of each stage are computed once and reused for all mobile populations.
     * This requires that every flow has the structure: rate x source compartment, where the rate only depends on
     * the total population of the node (e.g., the force of infection).
     *
     * @param[in, out] mobile_population Mobile population at t_begin as input, at t_end as output.
     * @param[in] t_begin Time at which the mobile population arrived in this node.
     * @param[in] t_end Time at which the mobile population leaves this node.
     * @return True if the mobile population was advanced. False if the stages are not available.
     * Then the mobile population is not changed.
     */
    bool advance_mobile_population(Eigen::Ref<Eigen::VectorX<FP>> mobile_population, FP t_begin, FP t_end)
    {
        if constexpr (!SupportsStageAlignedMobility<Sim, FP>) {
            mio::unused(mobile_population, t_begin, t_end);
            return false;
        }
        else {
            if (!has_stage_history() || get_stage_history().empty()) {
                return false;
            }
            const auto& history    = get_stage_history();
            const size_t num_steps = history.get_num_steps();
            const FP t_last        = history.get_time(num_steps - 1) + history.get_step_size(num_steps - 1);
            if (!floating_point_equal<FP>(history.get_time(0), t_begin, 1e-10) ||
                !floating_point_equal<FP>(t_last, t_end, 1e-10)) {
                return false;
            }
            if constexpr (integrates_flows) {
                // the stage values are converted with the result at t_begin
                const auto& result = m_simulation.get_result();
                const auto first   = result.get_num_time_points() - 1 - static_cast<Eigen::Index>(num_steps);
                if (first < 0 || !floating_point_equal<FP>(result.get_time(first), t_begin, 1e-10)) {
                    return false;
                }
            }

            const auto& tableau           = history.get_tableau();
            const Eigen::Index num_stages = tableau.get_num_stages();
            const auto& model             = m_simulation.get_model();
            const bool use_rates          = compute_stage_rates(history);

            m_mobile_stage_derivatives.resize(mobile_population.size(), num_stages);
            for (size_t n = 0; n < num_steps; ++n) {
                const FP h          = history.get_step_size(n);
                m_mobile_step_start = mobile_population;
                for (Eigen::Index s = 0; s < num_stages; ++s) {
                    m_mobile_stage_value = m_mobile_step_start;
                    for (Eigen::Index r = 0; r < s; ++r) {
                        if (tableau.matrix(s, r) != FP(0)) {
                            m_mobile_stage_value += (h * tableau.matrix(s, r)) * m_mobile_stage_derivatives.col(r);
                        }
                    }
                    if (use_rates) {
                        apply_stage_rates(m_stage_rates[n].col(s), m_mobile_stage_value,
                                          m_mobile_stage_derivatives.col(s));
                    }
                    else {
                        model.eval_right_hand_side(get_stage_population(history, n, s), m_mobile_stage_value,
                                                   history.get_stage_time(n, s), m_mobile_stage_derivatives.col(s));
                    }
                }
                for (Eigen::Index s = 0; s < num_stages; ++s) {
                    if (tableau.weights[s] != FP(0)) {
                        mobile_population += (h * tableau.weights[s]) * m_mobile_stage_derivatives.col(s);
                    }
                }
            }
            return true;
        }
    }

private:
    /// @brief Whether the simulation integrates the accumulated flows instead of the compartments
    static constexpr bool integrates_flows = requires(Sim& sim) { sim.get_flows(); };

    /**
     * @brief Total population of the node in a recorded stage.
     * The stage values of a FlowSimulation are accumulated flows. As in FlowSimulation, they are converted to the
     * population using the result and the flows at the beginning of the last call to advance.
     * @param[in] history The stage history of the last call to advance.
     * @param[in] step Index of the step.
     * @param[in] stage Index of the stage.
     */
    Eigen::Ref<const Eigen::VectorX<FP>> get_stage_population(const RungeKuttaStageHistory<FP>& history, size_t step,
                                                              Eigen::Index stage)
    {
        if constexpr (integrates_flows) {
            const auto& result = m_simulation.get_result();
            const auto first   = result.get_num_time_points() - 1 - static_cast<Eigen::Index>(history.get_num_steps());
            m_flow_delta       = history.get_stage_values(step).col(stage) - m_simulation.get_flows().get_value(first);
            m_stage_population.resize(result.get_num_elements());
            m_simulation.get_model().get_derivatives(m_flow_delta, m_stage_population);
            m_stage_population += result.get_value(first);
            return m_stage_population;
        }
        else {
            return history.get_stage_values(step).col(stage);
        }
    }

    /**
     * @brief The integrator core of the simulation. Requires that it is an RKIntegratorCore.
     * @{
     */
    RKIntegratorCore<FP>& get_runge_kutta_core() requires SupportsStageAlignedMobility<Sim, FP>
    {
        return dynamic_cast<RKIntegratorCore<FP>&>(m_simulation.get_integrator_core());
    }
    const RKIntegratorCore<FP>& get_runge_kutta_core() const requires SupportsStageAlignedMobility<Sim, FP>
    {
        return dynamic_cast<const RKIntegratorCore<FP>&>(m_simulation.get_integrator_core());
    }
    /** @} */

    /**
     * @brief Compute the per-capita transition rates for each flow in all recorded stages.
     * @param[in] history The stage history of the last call to advance.
     * @return True if the rates are available in m_stage_rates.
     */
    bool compute_stage_rates(const RungeKuttaStageHistory<FP>& history)
    {
        using Model = typename Sim::Model;
        if constexpr (requires(const Model& m) { m.get_flow_source_target_indices(); }) {
            if (m_stage_rates_computed) {
                return true;
            }
            const auto& model             = m_simulation.get_model();
            const size_t num_steps        = history.get_num_steps();
            const Eigen::Index num_stages = history.get_tableau().get_num_stages();
            if (m_flow_indices.empty()) {
                for (const auto& [source, target] : model.get_flow_source_target_indices()) {
                    m_flow_indices.emplace_back(static_cast<Eigen::Index>(source), static_cast<Eigen::Index>(target));
                }
                m_ones = Eigen::VectorX<FP>::Ones(m_simulation.get_result().get_num_elements());
            }
            const auto num_flows = static_cast<Eigen::Index>(m_flow_indices.size());

            if (m_stage_rates.size() < num_steps) {
                m_stage_rates.resize(num_steps);
            }
            for (size_t n = 0; n < num_steps; ++n) {
                auto& rates = m_stage_rates[n];
                rates.setZero(num_flows, num_stages);
                for (Eigen::Index s = 0; s < num_stages; ++s) {
                    model.get_flows(get_stage_population(history, n, s), m_ones, history.get_stage_time(n, s),
                                    rates.col(s));
                }
            }
            m_stage_rates_computed = true;
            return true;
        }
        else {
            return false;
        }
    }

    /**
     * @brief Compute the derivative of a (sub)population from per-capita transition rates.
     * @param[in] rates Per-capita transition rate of each flow.
     * @param[in] y The (sub)population.
     * @param[out] dydt The derivative of y.
     */
    void apply_stage_rates(Eigen::Ref<const Eigen::VectorX<FP>> rates, Eigen::Ref<const Eigen::VectorX<FP>> y,
                           Eigen::Ref<Eigen::VectorX<FP>> dydt) const
    {
        dydt.setZero();
        for (size_t i = 0; i < m_flow_indices.size(); ++i) {
            const auto [source, target] = m_flow_indices[i];
            const FP flow               = rates[static_cast<Eigen::Index>(i)] * y[source];
            dydt[source] -= flow;
            dydt[target] += flow;
        }
    }

    Sim m_simulation;
    Eigen::VectorX<FP> m_last_state;
    FP m_t0;
    std::vector<Eigen::MatrixX<FP>> m_stage_rates; ///< Per-capita rates per flow (rows) and stage (cols) of each step.
    bool m_stage_rates_computed = false; ///< Whether m_stage_rates belongs to the last call to advance.
    std::vector<std::pair<Eigen::Index, Eigen::Index>> m_flow_indices; ///< Source and target compartment per flow.
    Eigen::VectorX<FP> m_ones; ///< Population with one individual per compartment, used to compute rates.
    Eigen::MatrixX<FP> m_mobile_stage_derivatives; ///< Workspace for the stage derivatives of a mobile population.
    Eigen::VectorX<FP> m_mobile_stage_value; ///< Workspace for a stage value of a mobile population.
    Eigen::VectorX<FP> m_mobile_step_start; ///< Workspace for the value of a mobile population at a step start.
    Eigen::VectorX<FP> m_flow_delta; ///< Workspace for the flows of a stage relative to t_begin (FlowSimulation).
    Eigen::VectorX<FP> m_stage_population; ///< Workspace for the population of a stage (FlowSimulation).
};

/**
 * time dependent mobility coefficients.
 */
template <typename FP>
using MobilityCoefficients = DampingMatrixExpression<FP, VectorDampings<FP>>;

/**
 * sum of time dependent mobility coefficients.
 * differentiate between sources of mobility.
 */
template <typename FP>
using MobilityCoefficientGroup = DampingMatrixExpressionGroup<FP, MobilityCoefficients<FP>>;

/**
 * parameters that influence mobility.
 * @tparam FP the underlying floating point type, e.g., double
 */
template <typename FP>
class MobilityParameters
{
public:
    /**
     * constructor from mobility coefficients.
     * @param coeffs mobility coefficients
     */
    MobilityParameters(const MobilityCoefficientGroup<FP>& coeffs)
        : m_coefficients(coeffs)
        , m_saved_compartment_indices(0)
    {
    }

    /**
     * constructor from mobility coefficients.
     * @param coeffs mobility coefficients
     */
    MobilityParameters(const Eigen::VectorX<FP>& coeffs)
        : m_coefficients({MobilityCoefficients<FP>(coeffs)})
        , m_saved_compartment_indices(0)
    {
    }

    /**
     * @brief Constructor for initializing mobility parameters with coefficients from type `MobilityCoefficientGroup`
     * and specific save indices.
     *
     * @param[in] coeffs A group of mobility coefficients represented by a `MobilityCoefficientGroup` object, defining
     * how individuals move between nodes.
     * @param[in] save_indices A 2D vector of indices. The outer vector represents different sets of compartments.
     * Each inner vector represents a set of compartments whose data will be saved in the member `m_mobility_results`
     * of the `MobilityEdge` class during the simulation using the `add_mobility_result_time_point` function.
     */
    MobilityParameters(const MobilityCoefficientGroup<FP>& coeffs, const std::vector<std::vector<size_t>>& save_indices)
        : m_coefficients(coeffs)
        , m_saved_compartment_indices(save_indices)
    {
    }

    /**
     * @brief Constructor for initializing mobility parameters with coefficients from an Eigen Vector
     * and specific save indices.
     *
     * @param[in] coeffs An `Eigen::VectorX<FP>` containing mobility coefficients.
     * @param[in] save_indices A 2D vector of indices. The outer vector represents different sets of compartments.
     * Each inner vector represents a set of compartments whose data will be saved in the member `m_mobility_results`
     * of the `MobilityEdge` class during the simulation using the `add_mobility_result_time_point` function.
     */
    MobilityParameters(const Eigen::VectorX<FP>& coeffs, const std::vector<std::vector<size_t>>& save_indices)
        : m_coefficients({MobilityCoefficients<FP>(coeffs)})
        , m_saved_compartment_indices(save_indices)
    {
    }

    /**
     * equality comparison operators
     */
    //@{
    bool operator==(const MobilityParameters& other) const
    {
        return m_coefficients == other.m_coefficients;
    }
    bool operator!=(const MobilityParameters& other) const
    {
        return m_coefficients != other.m_coefficients;
    }
    //@}

    /**
     * Get/Setthe mobility coefficients.
     * The coefficients represent the (time-dependent) percentage of people moving
     * from one node to another by age and infection compartment.
     * @{
     */
    /**
     * @return the mobility coefficients.
     */
    const MobilityCoefficientGroup<FP>& get_coefficients() const
    {
        return m_coefficients;
    }
    MobilityCoefficientGroup<FP>& get_coefficients()
    {
        return m_coefficients;
    }
    /**
     * @param coeffs the mobility coefficients.
     */
    void set_coefficients(const MobilityCoefficientGroup<FP>& coeffs)
    {
        m_coefficients = coeffs;
    }

    /**
     * @brief Get the indices of compartments to be saved during mobility.
     *
     * This function returns a reference to the vector of `m_saved_compartment_indices`, which specifies the groups of
     * compartments that are saved in the member `m_mobility_results` of the `MobilityEdge` class during the simulation
     * using the `add_mobility_result_time_point` function.
     *
     * @return A reference to the 2D vector containing indices of compartments to be saved. The outer vector represents different sets of compartments.
     * Each inner vector represents a group of compartments defined by indices.
     */
    const auto& get_save_indices() const
    {
        return m_saved_compartment_indices;
    }

    /**
     * Get/Set dynamic NPIs that are implemented when relative infections exceed thresholds.
     * This feature is optional. The simulation model needs to overload the get_infected_relative function.
     * @{
     */
    /**
     * @return dynamic NPIs for relative infections.
     */
    const DynamicNPIs<FP>& get_dynamic_npis_infected() const
    {
        return m_dynamic_npis;
    }
    DynamicNPIs<FP>& get_dynamic_npis_infected()
    {
        return m_dynamic_npis;
    }
    /**
     * @param v dynamic NPIs for relative infections.
     */
    void set_dynamic_npis_infected(const DynamicNPIs<FP>& v)
    {
        m_dynamic_npis = v;
    }
    /** @} */

    /**
     * serialize this.
     * @see mio::serialize
     */
    template <class IOContext>
    void serialize(IOContext& io) const
    {
        auto obj = io.create_object("MobilityParameters");
        obj.add_element("Coefficients", m_coefficients);
        obj.add_element("DynamicNPIs", m_dynamic_npis);
    }

    /**
     * deserialize an object of this class.
     * @see mio::deserialize
     */
    template <class IOContext>
    static IOResult<MobilityParameters> deserialize(IOContext& io)
    {
        auto obj = io.expect_object("MobilityParameters");
        auto c   = obj.expect_element("Coefficients", Tag<MobilityCoefficientGroup<FP>>{});
        auto d   = obj.expect_element("DynamicNPIs", Tag<DynamicNPIs<FP>>{});
        return apply(
            io,
            [](auto&& c_, auto&& d_) {
                MobilityParameters params(c_);
                params.set_dynamic_npis_infected(d_);
                return params;
            },
            c, d);
    }

private:
    MobilityCoefficientGroup<FP> m_coefficients; //one per group and compartment
    DynamicNPIs<FP> m_dynamic_npis;
    std::vector<std::vector<size_t>> m_saved_compartment_indices; // groups of indices from compartments to save
};

/**
 * represents the mobility between two nodes.
 */
template <typename FP>
class MobilityEdge
{
public:
    /**
     * @brief Create edge with coefficients.
     * @param coeffs % of people in each group and compartment that change node in each time step.
     */
    MobilityEdge(const MobilityParameters<FP>& params)
        : m_parameters(params)
        , m_mobile_population(params.get_coefficients().get_shape().rows())
        , m_return_times(0)
        , m_return_mobile_population(false)
        , m_saved_compartment_indices(params.get_save_indices())
        , m_mobility_results(m_saved_compartment_indices.size() + 1)
    {
    }

    /**
     * @brief Create edge with coefficients.
     *
     * @param[in] coeffs An `Eigen::VectorX<FP>` representing the percentage of people in each group and compartment
     * that change nodes in each time step.
     */
    MobilityEdge(const Eigen::VectorX<FP>& coeffs)
        : m_parameters(coeffs)
        , m_mobile_population(coeffs.rows())
        , m_return_times(0)
        , m_return_mobile_population(false)
        , m_saved_compartment_indices(0)
        , m_mobility_results(m_saved_compartment_indices.size() + 1)
    {
    }

    /**
     * @brief Create edge with coefficients as MobilityParameters object and a 2D vector of indices which determine which compartments are saved.
     *
     * @param[in] params A `MobilityParameters` object representing the percentage of people in each group and compartment
     * that change nodes in each time step.
     * @param[in] save_indices A 2D vector of indices. The outer vector represents different sets of compartments.
     * Each inner vector represents a group of indices to be saved.
     */
    MobilityEdge(const MobilityParameters<FP>& params, const std::vector<std::vector<size_t>>& save_indices)
        : m_parameters(params)
        , m_mobile_population(params.get_coefficients().get_shape().rows())
        , m_return_times(0)
        , m_return_mobile_population(false)
        , m_saved_compartment_indices(save_indices)
        , m_mobility_results(m_saved_compartment_indices.size() + 1)
    {
    }

    /**
     * @brief Create edge with coefficients and a 2D vector of indices which determine which compartments are saved.
     *
     * @param[in] coeffs An `Eigen::VectorX<FP>` representing the percentage of people in each group and compartment that migrate
     * in each time step.
     * @param[in] save_indices A 2D vector of indices. The outer vector represents different sets of compartments, while each
     * inner vector represents a group of indices for compartments to be saved.
     */
    MobilityEdge(const Eigen::VectorX<FP>& coeffs, const std::vector<std::vector<size_t>>& save_indices)
        : m_parameters(coeffs)
        , m_mobile_population(coeffs.rows())
        , m_return_times(0)
        , m_return_mobile_population(false)
        , m_saved_compartment_indices(save_indices)
        , m_mobility_results(m_saved_compartment_indices.size() + 1)
    {
    }

    /**
     * get the mobility parameters.
     */
    const MobilityParameters<FP>& get_parameters() const
    {
        return m_parameters;
    }

    /**
     * @brief Get the count of commuters in selected compartments, along with the total number of commuters.
     *
     * @return A reference to the TimeSeries object representing the mobility results.
     * @{
     */
    TimeSeries<FP>& get_mobility_results()
    {
        return m_mobility_results;
    }
    const TimeSeries<FP>& get_mobility_results() const
    {
        return m_mobility_results;
    }
    /** @} */

    /**
     * @brief Compute mobility from node_from to node_to.
     * Mobility is based on coefficients.
     * The mobile population is added to the current state of node_to, subtracted from node_from.
     * On return, the mobile population (adjusted for infections) is subtracted from node_to, added to node_from.
     * If node_to integrates with an RKIntegratorCore that records stages, the mobile population is advanced with the
     * stage-aligned Runge-Kutta scheme. Otherwise, the change is approximated by one auxiliary explicit Euler step.
     * @param t current time
     * @param dt last time step (fixed to 0.5 for mobility model)
     * @param node_from node that people changed from, return to
     * @param node_to node that people changed to, return from
     */
    template <class Sim>
    void apply_mobility(FP t, FP dt, SimulationNode<FP, Sim>& node_from, SimulationNode<FP, Sim>& node_to);

private:
    MobilityParameters<FP> m_parameters;
    TimeSeries<FP> m_mobile_population;
    TimeSeries<FP> m_return_times;
    bool m_return_mobile_population;
    FP m_t_last_dynamic_npi_check                   = -std::numeric_limits<FP>::infinity();
    std::pair<FP, SimulationTime<FP>> m_dynamic_npi = {-std::numeric_limits<FP>::max(), SimulationTime<FP>(0)};
    std::vector<std::vector<size_t>> m_saved_compartment_indices; // groups of indices from compartments to save
    TimeSeries<FP> m_mobility_results; // save results from edges + entry for the total number of commuters

    /**
     * @brief Computes a condensed version of `m_mobile_population` and stores it in `m_mobility_results`.
     *
     * The `m_mobility_results` then only contains commuters with infection states `InfectedNoSymptoms` and
     * `InfectedSymptoms`. Additionally, the total number of commuters is stored in the last entry of `m_mobility_results`.
     *
     * @param[in] t The current time.
     */
    void add_mobility_result_time_point(const FP t);
};

template <typename FP>
void MobilityEdge<FP>::add_mobility_result_time_point(const FP t)
{
    const size_t save_indices_size = this->m_saved_compartment_indices.size();
    if (save_indices_size > 0) {
        const auto& last_value = m_mobile_population.get_last_value();

        Eigen::VectorX<FP> condensed_values = Eigen::VectorX<FP>::Zero(save_indices_size + 1);

        // sum up the values of m_saved_compartment_indices for each group (e.g. Age groups)
        for (size_t i = 0; i < save_indices_size; ++i) {
            FP sum = 0.0;
            for (auto index : this->m_saved_compartment_indices[i]) {
                sum += last_value[index];
            }
            condensed_values[i] = sum;
        }

        // the last value is the sum of commuters
        condensed_values[save_indices_size] = m_mobile_population.get_last_value().sum();

        // Move the condensed values to the m_mobility_results time series
        m_mobility_results.add_time_point(t, std::move(condensed_values));
    }
}

/**
 * @brief Adjust number of people that changed node when they return according to the model.
 * E.g. during the time in the other node, some people who left as susceptible will return exposed.
 * Implemented for general compartmentmodel simulations, overload for your custom model if necessary
 * so that it can be found with argument-dependent lookup, i.e. in the same namespace as the model.
 * @param[inout] mobile_population number of people that changed node as input, number of people that return as output
 * @param params parameters of model in the node that the people changed to.
 * @param total total population in the node that the people changed to.
 * @param t time of mobility
 * @param dt time between mobility and return
 */
template <typename FP, IsCompartmentalModelSimulation<FP> Sim>
void calculate_mobility_returns(Eigen::Ref<typename TimeSeries<FP>::Vector> mobile_population, const Sim& sim,
                                Eigen::Ref<const typename TimeSeries<FP>::Vector> total, FP t, FP dt)
{
    auto y0 = mobile_population.eval();
    auto y1 = mobile_population;
    EulerIntegratorCore<FP>().step(
        [&](auto&& y, auto&& t_, auto&& dydt) {
            sim.get_model().get_derivatives(total, y, t_, dydt);
        },
        y0, t, dt, y1);
}

/**
 * @brief Get the percentage of infected people of the total population in the node.
 * If dynamic NPIs are enabled, there needs to be an overload of get_infections_relative(model, y)
 * for the Model type that can be found with argument-dependent lookup. Ideally define get_infections_relative
 * in the same namespace as the Model type.
 * @param node a node of a mobility graph.
 * @param y the current value of the simulation.
 * @param t the current simulation time
 */
template <typename FP, class Sim>
FP get_infections_relative(const SimulationNode<FP, Sim>& node, FP t, const Eigen::Ref<const Eigen::VectorX<FP>>& y)
{
    if constexpr (requires { get_infections_relative<FP>(node.get_simulation(), t, y); }) {
        return get_infections_relative<FP>(node.get_simulation(), t, y);
    }
    else {
        mio::unused(node, t, y);
        mio::log_debug("get_infections_relative called without specialization for this simulation type. "
                       "Implement an overload in your model if you intend to use dynamic NPIs.");
        return FP{0};
    }
}

/**
 * @brief Get an additional mobility factor.
 * The absolute mobility for each compartment is computed by c_i * y_i * f_i, wher c_i is the coefficient set in
 * MobilityParameters, y_i is the current compartment population, f_i is the factor returned by this function.
 * This factor is optional, default 1.0. If you need to adjust mobility in that way, overload get_mobility_factors(model, t, y)
 * for your Model type so that can be found with argument-dependent lookup.
 * @param node a node of a mobility graph.
 * @param y the current value of the simulation.
 * @param t the current simulation time
 * @return a vector expression, same size as y, with the factor for each compartment.
 */
template <typename FP, class Sim>
auto get_mobility_factors(const SimulationNode<FP, Sim>& node, FP t, const Eigen::Ref<const Eigen::VectorX<FP>>& y)
{
    if constexpr (requires { get_mobility_factors<FP>(node.get_simulation(), t, y); }) {
        return get_mobility_factors<FP>(node.get_simulation(), t, y);
    }
    else {
        mio::unused(node, t);
        mio::log_debug("get_mobility_factors called without specialization for this simulation type. "
                       "Using default mobility factor (1.0) for all compartments.");
        return Eigen::VectorX<FP>::Ones(y.rows());
    }
}

/**
 * @brief Test persons when moving from their source node.
 * May transfer persons between compartments, e.g., if an infection was detected.
 * This feature is optional, default implementation does nothing.
 * In order to support this feature for your model, implement a test_commuters overload
 * that can be found with argument-dependent lookup.
 * @param node a node of a mobility graph.
 * @param mobile_population mutable reference to vector of persons per compartment that change nodes.
 * @param t the current simulation time.
 */
template <typename FP, class Sim>
void test_commuters(SimulationNode<FP, Sim>& node, Eigen::Ref<Eigen::VectorX<FP>> mobile_population, FP time)
{
    if constexpr (requires { test_commuters<FP>(node.get_simulation(), mobile_population, time); }) {
        test_commuters<FP>(node.get_simulation(), mobile_population, time);
    }
    else {
        mio::unused(node, mobile_population, time);
        mio::log_debug("test_commuters called without specialization for this simulation type. "
                       "Implement an overload in your model if you intend to use commuter testing.");
    }
}

template <typename FP>
template <class Sim>
void mio::MobilityEdge<FP>::apply_mobility(FP t, FP dt, SimulationNode<FP, Sim>& node_from,
                                           SimulationNode<FP, Sim>& node_to)
{
    auto& dyn_npis = m_parameters.get_dynamic_npis_infected();
    if (dyn_npis.get_thresholds().size() > 0) {
        auto inf_rel =
            get_infections_relative<FP>(node_from, t, node_from.get_last_state()) * dyn_npis.get_base_value();
        auto exceeded_threshold = dyn_npis.get_max_exceeded_threshold(inf_rel);
        const bool npi_expired = floating_point_greater_equal(t, FP(m_dynamic_npi.second), 1e-10);
        if (exceeded_threshold != dyn_npis.get_thresholds().end() &&
            (exceeded_threshold->first > m_dynamic_npi.first || npi_expired)) {
            //old NPI was weaker or is expired
            auto t_end    = SimulationTime<FP>(t + dyn_npis.get_duration().get());
            m_dynamic_npi = std::make_pair(exceeded_threshold->first, t_end);
            implement_dynamic_npis<FP>(m_parameters.get_coefficients(), exceeded_threshold->second,
                                       SimulationTime<FP>(t), t_end, [this](auto& g) {
                                           return make_mobility_damping_vector<FP>(
                                               m_parameters.get_coefficients().get_shape(), g);
                                       });
        }
    }

    //returns
    for (Eigen::Index i = m_return_times.get_num_time_points() - 1; i >= 0; --i) {
        if (m_return_times.get_time(i) <= t) {
            const FP t_departure = m_mobile_population.get_time(i);
            // use the stage-aligned scheme if node_to records its stages, otherwise one auxiliary explicit Euler step
            if (!node_to.advance_mobile_population(m_mobile_population[i], t_departure, t)) {
                auto v0 = find_value_reverse<FP>(node_to.get_result(), t_departure, 1e-10, 1e-10);
                assert(v0 != node_to.get_result().rend() && "unexpected error.");
                calculate_mobility_returns<FP>(m_mobile_population[i], node_to.get_simulation(), *v0, t_departure, dt);
            }

            // fix rare negative compartments (mainly from the auxiliary Euler step) using the largest compartment
            // of the age group
            Eigen::VectorX<FP> remaining_after_return =
                (node_to.get_result().get_last_value() - m_mobile_population[i]).eval();
            for (Eigen::Index j = 0; j < node_to.get_result().get_last_value().size(); ++j) {
                if (remaining_after_return(j) < 0) {
                    auto num_comparts = (Eigen::Index)Sim::Model::Compartments::Count;
                    auto group        = Eigen::Index(j / num_comparts);
                    auto compart      = j % num_comparts;
                    log(remaining_after_return(j) < -1e-3 ? LogLevel::warn : LogLevel::info,
                        "Underflow during mobility returns at time {}, compartment {}, age group {}: {}", t, compart,
                        group, remaining_after_return(j));
                    Eigen::Index max_index;
                    slice(remaining_after_return, {group * num_comparts, num_comparts}).maxCoeff(&max_index);
                    log_info("Transferring to compartment {}", max_index);
                    max_index += group * num_comparts;
                    m_mobile_population[i](max_index) -= remaining_after_return(j);
                    m_mobile_population[i](j) += remaining_after_return(j);
                }
            }
            node_from.get_result().get_last_value() += m_mobile_population[i];
            node_to.get_result().get_last_value() -= m_mobile_population[i];
            add_mobility_result_time_point(t);
            m_mobile_population.remove_time_point(i);
            m_return_times.remove_time_point(i);
        }
    }

    if (!m_return_mobile_population &&
        (m_parameters.get_coefficients().get_matrix_at(SimulationTime<FP>(t)).array() > 0.0).any()) {
        //normal daily mobility
        m_mobile_population.add_time_point(
            t, (node_from.get_last_state().array() *
                m_parameters.get_coefficients().get_matrix_at(SimulationTime<FP>(t)).array() *
                get_mobility_factors<FP>(node_from, t, node_from.get_last_state()).array())
                   .matrix());
        m_return_times.add_time_point(t + dt);

        test_commuters<FP>(node_from, m_mobile_population.get_last_value(), t);

        node_to.get_result().get_last_value() += m_mobile_population.get_last_value();
        node_from.get_result().get_last_value() -= m_mobile_population.get_last_value();

        add_mobility_result_time_point(t);
    }
    m_return_mobile_population = !m_return_mobile_population;
}

/**
 * edge functor for mobility-based simulation.
 * @see SimulationNode::advance
 */
template <typename FP, class Sim>
void advance_model(FP t, FP dt, SimulationNode<FP, Sim>& node)
{
    node.advance(t, dt);
}

/**
 * edge functor for mobility-based simulation.
 * @see MobilityEdge::apply_mobility
 */
template <typename FP, class Sim>
void apply_mobility(FP t, FP dt, MobilityEdge<FP>& mobilityEdge, SimulationNode<FP, Sim>& node_from,
                    SimulationNode<FP, Sim>& node_to)
{
    mobilityEdge.apply_mobility(t, dt, node_from, node_to);
}

/**
 * @brief Create a mobility-based simulation.
 * After every second time step, for each edge a portion of the population corresponding to the coefficients of the edge
 * changes from one node to the other. In the next timestep, the mobile population returns to their "home" node.
 * Returns are adjusted based on the development in the target node. If the node simulations integrate with an
 * RKIntegratorCore that records stages, the returning population is computed with the stage-aligned Runge-Kutta scheme,
 * otherwise it is approximated by one auxiliary explicit Euler step.
 * @param t0 start time of the simulation
 * @param dt time step between mobility
 * @param graph set up for mobility-based simulation
 * @{
 */
template <typename FP, class Sim>
GraphSimulation<FP, Graph<SimulationNode<FP, Sim>, MobilityEdge<FP>>, FP, FP,
                void (*)(FP, FP, mio::MobilityEdge<FP>&, mio::SimulationNode<FP, Sim>&, mio::SimulationNode<FP, Sim>&),
                void (*)(FP, FP, mio::SimulationNode<FP, Sim>&)>
make_mobility_sim(FP t0, FP dt, const Graph<SimulationNode<FP, Sim>, MobilityEdge<FP>>& graph)
{
    return make_graph_sim<FP>(
        t0, dt, graph, static_cast<void (*)(FP, FP, SimulationNode<FP, Sim>&)>(&advance_model<FP, Sim>),
        static_cast<void (*)(FP, FP, MobilityEdge<FP>&, SimulationNode<FP, Sim>&, SimulationNode<FP, Sim>&)>(
            &apply_mobility<FP>));
}

template <typename FP, class Sim>
GraphSimulation<FP, Graph<SimulationNode<FP, Sim>, MobilityEdge<FP>>, FP, FP,
                void (*)(FP, FP, mio::MobilityEdge<FP>&, mio::SimulationNode<FP, Sim>&, mio::SimulationNode<FP, Sim>&),
                void (*)(FP, FP, mio::SimulationNode<FP, Sim>&)>
make_mobility_sim(FP t0, FP dt, Graph<SimulationNode<FP, Sim>, MobilityEdge<FP>>&& graph)
{
    return make_graph_sim<FP>(
        t0, dt, std::move(graph), static_cast<void (*)(FP, FP, SimulationNode<FP, Sim>&)>(&advance_model<FP, Sim>),
        static_cast<void (*)(FP, FP, MobilityEdge<FP>&, SimulationNode<FP, Sim>&, SimulationNode<FP, Sim>&)>(
            &apply_mobility<FP>));
}

/** @} */

/**
 * @brief Create a graph simulation without mobility.
 *
 * Note that we set the time step of the graph simulation to infinity since we do not require any exchange between the
 * nodes. Hence, in each node, the simulation runs until tmax when advancing the simulation without interruption.
 *
 * @param t0 Start time of the simulation.
 * @param graph Set up for graph-based simulation.
 * @{
 */
template <typename FP, class Sim>
auto make_no_mobility_sim(FP t0, Graph<SimulationNode<FP, Sim>, MobilityEdge<FP>>& graph)
{
    using GraphSim = GraphSimulation<FP, Graph<SimulationNode<FP, Sim>, MobilityEdge<FP>>, FP, FP,
                                     void (*)(FP, FP, mio::MobilityEdge<FP>&, mio::SimulationNode<FP, Sim>&,
                                              mio::SimulationNode<FP, Sim>&),
                                     void (*)(FP, FP, mio::SimulationNode<FP, Sim>&)>;
    return GraphSim(t0, std::numeric_limits<FP>::infinity(), graph, &advance_model<FP, Sim>,
                    [](FP, FP, MobilityEdge<FP>&, SimulationNode<FP, Sim>&, SimulationNode<FP, Sim>&) {});
}

template <typename FP, class Sim>
auto make_no_mobility_sim(FP t0, Graph<SimulationNode<FP, Sim>, MobilityEdge<FP>>&& graph)
{
    using GraphSim = GraphSimulation<FP, Graph<SimulationNode<FP, Sim>, MobilityEdge<FP>>, FP, FP,
                                     void (*)(FP, FP, mio::MobilityEdge<FP>&, mio::SimulationNode<FP, Sim>&,
                                              mio::SimulationNode<FP, Sim>&),
                                     void (*)(FP, FP, mio::SimulationNode<FP, Sim>&)>;
    return GraphSim(t0, std::numeric_limits<FP>::infinity(), std::move(graph), &advance_model<FP, Sim>,
                    [](FP, FP, MobilityEdge<FP>&, SimulationNode<FP, Sim>&, SimulationNode<FP, Sim>&) {});
}

/** @} */

} // namespace mio

#endif //METAPOPULATION_MOBILITY_INSTANT_H
