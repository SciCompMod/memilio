/* 
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Henrik Zunker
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

#include "memilio/compartments/flow_simulation.h"
#include "memilio/compartments/simulation.h"
#include "memilio/math/runge_kutta.h"
#include "memilio/mobility/metapopulation_mobility_instant.h"
#include "ode_seir/model.h"
#include "ode_sir/model.h"

#include "gtest/gtest.h"

#include <memory>
#include <string>
#include <vector>

namespace
{

using Tableau = mio::Tableau<double>;

struct RungeKuttaMethod {
    std::string name;
    Tableau tab;
};

std::vector<RungeKuttaMethod> get_methods()
{
    return {{"explicit Euler", Tableau::explicit_euler()},
            {"midpoint", Tableau::midpoint()},
            {"Kutta 3", Tableau::kutta3()},
            {"classical RK4", Tableau::classical_rk4()},
            {"adaptive RKF45", Tableau()}};
}

/// RKIntegratorCore for the given method that records its stages.
std::unique_ptr<mio::RKIntegratorCore<double>> make_recording_core(const RungeKuttaMethod& method)
{
    auto core = std::make_unique<mio::RKIntegratorCore<double>>(method.tab);
    core->set_rel_tolerance(1e-8); // more than one adaptive step per interval
    core->set_stage_recording(true);
    return core;
}

mio::oseir::Model<double> make_seir_model(size_t num_groups, double scale = 1.0)
{
    using IS = mio::oseir::InfectionState;
    mio::oseir::Model<double> model(static_cast<int>(num_groups));
    for (size_t g = 0; g < num_groups; ++g) {
        const auto age                                                                    = mio::AgeGroup(g);
        model.populations[{age, IS::Susceptible}]                                         = scale * (9000. + 100. * g);
        model.populations[{age, IS::Exposed}]                                             = scale * (300. + 50. * g);
        model.populations[{age, IS::Infected}]                                            = scale * (200. - 20. * g);
        model.populations[{age, IS::Recovered}]                                           = scale * (100. + 10. * g);
        model.parameters.get<mio::oseir::TimeExposed<double>>()[age]                      = 2.0 + 0.1 * g;
        model.parameters.get<mio::oseir::TimeInfected<double>>()[age]                     = 3.0 + 0.2 * g;
        model.parameters.get<mio::oseir::TransmissionProbabilityOnContact<double>>()[age] = 0.2 + 0.05 * g;
    }
    auto& contacts = model.parameters.get<mio::oseir::ContactPatterns<double>>().get_cont_freq_mat();
    contacts[0].get_baseline().setConstant(3.0);
    contacts[0].get_baseline().diagonal().array() += 5.0;
    // damping in the middle of the integration interval, so that transition rates depend on the stage times
    contacts[0].add_damping(0.4, mio::SimulationTime<double>(2.2));
    return model;
}

mio::osir::Model<double> make_sir_model(size_t num_groups)
{
    using IS = mio::osir::InfectionState;
    mio::osir::Model<double> model(static_cast<int>(num_groups));
    for (size_t g = 0; g < num_groups; ++g) {
        const auto age                                                                   = mio::AgeGroup(g);
        model.populations[{age, IS::Susceptible}]                                        = 9000. + 100. * g;
        model.populations[{age, IS::Infected}]                                           = 500. - 50. * g;
        model.populations[{age, IS::Recovered}]                                          = 100. + 10. * g;
        model.parameters.get<mio::osir::TimeInfected<double>>()[age]                     = 3.0 + 0.2 * g;
        model.parameters.get<mio::osir::TransmissionProbabilityOnContact<double>>()[age] = 0.2 + 0.05 * g;
    }
    mio::ContactMatrixGroup<double>& contacts = model.parameters.get<mio::osir::ContactPatterns<double>>();
    contacts[0].get_baseline().setConstant(3.0);
    contacts[0].get_baseline().diagonal().array() += 5.0;
    contacts[0].add_damping(0.4, mio::SimulationTime<double>(2.2));
    return model;
}

/// Shares of the total population that are mobile, different for each compartment.
Eigen::VectorXd mobile_shares(Eigen::Index size)
{
    return Eigen::VectorXd::LinSpaced(size, 0.05, 0.6);
}

/**
 * @brief Integrate the residents and a mobile population in one node as a single ODE system, i.e., the standard
 * Lagrangian formulation, using the same Runge-Kutta steps as recorded in a stage history.
 */
template <class Model>
void integrate_lagrangian(const Model& model, const mio::RungeKuttaStageHistory<double>& history,
                          Eigen::VectorXd& residents, Eigen::VectorXd& mobile)
{
    auto tab = history.get_tableau();
    tab.embedded_weights.resize(0); // fixed steps, to repeat the recorded step sizes
    mio::RKIntegratorCore<double> core(tab);
    const Eigen::Index n = residents.size();
    auto f = [&model, n](Eigen::Ref<const Eigen::VectorXd> z, double t, Eigen::Ref<Eigen::VectorXd> dzdt) {
        const Eigen::VectorXd total = z.head(n) + z.tail(n);
        model.eval_right_hand_side(total, z.head(n), t, dzdt.head(n));
        model.eval_right_hand_side(total, z.tail(n), t, dzdt.tail(n));
    };
    Eigen::VectorXd z(2 * n), z_next(2 * n);
    z << residents, mobile;
    for (size_t step = 0; step < history.get_num_steps(); ++step) {
        double t = history.get_time(step);
        double h = history.get_step_size(step);
        core.step(f, z, t, h, z_next);
        z = z_next;
    }
    residents = z.head(n);
    mobile    = z.tail(n);
}

/**
 * @brief Check that the stage-aligned mobile population equals the solution of the Lagrangian formulation.
 */
template <class Sim>
void check_stage_aligned_node(const typename Sim::Model& model)
{
    const double t0 = 2.0, dt = 0.5;
    for (const auto& method : get_methods()) {
        SCOPED_TRACE(method.name);
        mio::SimulationNode<double, Sim> node(model, t0, 0.1);
        node.get_simulation().set_integrator_core(make_recording_core(method));

        const Eigen::VectorXd total = model.get_initial_values();
        Eigen::VectorXd mobile      = total.cwiseProduct(mobile_shares(total.size()));
        Eigen::VectorXd residents   = total - mobile;

        node.advance(t0, dt);
        ASSERT_TRUE(node.has_stage_history());
        ASSERT_GT(node.get_stage_history().get_num_steps(), size_t(1));

        Eigen::VectorXd mobile_stage_aligned = mobile;
        ASSERT_TRUE(node.advance_mobile_population(mobile_stage_aligned, t0, t0 + dt));
        // further mobile populations reuse the transition rates of the stages
        Eigen::VectorXd mobile_reused_rates = mobile;
        ASSERT_TRUE(node.advance_mobile_population(mobile_reused_rates, t0, t0 + dt));
        EXPECT_EQ(mobile_reused_rates, mobile_stage_aligned);

        integrate_lagrangian(model, node.get_stage_history(), residents, mobile);
        EXPECT_GT((mobile - total.cwiseProduct(mobile_shares(total.size()))).lpNorm<Eigen::Infinity>(), 1.0);
        EXPECT_LT((mobile_stage_aligned - mobile).lpNorm<Eigen::Infinity>(), 1e-10);
        EXPECT_LT((node.get_last_state() - residents - mobile).cwiseAbs().maxCoeff(), 1e-9);
    }
}

/// Simulation without an integrator core, which does not provide stages.
class ConstantSimulation
{
public:
    ConstantSimulation(const Eigen::VectorXd& y0, double t0)
        : m_result(t0, y0)
    {
    }
    void advance(double t)
    {
        const Eigen::VectorXd y = m_result.get_last_value();
        m_result.add_time_point(t, y);
    }
    mio::TimeSeries<double>& get_result()
    {
        return m_result;
    }
    const mio::TimeSeries<double>& get_result() const
    {
        return m_result;
    }

private:
    mio::TimeSeries<double> m_result;
};

} // namespace

TEST(TestStageAlignedMobility, flowModelMatchesLagrangian)
{
    check_stage_aligned_node<mio::Simulation<double, mio::oseir::Model<double>>>(make_seir_model(3));
}

TEST(TestStageAlignedMobility, flowSimulationMatchesLagrangian)
{
    // the stage values are accumulated flows, which are converted to the population of the node
    check_stage_aligned_node<mio::FlowSimulation<double, mio::oseir::Model<double>>>(make_seir_model(3));
}

TEST(TestStageAlignedMobility, compartmentalModelMatchesLagrangian)
{
    // model without flows, the right-hand side is evaluated for the mobile population
    check_stage_aligned_node<mio::Simulation<double, mio::osir::Model<double>>>(make_sir_model(2));
}

TEST(TestStageAlignedMobility, unavailableStages)
{
    using Sim              = mio::Simulation<double, mio::oseir::Model<double>>;
    auto model             = make_seir_model(1);
    Eigen::VectorXd mobile = Eigen::VectorXd::Constant(4, 10.0);

    // default integrator does not provide stages
    mio::SimulationNode<double, Sim> node(model, 0.0, 0.1);
    node.advance(0.0, 0.5);
    EXPECT_FALSE(node.has_stage_history());
    EXPECT_FALSE(node.advance_mobile_population(mobile, 0.0, 0.5));
    EXPECT_EQ(mobile, Eigen::VectorXd::Constant(4, 10.0));

    // RKIntegratorCore records no stages by default
    mio::SimulationNode<double, Sim> rk_node_no_recording(model, 0.0, 0.1);
    rk_node_no_recording.get_simulation().set_integrator_core(std::make_unique<mio::RKIntegratorCore<double>>());
    rk_node_no_recording.advance(0.0, 0.5);
    EXPECT_FALSE(rk_node_no_recording.has_stage_history());
    EXPECT_FALSE(rk_node_no_recording.advance_mobile_population(mobile, 0.0, 0.5));

    // simulation without an integrator core
    mio::SimulationNode<double, ConstantSimulation> constant_node(model.get_initial_values(), 0.0);
    constant_node.advance(0.0, 0.5);
    EXPECT_FALSE(constant_node.has_stage_history());
    EXPECT_FALSE(constant_node.advance_mobile_population(mobile, 0.0, 0.5));

    // stages only cover the interval of the last call to advance
    mio::SimulationNode<double, Sim> rk_node(model, 0.0, 0.1);
    rk_node.get_simulation().set_integrator_core(make_recording_core(get_methods().back()));
    rk_node.advance(0.0, 0.5);
    rk_node.advance(0.5, 0.5);
    EXPECT_FALSE(rk_node.advance_mobile_population(mobile, 0.0, 1.0));
    EXPECT_FALSE(rk_node.advance_mobile_population(mobile, 0.5, 0.75));
    EXPECT_EQ(mobile, Eigen::VectorXd::Constant(4, 10.0));
    EXPECT_TRUE(rk_node.advance_mobile_population(mobile, 0.5, 1.0));
}

namespace
{

/**
 * @brief Two nodes with daily commuting. The graph simulation with stage-aligned returns is compared to
 * the Lagrangian formulation, where residents at home and commuters of both nodes are tracked explicitly.
 */
template <class Sim>
void check_graph_matches_lagrangian()
{
    using Model = mio::oseir::Model<double>;

    const double t0 = 0.0, tmax = 3.0, dt_graph = 0.5, dt_node = 0.125;
    const RungeKuttaMethod rk4      = get_methods()[3];
    const Model model_a             = make_seir_model(2);
    const Model model_b             = make_seir_model(2, 0.5);
    const auto num_compartments     = model_a.get_initial_values().size();
    const Eigen::VectorXd coeffs_ab = Eigen::VectorXd::LinSpaced(num_compartments, 0.1, 0.3);
    const Eigen::VectorXd coeffs_ba = Eigen::VectorXd::LinSpaced(num_compartments, 0.2, 0.05);

    mio::Graph<mio::SimulationNode<double, Sim>, mio::MobilityEdge<double>> graph;
    graph.add_node(0, model_a, t0, dt_node);
    graph.add_node(1, model_b, t0, dt_node);
    for (auto& node : graph.nodes()) {
        node.property.get_simulation().set_integrator_core(make_recording_core(rk4));
    }
    graph.add_edge(0, 1, coeffs_ab);
    graph.add_edge(1, 0, coeffs_ba);
    auto sim = mio::make_mobility_sim<double>(t0, dt_graph, std::move(graph));
    sim.advance(tmax);

    // Lagrangian reference: residents at home (aa, bb) and commuters (ab: residents of a in b, ba: residents of b in a)
    Eigen::VectorXd aa = model_a.get_initial_values(), bb = model_b.get_initial_values();
    Eigen::VectorXd ab = Eigen::VectorXd::Zero(num_compartments), ba = ab;
    mio::RKIntegratorCore<double> core(rk4.tab);
    const auto n = num_compartments;
    auto f       = [&](Eigen::Ref<const Eigen::VectorXd> z, double t, Eigen::Ref<Eigen::VectorXd> dzdt) {
        // z = (aa, ba, bb, ab), the first two are located in a, the last two in b
        const Eigen::VectorXd total_a = z.segment(0, n) + z.segment(n, n);
        const Eigen::VectorXd total_b = z.segment(2 * n, n) + z.segment(3 * n, n);
        for (Eigen::Index i = 0; i < 4; ++i) {
            model_a.eval_right_hand_side(i < 2 ? total_a : total_b, z.segment(i * n, n), t, dzdt.segment(i * n, n));
        }
    };
    Eigen::VectorXd z(4 * n), z_next(4 * n);
    bool away = false;
    for (double t = t0; t < tmax - 1e-10; t += dt_graph) {
        z << aa, ba, bb, ab;
        double t_step = t;
        for (int i = 0; i < int(dt_graph / dt_node); ++i) {
            double h = dt_node;
            core.step(f, z, t_step, h, z_next);
            z = z_next;
        }
        aa = z.segment(0, n);
        ba = z.segment(n, n);
        bb = z.segment(2 * n, n);
        ab = z.segment(3 * n, n);
        if (!away) {
            ab = coeffs_ab.cwiseProduct(aa);
            ba = coeffs_ba.cwiseProduct(bb);
            aa -= ab;
            bb -= ba;
        }
        else {
            aa += ab;
            bb += ba;
            ab.setZero();
            ba.setZero();
        }
        away = !away;
    }

    const auto& nodes = sim.get_graph().nodes();
    EXPECT_NEAR(nodes[0].property.get_result().get_last_time(), tmax, 1e-12);
    EXPECT_LT((nodes[0].property.get_result().get_last_value() - aa).cwiseAbs().maxCoeff(), 1e-9);
    EXPECT_LT((nodes[1].property.get_result().get_last_value() - bb).cwiseAbs().maxCoeff(), 1e-9);
    EXPECT_NEAR(nodes[0].property.get_result().get_last_value().sum() +
                    nodes[1].property.get_result().get_last_value().sum(),
                model_a.get_initial_values().sum() + model_b.get_initial_values().sum(), 1e-8);
}

} // namespace

TEST(TestStageAlignedMobility, graphMatchesLagrangian)
{
    check_graph_matches_lagrangian<mio::Simulation<double, mio::oseir::Model<double>>>();
}

TEST(TestStageAlignedMobility, flowGraphMatchesLagrangian)
{
    check_graph_matches_lagrangian<mio::FlowSimulation<double, mio::oseir::Model<double>>>();
}
