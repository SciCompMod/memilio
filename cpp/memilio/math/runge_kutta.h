/*
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Martin J. Kuehn, Daniel Abele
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
#ifndef MIO_MATH_RUNGE_KUTTA_H
#define MIO_MATH_RUNGE_KUTTA_H

#include "memilio/math/integrator.h"

#include <cassert>
#include <cstdio>
#include <utility>
#include <vector>

namespace mio
{

/**
 * @brief Butcher tableau of an explicit Runge-Kutta method with S stages.
 *
 * A step of size h from (t_n, y_n) computes the stage values Y_i and stage derivatives k_i,
 *    Y_i = y_n + h * sum_{j < i} a_{ij} k_j,   k_i = f(t_n + c_i * h, Y_i),   i = 1, ..., S,
 * and the next value
 *    y_{n+1} = y_n + h * sum_{i=1}^S b_i k_i.
 * The coefficients are arranged in the Butcher tableau
 *    c_1 | a_{11} ... a_{1S}
 *    ... |  ...        ...
 *    c_S | a_{S1} ... a_{SS}
 *    ----+-------------------
 *        | b_1    ... b_S
 *        | b^_1   ... b^_S
 * with a strictly lower triangular matrix a, nodes c, and weights b. The embedded weights b^ of an embedded solution
 * are optional. If they are given, the difference between both solutions is used to estimate the local error for
 * adaptive step sizing. Otherwise, RKIntegratorCore makes steps of fixed size. The returned solution always corresponds
 * to the non-embedded weights.
 *
 * The default is the adaptive Runge-Kutta-Fehlberg 4(5) method, where the propagated solution is of fourth order
 * and the embedded solution of fifth order:
 *    0     |
 *    1/4   | 1/4
 *    3/8   | 3/32        9/32
 *    12/13 | 1932/2197   -7200/2197    7296/2197
 *    1     | 439/216     -8            3680/513     -845/4104
 *    1/2   | -8/27       2             -3544/2565   1859/4104     -11/40
 *    ------+-----------------------------------------------------------------------
 *          | 25/216      0             1408/2565    2197/4104     -1/5        0
 *          | 16/135      0             6656/12825   28561/56430   -9/50       2/55
 *
 * @tparam FP A floating point type, e.g., double.
 */
template <typename FP>
class Tableau
{
public:
    Eigen::MatrixX<FP> matrix; ///< Runge-Kutta matrix a (S x S, strictly lower triangular).
    Eigen::VectorX<FP> nodes; ///< Nodes c, i.e., the relative times of the stages within a step.
    Eigen::VectorX<FP> weights; ///< Weights b of the solution that is propagated.
    Eigen::VectorX<FP> embedded_weights; ///< Weights b^ of the embedded solution, empty for fixed-step methods.

    /**
     * @brief Create a Butcher tableau from its coefficients, @see Tableau.
     * @param[in] matrix_ Runge-Kutta matrix a.
     * @param[in] nodes_ Nodes c.
     * @param[in] weights_ Weights b of the propagated solution.
     * @param[in] embedded_weights_ Weights b^ of the embedded solution, or empty for fixed steps.
     */
    Tableau(Eigen::MatrixX<FP> matrix_, Eigen::VectorX<FP> nodes_, Eigen::VectorX<FP> weights_,
            Eigen::VectorX<FP> embedded_weights_ = Eigen::VectorX<FP>())
        : matrix(std::move(matrix_))
        , nodes(std::move(nodes_))
        , weights(std::move(weights_))
        , embedded_weights(std::move(embedded_weights_))
    {
        assert(matrix.cols() > 0);
        assert(matrix.cols() == matrix.rows());
        assert(nodes.size() == matrix.rows());
        assert(weights.size() == matrix.rows());
        assert(embedded_weights.size() == matrix.rows() || embedded_weights.size() == 0);
    }

    /**
     * @brief Default is the adaptive Runge-Kutta-Fehlberg 4(5) method.
     */
    Tableau()
        : matrix(Eigen::MatrixX<FP>::Zero(6, 6))
        , nodes(6)
        , weights(6)
        , embedded_weights(6)
    {
        nodes[0] = 0.0;
        nodes[1] = 0.25;
        nodes[2] = 3 / 8.0;
        nodes[3] = 12 / 13.0;
        nodes[4] = 1.0;
        nodes[5] = 0.5;

        matrix(1, 0) = 0.25;
        matrix(2, 0) = 3 / 32.0;
        matrix(2, 1) = 9 / 32.0;
        matrix(3, 0) = 1932 / 2197.0;
        matrix(3, 1) = -7200 / 2197.0;
        matrix(3, 2) = 7296 / 2197.0;
        matrix(4, 0) = 439 / 216.0;
        matrix(4, 1) = -8.0;
        matrix(4, 2) = 3680 / 513.0;
        matrix(4, 3) = -845 / 4104.0;
        matrix(5, 0) = -8 / 27.0;
        matrix(5, 1) = 2.0;
        matrix(5, 2) = -3544 / 2565.0;
        matrix(5, 3) = 1859 / 4104.0;
        matrix(5, 4) = -11 / 40.0;

        weights[0] = 25 / 216.0;
        weights[1] = 0.0;
        weights[2] = 1408 / 2565.0;
        weights[3] = 2197 / 4104.0;
        weights[4] = -0.2;
        weights[5] = 0.0;

        embedded_weights[0] = 16 / 135.0;
        embedded_weights[1] = 0.0;
        embedded_weights[2] = 6656 / 12825.0;
        embedded_weights[3] = 28561 / 56430.0;
        embedded_weights[4] = -9 / 50.0;
        embedded_weights[5] = 2 / 55.0;
    }

    /// @brief Number of stages S of the method.
    Eigen::Index get_num_stages() const
    {
        return weights.size();
    }

    /// @brief Whether the method contains an embedded solution for adaptive step sizing.
    bool is_adaptive() const
    {
        return embedded_weights.size() > 0;
    }

    /// @brief Explicit Euler method (order 1) with fixed steps.
    static Tableau explicit_euler()
    {
        return Tableau(Eigen::MatrixX<FP>{{0.0}}, Eigen::VectorX<FP>{{0.0}}, Eigen::VectorX<FP>{{1.0}});
    }

    /// @brief Explicit midpoint method (order 2) with fixed steps.
    static Tableau midpoint()
    {
        return Tableau(Eigen::MatrixX<FP>{{0.0, 0.0}, {0.5, 0.0}}, Eigen::VectorX<FP>{{0.0, 0.5}},
                       Eigen::VectorX<FP>{{0.0, 1.0}});
    }

    /// @brief Kutta's third order method with fixed steps.
    static Tableau kutta3()
    {
        return Tableau(Eigen::MatrixX<FP>{{0.0, 0.0, 0.0}, {0.5, 0.0, 0.0}, {-1.0, 2.0, 0.0}},
                       Eigen::VectorX<FP>{{0.0, 0.5, 1.0}}, Eigen::VectorX<FP>{{1 / 6.0, 4 / 6.0, 1 / 6.0}});
    }

    /// @brief Classical Runge-Kutta method of fourth order with fixed steps.
    static Tableau classical_rk4()
    {
        return Tableau(
            Eigen::MatrixX<FP>{{0.0, 0.0, 0.0, 0.0}, {0.5, 0.0, 0.0, 0.0}, {0.0, 0.5, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}},
            Eigen::VectorX<FP>{{0.0, 0.5, 0.5, 1.0}}, Eigen::VectorX<FP>{{1 / 6.0, 1 / 3.0, 1 / 3.0, 1 / 6.0}});
    }
};

/**
 * @brief Stage values of the accepted steps of an explicit Runge-Kutta method.
 *
 * For each step from t_n to t_{n+1} = t_n + h_n, the start time t_n, the step size h_n and the stage values Y_i,
 * i = 1, ..., S, are stored, see Tableau. Used, e.g., by the stage-aligned Runge-Kutta scheme, see
 * https://doi.org/10.1016/j.matcom.2026.08.029.
 *
 * The memory allocated for the steps is reused after `clear()` is called.
 *
 * @tparam FP A floating point type, e.g., double.
 */
template <typename FP>
class RungeKuttaStageHistory
{
public:
    /**
     * @brief Remove all steps and set the method that is used for the following steps.
     * @param[in] tab Butcher tableau of the method.
     */
    void set_tableau(const Tableau<FP>& tab)
    {
        m_tableau   = tab;
        m_num_steps = 0;
    }

    /// @brief Remove all steps.
    void clear()
    {
        m_num_steps = 0;
    }

    /**
     * @brief Prepare the storage for the stage values of the next step, see get_next_stage_value.
     * The step is only added to the history by add_step, so the storage may be overwritten before, e.g., by a
     * rejected step of an adaptive method.
     * @param[in] num_values Number of values per stage.
     */
    void prepare_next_step(Eigen::Index num_values)
    {
        if (m_num_steps == m_stage_values.size()) {
            m_times.emplace_back();
            m_step_sizes.emplace_back();
            m_stage_values.emplace_back();
        }
        m_stage_values[m_num_steps].resize(num_values, m_tableau.get_num_stages());
    }

    /**
     * @brief Storage for the value of a stage of the next step, see prepare_next_step.
     * @param[in] stage Index of the stage.
     */
    Eigen::Ref<Eigen::VectorX<FP>> get_next_stage_value(Eigen::Index stage)
    {
        assert(m_num_steps < m_stage_values.size());
        return m_stage_values[m_num_steps].col(stage);
    }

    /**
     * @brief Add the step whose stage values were written into get_next_stage_value.
     * @param[in] t Start time of the step.
     * @param[in] h Step size.
     */
    void add_step(FP t, FP h)
    {
        assert(m_num_steps < m_stage_values.size());
        m_times[m_num_steps]      = t;
        m_step_sizes[m_num_steps] = h;
        ++m_num_steps;
    }

    /// @brief Number of recorded steps.
    size_t get_num_steps() const
    {
        return m_num_steps;
    }

    /// @brief Whether no step is recorded.
    bool empty() const
    {
        return m_num_steps == 0;
    }

    /// @brief Start time of a step.
    FP get_time(size_t step) const
    {
        assert(step < m_num_steps);
        return m_times[step];
    }

    /// @brief Step size of a step.
    FP get_step_size(size_t step) const
    {
        assert(step < m_num_steps);
        return m_step_sizes[step];
    }

    /// @brief Time t_n + c_i * h_n at which the stage i of a step is evaluated.
    FP get_stage_time(size_t step, Eigen::Index stage) const
    {
        return get_time(step) + m_tableau.nodes[stage] * get_step_size(step);
    }

    /// @brief Stage values of a step, one column per stage.
    const Eigen::MatrixX<FP>& get_stage_values(size_t step) const
    {
        assert(step < m_num_steps);
        return m_stage_values[step];
    }

    /// @brief The Butcher tableau of the method that computed the steps.
    const Tableau<FP>& get_tableau() const
    {
        return m_tableau;
    }

private:
    Tableau<FP> m_tableau;
    std::vector<FP> m_times;
    std::vector<FP> m_step_sizes;
    std::vector<Eigen::MatrixX<FP>> m_stage_values;
    size_t m_num_steps = 0;
};

/**
 * @brief Explicit Runge-Kutta integrator with adaptive or fixed step size.
 *
 * This class integrates a system of ODEs via the step method. By default, the adaptive Runge-Kutta-Fehlberg 4(5)
 * method is used. Other explicit methods can be set with set_tableau, see Tableau. Methods without an embedded
 * solution make steps of fixed size.
 *
 * Optionally, the stage values of all accepted steps are recorded, e.g., to apply the
 * identical Runge-Kutta steps to subpopulations, see RungeKuttaStageHistory.
 */
template <typename FP>
class RKIntegratorCore : public OdeIntegratorCore<FP>
{
public:
    /**
     * @brief Setting up the integrator
     */
    RKIntegratorCore()
        : OdeIntegratorCore<FP>(std::numeric_limits<FP>::min(), std::numeric_limits<FP>::max())
        , m_abs_tol(1e-10)
        , m_rel_tol(1e-5)
    {
    }

    /**
     * @brief Set up the integrator
     * @param abs_tol absolute tolerance
     * @param rel_tol relative tolerance
     * @param dt_min lower bound for time step dt
     * @param dt_max upper bound for time step dt
     */
    RKIntegratorCore(const FP abs_tol, const FP rel_tol, const FP dt_min, const FP dt_max)
        : OdeIntegratorCore<FP>(dt_min, dt_max)
        , m_abs_tol(abs_tol)
        , m_rel_tol(rel_tol)
    {
    }

    /**
     * @brief Set up the integrator with the given method (see set_tableau).
     * Uses the default tolerances and step size bounds, which only affect adaptive methods.
     * @param tab Butcher tableau of the method.
     */
    RKIntegratorCore(const Tableau<FP>& tab)
        : RKIntegratorCore()
    {
        set_tableau(tab);
    }

    std::unique_ptr<OdeIntegratorCore<FP>> clone() const override
    {
        return std::make_unique<RKIntegratorCore>(*this);
    }

    /// @param tol the required absolute tolerance for the comparison with the Fehlberg approximation
    void set_abs_tolerance(FP tol)
    {
        m_abs_tol = tol;
    }

    /// @param tol the required relative tolerance for the comparison with the Fehlberg approximation
    void set_rel_tolerance(FP tol)
    {
        m_rel_tol = tol;
    }

    /// @param dt_min sets the minimum step size
    void set_dt_min(FP dt_min)
    {
        this->get_dt_min() = dt_min;
    }

    /// @param dt_max sets the maximum step size
    void set_dt_max(FP dt_max)
    {
        this->get_dt_max() = dt_max;
    }

    /**
     * @brief Set the method used for integration. Clears the stage history.
     * @param tab Butcher tableau of the method.
     */
    void set_tableau(const Tableau<FP>& tab)
    {
        assert(tab.matrix.rows() == tab.get_num_stages() && tab.matrix.cols() == tab.get_num_stages());
        assert(tab.nodes.size() == tab.get_num_stages());
        assert(!tab.is_adaptive() || tab.embedded_weights.size() == tab.get_num_stages());
        m_tab = tab;
        m_kt_values.resize(Eigen::NoChange, m_tab.get_num_stages());
        m_stage_history.set_tableau(m_tab);
    }

    /// @brief The Butcher tableau of the method used for integration.
    const Tableau<FP>& get_tableau() const
    {
        return m_tab;
    }

    /**
     * @brief Enable or disable recording the stage values of all accepted steps in the stage history.
     * By default, recording is disabled.
     * This always clears the stage history.
     * The history grows with every step until it is cleared.
     * @param record Whether stage values are recorded.
     */
    void set_stage_recording(bool record)
    {
        m_record_stages = record;
        reset_stage_history();
    }

    /// @brief Whether stage values of accepted steps are recorded.
    bool is_recording_stages() const
    {
        return m_record_stages;
    }

    /// @brief Remove all steps from the stage history.
    void reset_stage_history()
    {
        m_stage_history.clear();
    }

    /**
     * @brief Access the stage values of the recorded steps.
     * @{
     */
    const RungeKuttaStageHistory<FP>& get_stage_history() const
    {
        return m_stage_history;
    }
    RungeKuttaStageHistory<FP>& get_stage_history()
    {
        return m_stage_history;
    }
    /** @} */

    /**
     * @brief Make a single integration step of a system of ODEs and adapt the step size.
     * If the method is not adaptive (see Tableau::is_adaptive), a step of size dt is made and dt is not changed.
     * @param[in] yt value of y at t, y(t)
     * @param[in,out] t current time
     * @param[in,out] dt current time step size h=dt
     * @param[out] ytp1 approximated value y(t+dt)
     * @return true if adaptive step sizing was successful, false otherwise.
     */
    bool step(const DerivFunction<FP>& f, Eigen::Ref<const Eigen::VectorX<FP>> yt, FP& t, FP& dt,
              Eigen::Ref<Eigen::VectorX<FP>> ytp1) const override
    {
        using std::max;
        using std::min;
        using std::pow;

        assert(0 <= this->get_dt_min());
        assert(this->get_dt_min() <= this->get_dt_max());

        if (m_yt_eval.size() != yt.size()) {
            m_yt_eval.resize(yt.size());
            m_kt_values.resize(yt.size(), m_tab.get_num_stages());
        }

        m_yt_eval = yt;

        // step calculation for fixed-step methods, which do not use the step size bounds
        if (!m_tab.is_adaptive()) {
            compute_kt_values(f, t, dt, ytp1);
            ytp1 = m_yt_eval;
            ytp1 += (dt * (m_kt_values * m_tab.weights));
            record_step(t, dt);
            t += dt;
            return true;
        }

        if (dt < this->get_dt_min() || dt > this->get_dt_max()) {
            mio::log_warning("IntegratorCore: Restricting given step size dt = {} to [{}, {}].", dt, this->get_dt_min(),
                             this->get_dt_max());
        }
        dt = min<FP>(dt, this->get_dt_max());

        FP dt_new; // updated dt

        bool converged     = false; // carry for convergence criterion
        bool dt_is_invalid = false;

        while (!converged && !dt_is_invalid) {
            if (dt < this->get_dt_min()) {
                dt_is_invalid = true;
                dt            = this->get_dt_min();
            }
            compute_kt_values(f, t, dt, ytp1);
            // calculate low order estimate
            ytp1 = m_yt_eval;
            ytp1 += (dt * (m_kt_values * m_tab.weights));
            // truncation error estimate: yt_low - yt_high = O(h^(p+1)) where p = order of convergence
            m_error_estimate = dt * (m_kt_values * (m_tab.embedded_weights - m_tab.weights)).array().abs();
            // calculate mixed tolerance
            m_eps = m_abs_tol + ytp1.array().abs() * m_rel_tol;

            converged = (m_error_estimate <= m_eps).all(); // convergence criterion

            if (converged || dt_is_invalid) {
                // if sufficiently exact, return ytp1, which currently contains the lower order approximation
                // (higher order is not always higher accuracy)
                record_step(t, dt);
                t += dt; // this is the t where ytp1 belongs to
            }
            // else: repeat the calculation above (with updated dt)

            // compute new value for dt
            // converged implies eps/error_estimate >= 1, so dt will be increased for the next step
            // hence !converged implies 0 < eps/error_estimate < 1, strictly decreasing dt
            // TODO: use the order of the error estimate instead of the number of stages, see Issue #1617
            dt_new = dt * pow((m_eps / m_error_estimate).minCoeff(), (1. / (m_tab.get_num_stages() - 1)));
            // safety factor for more conservative step increases,
            // and to avoid dt_new -> dt for step decreases when |error_estimate - eps| -> 0
            dt_new *= 0.9;
            // check if updated dt stays within desired bounds and update dt for next step
            dt = min<FP>(dt_new, this->get_dt_max());
        }
        dt = max<FP>(dt, this->get_dt_min());
        // return 'converged' in favor of '!dt_is_invalid', as these values only differ if step sizing failed,
        // but the step with size dt_min was accepted.
        return converged;
    }

protected:
    Tableau<FP> m_tab;
    FP m_abs_tol, m_rel_tol;
    mutable Eigen::Matrix<FP, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor> m_kt_values;
    mutable Eigen::VectorX<FP> m_yt_eval;

private:
    /**
     * @brief Compute the stage derivatives k_i of a step of size dt from m_yt_eval at t and store them in m_kt_values.
     * If stages are recorded, the stage values are written directly into the stage history.
     * @param[in] f Right-hand side of the ODE.
     * @param[in] t Start time of the step.
     * @param[in] dt Step size.
     * @param[out] ytp1 Used as temporary storage for the stage values, if they are not recorded.
     */
    void compute_kt_values(const DerivFunction<FP>& f, FP t, FP dt, Eigen::Ref<Eigen::VectorX<FP>> ytp1) const
    {
        if (m_record_stages) {
            m_stage_history.prepare_next_step(m_yt_eval.size());
        }
        FP t_eval; // shifted time for evaluating yt
        // compute first column of kt, i.e. kt_0 for each y in yt_eval
        f(m_yt_eval, t, m_kt_values.col(0));
        if (m_record_stages) {
            m_stage_history.get_next_stage_value(0) = m_yt_eval;
        }

        for (Eigen::Index i = 1; i < m_kt_values.cols(); i++) {
            // we first compute k_n1 for each y_j, then k_n2 for each y_j, etc.
            t_eval = t;
            t_eval += m_tab.nodes[i] * dt; // t_eval = t + c_i * h
            // compute the stage value directly in the stage history, if stages are recorded
            Eigen::Ref<Eigen::VectorX<FP>> y_stage = m_record_stages ? m_stage_history.get_next_stage_value(i) : ytp1;
            // stage value Y_i = y_n + h * sum_{j < i} a_ij k_j
            y_stage = m_yt_eval;
            for (Eigen::Index j = 0; j < i; j++) {
                y_stage += (dt * m_tab.matrix(i, j)) * m_kt_values.col(j);
            }
            // get the derivatives, i.e., compute kt_i for all y in y_stage: kt_i = f(t_eval, y_stage)
            f(y_stage, t_eval, m_kt_values.col(i));
        }
    }

    /// @brief Add the last computed step to the stage history, if recording is enabled.
    void record_step(FP t, FP dt) const
    {
        if (m_record_stages) {
            m_stage_history.add_step(t, dt);
        }
    }

    mutable Eigen::Array<FP, Eigen::Dynamic, Eigen::Dynamic> m_eps,
        m_error_estimate; // tolerance and estimate used for time step adaption
    bool m_record_stages = false; ///< Whether stage values of accepted steps are recorded.
    mutable RungeKuttaStageHistory<FP> m_stage_history; ///< Stage values of the recorded steps.
};

} // namespace mio

#endif // MIO_MATH_RUNGE_KUTTA_H
