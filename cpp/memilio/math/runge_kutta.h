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
#include <initializer_list>
#include <vector>

namespace mio
{

/**
 * Two scheme Runge-Kutta numerical integrator with adaptive step width
 * for ODE y'(t) = f(t,y) which is given by
 *    y_{n+1} = y_n + h*\sum_{i=1}^lb_ik_{ni}
 * with
 *    k_{ni} = f(t_n + c_i*h, y_n + h*\sum_{j=1}^{i-1}a_{ij}k_{nj})
 * where the general Butcher tableau is
 * 0   |
 * c_2 | a_{21}
 * c_3 | a_{31} a_{32}
 * ... | ............
 * c_s | a{s,1} a_{s,2}  ... a_{s,s-1}
 * ----------------------------------------------
 *     | b_1    b_2    ...   b_{s-1}     b_s
 *
 *
 * By default, the adaptive Runge-Kutta-Fehlberg 4(5) method is used. Other tableaus can be specified using
 * RKIntegratorCore::set_tableaus, e.g. the fixed-step methods Tableau::classical_rk4 and TableauFinal::classical_rk4.
 * Tableau::entries[i] contains c_{i+2}, followed by the row a_{i+2,1}, ..., a_{i+2,i+1}.
 *
 * The RKF4's Butcher tableau is
 * 0     |
 * 1/4   | 1/4
 * 3/8   | 3/32        9/32
 * 12/13 | 1932/2197   −7200/2197    7296/2197
 * 1     | 439/216     -8            3680/513     -845/4104
 * 1/2   | -8/27       2             -3544/2565   1859/4104     -11/40
 * ----------------------------------------------------------------------------
 *       | 25/216      0             1408/2565    2197/4104     -1/5        0
 * The higher order (5th) approximation only differs by the last line which is
 *       | 16/135      0             6656/12825   28561/56430   -9/50       2/55
 *
 */
template <typename FP>
class Tableau
{
public:
    std::vector<Eigen::VectorX<FP>> entries;

    /**
     * @brief default is Runge-Kutta-Fehlberg4(5) tableau
     */
    Tableau()
    {
        entries.resize(5);
        for (size_t i = 0; i < entries.size(); i++) {
            entries[i].resize(i + 2);
        }

        entries[0][0] = 0.25;
        entries[0][1] = 0.25;
        entries[1][0] = 3 / 8.0;
        entries[1][1] = 3 / 32.0;
        entries[1][2] = 9 / 32.0;
        entries[2][0] = 12 / 13.0;
        entries[2][1] = 1932 / 2197.0;
        entries[2][2] = -7200 / 2197.0;
        entries[2][3] = 7296 / 2197.0;
        entries[3][0] = 1.0;
        entries[3][1] = 439 / 216.0;
        entries[3][2] = -8.0;
        entries[3][3] = 3680 / 513.0;
        entries[3][4] = -845 / 4104.0;
        entries[4][0] = 0.5;
        entries[4][1] = -8 / 27.0;
        entries[4][2] = 2.0;
        entries[4][3] = -3544 / 2565.0;
        entries[4][4] = 1859 / 4104.0;
        entries[4][5] = -11 / 40.0;
    }

    /// @brief Explicit Euler method (order 1), use with TableauFinal::explicit_euler.
    static Tableau explicit_euler()
    {
        Tableau tab;
        tab.entries.clear();
        return tab;
    }

    /// @brief Explicit midpoint method (order 2), use with TableauFinal::midpoint.
    static Tableau midpoint()
    {
        Tableau tab;
        tab.entries = {Eigen::VectorX<FP>{{0.5, 0.5}}};
        return tab;
    }

    /// @brief Kutta's third order method, use with TableauFinal::kutta3.
    static Tableau kutta3()
    {
        Tableau tab;
        tab.entries = {Eigen::VectorX<FP>{{0.5, 0.5}}, Eigen::VectorX<FP>{{1.0, -1.0, 2.0}}};
        return tab;
    }

    /// @brief Classical Runge-Kutta method of fourth order, use with TableauFinal::classical_rk4.
    static Tableau classical_rk4()
    {
        Tableau tab;
        tab.entries = {Eigen::VectorX<FP>{{0.5, 0.5}}, Eigen::VectorX<FP>{{0.5, 0.0, 0.5}},
                       Eigen::VectorX<FP>{{1.0, 0.0, 0.0, 1.0}}};
        return tab;
    }
};

/*
 * Final row(s) of the Butcher tableau
 *
 * Repitition from above: Runge-Kutta-4 is:
 *       | 25/216      0             1408/2565    2197/1404     -1/5        0
 * The higher order (5th) approximation only differs by the last line which is
 *       | 16/135      0             6656/12825   28561/56430   -9/50       2/55
 *
 */
template <typename FP>
class TableauFinal
{
public:
    Eigen::VectorX<FP> entries_low;
    Eigen::VectorX<FP> entries_high;

    /**
     * @brief default is Runge-Kutta-Fehlberg4(5) tableau
     */
    TableauFinal()
    {
        entries_low.resize(6);
        entries_high.resize(6);

        entries_low[0]  = 25 / 216.0;
        entries_low[1]  = 0.0;
        entries_low[2]  = 1408 / 2565.0;
        entries_low[3]  = 2197 / 4104.0;
        entries_low[4]  = -0.2;
        entries_low[5]  = 0.0;
        entries_high[0] = 16 / 135.0;
        entries_high[1] = 0.0;
        entries_high[2] = 6656 / 12825.0;
        entries_high[3] = 28561 / 56430.0;
        entries_high[4] = -9 / 50.0;
        entries_high[5] = 2 / 55.0;
    }

    /**
     * @brief Specifies whether the tableau contains the entries_high weights of an embedded solution used to estimate
     * the local error for adaptive step size determination. If entries_high is empty, RKIntegratorCore performs
     * fixed-size steps using the entries_low weights.
     */
    bool is_adaptive() const
    {
        return entries_high.size() > 0;
    }

    /// @brief Explicit Euler method (order 1) with fixed steps, use with Tableau::explicit_euler.
    static TableauFinal explicit_euler()
    {
        return fixed_step({1.0});
    }

    /// @brief Explicit midpoint method (order 2) with fixed steps, use with Tableau::midpoint.
    static TableauFinal midpoint()
    {
        return fixed_step({0.0, 1.0});
    }

    /// @brief Kutta's third order method with fixed steps, use with Tableau::kutta3.
    static TableauFinal kutta3()
    {
        return fixed_step({1 / 6.0, 4 / 6.0, 1 / 6.0});
    }

    /// @brief Classical Runge-Kutta method of fourth order with fixed steps, use with Tableau::classical_rk4.
    static TableauFinal classical_rk4()
    {
        return fixed_step({1 / 6.0, 1 / 3.0, 1 / 3.0, 1 / 6.0});
    }

private:
    static TableauFinal fixed_step(std::initializer_list<FP> weights)
    {
        TableauFinal tab;
        tab.entries_low = Eigen::VectorX<FP>{weights};
        tab.entries_high.resize(0);
        return tab;
    }
};

/**
 * @brief Stage values of the accepted steps of an explicit Runge-Kutta method.
 *
 * For each step from t_n to t_{n+1} = t_n + h_n, the start time t_n, the step size h_n and the stage values Y_s,
 * s = 1, ..., S, are stored, where Y_s = y_n + h_n * sum_{r < s} a_{sr} k_r and k_s = f(Y_s, t_n + c_s h_n).
 * Used, e.g., by the stage-aligned Runge-Kutta scheme, see https://doi.org/10.1016/j.matcom.2026.08.029.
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
     * @param[in] tab Butcher tableau of the method, see Tableau.
     * @param[in] final_tab Weights of the method. The propagated solution entries_low is used.
     */
    void set_tableaus(const Tableau<FP>& tab, const TableauFinal<FP>& final_tab)
    {
        const Eigen::Index num_stages = final_tab.entries_low.size();
        assert(static_cast<Eigen::Index>(tab.entries.size()) == num_stages - 1);
        m_a = Eigen::MatrixX<FP>::Zero(num_stages, num_stages);
        m_c = Eigen::VectorX<FP>::Zero(num_stages);
        for (Eigen::Index s = 1; s < num_stages; ++s) {
            const auto& row = tab.entries[static_cast<size_t>(s - 1)];
            m_c[s]          = row[0];
            for (Eigen::Index r = 1; r < row.size(); ++r) {
                m_a(s, r - 1) = row[r];
            }
        }
        m_b         = final_tab.entries_low;
        m_num_steps = 0;
    }

    /// @brief Remove all steps.
    void clear()
    {
        m_num_steps = 0;
    }

    /**
     * @brief Add a step.
     * @param[in] t Start time of the step.
     * @param[in] h Step size.
     * @param[in] stage_values Stage values with one column per stage.
     */
    void add_step(FP t, FP h, Eigen::Ref<const Eigen::MatrixX<FP>> stage_values)
    {
        assert(stage_values.cols() == get_num_stages());
        if (m_num_steps == m_stage_values.size()) {
            m_times.push_back(t);
            m_step_sizes.push_back(h);
            m_stage_values.emplace_back(stage_values);
        }
        else {
            m_times[m_num_steps]        = t;
            m_step_sizes[m_num_steps]   = h;
            m_stage_values[m_num_steps] = stage_values;
        }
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

    /// @brief Time t_n + c_s * h_n at which the stage s of a step is evaluated.
    FP get_stage_time(size_t step, Eigen::Index stage) const
    {
        return get_time(step) + m_c[stage] * get_step_size(step);
    }

    /// @brief Stage values of a step, one column per stage.
    const Eigen::MatrixX<FP>& get_stage_values(size_t step) const
    {
        assert(step < m_num_steps);
        return m_stage_values[step];
    }

    /// @brief Number of stages S of the method.
    Eigen::Index get_num_stages() const
    {
        return m_b.size();
    }

    /// @brief Runge-Kutta matrix a of the method (S x S).
    const Eigen::MatrixX<FP>& get_a() const
    {
        return m_a;
    }

    /// @brief Weights b of the propagated solution.
    const Eigen::VectorX<FP>& get_b() const
    {
        return m_b;
    }

    /// @brief Nodes c of the method.
    const Eigen::VectorX<FP>& get_c() const
    {
        return m_c;
    }

private:
    Eigen::MatrixX<FP> m_a;
    Eigen::VectorX<FP> m_b, m_c;
    std::vector<FP> m_times;
    std::vector<FP> m_step_sizes;
    std::vector<Eigen::MatrixX<FP>> m_stage_values;
    size_t m_num_steps = 0;
};

/**
 * @brief Two scheme Runge-Kutta numerical integrator with adaptive step width
 *
 * This class integrates a system of ODEs via the step method. By default, the adaptive Runge-Kutta-Fehlberg 4(5)
 * method is used. Other explicit methods can be used with set_tableaus (see Tableau and TableauFinal).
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
     * @brief Set up the integrator with the given method (see set_tableaus).
     * Uses the default tolerances and step size bounds, which only affect adaptive methods.
     * @param tab Butcher tableau of the method.
     * @param final_tab Weights of the method.
     */
    RKIntegratorCore(const Tableau<FP>& tab, const TableauFinal<FP>& final_tab)
        : RKIntegratorCore()
    {
        set_tableaus(tab, final_tab);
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
     * @brief Set the method used for integration.
     * @param tab Butcher tableau of the method.
     * @param final_tab Weights of the method.
     */
    void set_tableaus(const Tableau<FP>& tab, const TableauFinal<FP>& final_tab)
    {
        assert(static_cast<Eigen::Index>(tab.entries.size()) == final_tab.entries_low.size() - 1);
        assert(!final_tab.is_adaptive() || final_tab.entries_high.size() == final_tab.entries_low.size());
        m_tab       = tab;
        m_tab_final = final_tab;
        m_kt_values.resize(Eigen::NoChange, m_tab_final.entries_low.size());
        reset_stage_history();
    }

    /**
     * @brief Enable or disable recording the stage values of all accepted steps in the stage history.
     * By default, recording is disabled. Enabling it clears the stage history.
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
        m_stage_history.set_tableaus(m_tab, m_tab_final);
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
     * If the method is not adaptive (see TableauFinal::is_adaptive), a step of size dt is made and dt is not changed.
     * @param[in] yt value of y at t, y(t)
     * @param[in,out] t current time
     * @param[in,out] dt current time step size h=dt
     * @param[out] ytp1 approximated value y(t+1)
     */
    bool step(const DerivFunction<FP>& f, Eigen::Ref<const Eigen::VectorX<FP>> yt, FP& t, FP& dt,
              Eigen::Ref<Eigen::VectorX<FP>> ytp1) const override
    {
        using std::max;
        using std::min;
        using std::pow;

        if (m_yt_eval.size() != yt.size()) {
            m_yt_eval.resize(yt.size());
            m_kt_values.resize(yt.size(), m_tab_final.entries_low.size());
        }
        if (m_record_stages && (m_stage_values.rows() != yt.size() || m_stage_values.cols() != m_kt_values.cols())) {
            m_stage_values.resize(yt.size(), m_kt_values.cols());
        }

        m_yt_eval = yt;

        if (!m_tab_final.is_adaptive()) {
            compute_stages(f, t, dt, ytp1);
            ytp1 = m_yt_eval;
            ytp1 += (dt * (m_kt_values * m_tab_final.entries_low));
            record_step(t, dt);
            t += dt;
            return true;
        }

        assert(0 <= this->get_dt_min());
        assert(this->get_dt_min() <= this->get_dt_max());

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
            compute_stages(f, t, dt, ytp1);
            // calculate low order estimate
            ytp1 = m_yt_eval;
            ytp1 += (dt * (m_kt_values * m_tab_final.entries_low));
            // truncation error estimate: yt_low - yt_high = O(h^(p+1)) where p = order of convergence
            m_error_estimate = dt * (m_kt_values * (m_tab_final.entries_high - m_tab_final.entries_low)).array().abs();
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
            dt_new = dt * pow((m_eps / m_error_estimate).minCoeff(), (1. / (m_tab_final.entries_low.size() - 1)));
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
    TableauFinal<FP> m_tab_final;
    FP m_abs_tol, m_rel_tol;
    mutable Eigen::Matrix<FP, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor> m_kt_values;
    mutable Eigen::VectorX<FP> m_yt_eval;

private:
    /**
     * @brief Compute the stage derivatives k_i of a step of size dt from m_yt_eval at t and store them in m_kt_values.
     * @param[in] f Right-hand side of the ODE.
     * @param[in] t Start time of the step.
     * @param[in] dt Step size.
     * @param[out] ytp1 Used as temporary storage for the stage values.
     */
    void compute_stages(const DerivFunction<FP>& f, FP t, FP dt, Eigen::Ref<Eigen::VectorX<FP>> ytp1) const
    {
        FP t_eval; // shifted time for evaluating yt
        // compute first column of kt, i.e. kt_0 for each y in yt_eval
        f(m_yt_eval, t, m_kt_values.col(0));
        if (m_record_stages) {
            m_stage_values.col(0) = m_yt_eval;
        }

        for (Eigen::Index i = 1; i < m_kt_values.cols(); i++) {
            // we first compute k_n1 for each y_j, then k_n2 for each y_j, etc.
            t_eval = t;
            t_eval += m_tab.entries[i - 1][0] *
                      dt; // t_eval = t + c_i * h // note: line zero of Butcher tableau not stored in array
            // use ytp1 as temporary storage for evaluating m_kt_values[i]
            ytp1 = m_yt_eval;
            for (Eigen::Index k = 1; k < m_tab.entries[i - 1].size(); k++) {
                ytp1 += (dt * m_tab.entries[i - 1][k]) * m_kt_values.col(k - 1);
            }
            if (m_record_stages) {
                m_stage_values.col(i) = ytp1;
            }
            // get the derivatives, i.e., compute kt_i for all y in ytp1: kt_i = f(t_eval, ytp1_low)
            f(ytp1, t_eval, m_kt_values.col(i));
        }
    }

    /// @brief Add the stages of the last computed step to the stage history, if recording is enabled.
    void record_step(FP t, FP dt) const
    {
        if (m_record_stages) {
            m_stage_history.add_step(t, dt, m_stage_values);
        }
    }

    mutable Eigen::Array<FP, Eigen::Dynamic, Eigen::Dynamic> m_eps,
        m_error_estimate; // tolerance and estimate used for time step adaption
    bool m_record_stages = false; ///< Whether stage values of accepted steps are recorded.
    mutable RungeKuttaStageHistory<FP> m_stage_history; ///< Stage values of the recorded steps.
    mutable Eigen::MatrixX<FP> m_stage_values; ///< Stage values of the current step, one column per stage.
};

} // namespace mio

#endif // MIO_MATH_RUNGE_KUTTA_H
