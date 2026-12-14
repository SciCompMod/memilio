/*
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Marielena Borges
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
#include "load_test_data.h"
#include "memilio/compartments/simulation.h"
#include "memilio/math/euler.h"
#include "memilio/utils/time_series.h"
#include "ode_sird_endemic/model.h"
#include "ode_sird_endemic/infection_state.h"
#include "ode_sird_endemic/parameters.h"

#include <gtest/gtest.h>

#include <vector>

TEST(TestOdeSirdEndemic, simulateDefault)
{
    double t0   = 0;
    double tmax = 1;
    double dt   = 0.1;

    mio::osirdendemic::Model<double> model;
    mio::TimeSeries<double> result = mio::simulate<double>(t0, tmax, dt, model);

    EXPECT_NEAR(result.get_last_time(), tmax, 1e-10);
}

TEST(TestOdeSirdEndemic, checkPopulationConservation)
{
    // initialization
    double t0   = 0.;
    double tmax = 50.;
    double dt   = 0.1002004008016032;

    double total_population = 3;

    mio::osirdendemic::Model<double> model;

    model.populations[{
        mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Susceptible_A)}] = 0.99;
    model
        .populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Infectious_A)}] =
        0.01;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Recovered_A)}] =
        0;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Deceased_A)}] =
        0;
    model.populations[{
        mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Susceptible_B)}] = 0.99;
    model
        .populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Infectious_B)}] =
        0.01;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Recovered_B)}] =
        0;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Deceased_B)}] =
        0;
    model.populations[{
        mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Susceptible_C)}] = 0.99;
    model
        .populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Infectious_C)}] =
        0.01;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Recovered_C)}] =
        0;

    model.parameters.set<mio::osirdendemic::TimeInfectious<ScalarType>>(10);
    model.parameters.set<mio::osirdendemic::RecoveryRate<ScalarType>>(0.99);
    model.parameters.set<mio::osirdendemic::ForceOfInfection<ScalarType>>(1);
    model.parameters.set<mio::osirdendemic::BirthRate<ScalarType>>(6.3e-5);
    model.parameters.set<mio::osirdendemic::DeathRate<ScalarType>>(4e-5);

    auto result        = mio::simulate<double, mio::osirdendemic::Model<double>>(t0, tmax, dt, model);
    double num_persons = 0.0;
    for (auto i = 0; i < result.get_last_value().size(); i++) {
        num_persons += result.get_last_value()[i];
    }
    EXPECT_NEAR(num_persons, total_population, 1e-8);
}

TEST(Testsirdendemic, get_derivatives)
{
    mio::osirdendemic::Model<double> model;

    //  constexpr auto total_population = 1;

    model.populations[{
        mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Susceptible_A)}] = 0.99;
    model
        .populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Infectious_A)}] =
        0.01;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Recovered_A)}] =
        0;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Deceased_A)}] =
        0;
    model.populations[{
        mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Susceptible_B)}] = 0.99;
    model
        .populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Infectious_B)}] =
        0.01;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Recovered_B)}] =
        0;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Deceased_B)}] =
        0;
    model.populations[{
        mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Susceptible_C)}] = 0.99;
    model
        .populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Infectious_C)}] =
        0.01;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Recovered_C)}] =
        0;

    model.parameters.set<mio::osirdendemic::TimeInfectious<ScalarType>>(10);
    model.parameters.set<mio::osirdendemic::RecoveryRate<ScalarType>>(0.99);
    model.parameters.set<mio::osirdendemic::ForceOfInfection<ScalarType>>(1);
    model.parameters.set<mio::osirdendemic::BirthRate<ScalarType>>(6.3e-5);
    model.parameters.set<mio::osirdendemic::DeathRate<ScalarType>>(4e-5);
    //model.check_constraints();

    auto dydt_default = Eigen::VectorXd(Eigen::Index(mio::osirdendemic::InfectionState::Count));
    dydt_default.setZero();
    auto y0 = model.get_initial_values();
    model.get_derivatives(y0, y0, 0, dydt_default);

    EXPECT_NEAR(dydt_default[0], -50, 1e-12);
    EXPECT_NEAR(dydt_default[1], 25, 1e-12);
    EXPECT_NEAR(dydt_default[2], 25, 1e-12);
    EXPECT_NEAR(dydt_default[3], 25, 1e-12);
    EXPECT_NEAR(dydt_default[4], 25, 1e-12);
    EXPECT_NEAR(dydt_default[5], 25, 1e-12);
    EXPECT_NEAR(dydt_default[6], 25, 1e-12);
    EXPECT_NEAR(dydt_default[7], 25, 1e-12);
    EXPECT_NEAR(dydt_default[8], 25, 1e-12);
    EXPECT_NEAR(dydt_default[9], 25, 1e-12);
    EXPECT_NEAR(dydt_default[10], 25, 1e-12);
}

// Test model initialization with total population of 0 and ensure get_flows returns no NaN values
TEST(Testsirdendemic, population_zero_no_nan)
{
    // initialize simple model with total population 0
    mio::osirdendemic::Model<double> model;
    model.populations.set_total(0.0);

    // call the get_derivatives function
    auto dydt_default = Eigen::VectorXd(Eigen::Index(mio::osirdendemic::InfectionState::Count));
    dydt_default.setZero();
    auto y0 = model.get_initial_values();
    model.get_derivatives(y0, y0, 0, dydt_default);

    // check that there are now NaN values in dydt_default
    for (int i = 0; i < dydt_default.size(); i++) {
        EXPECT_FALSE(std::isnan(dydt_default[i]));
    }
}

TEST(Testsirdendemic, Simulation)
{
    double t0   = 0;
    double tmax = 100;
    double dt   = 1;

    mio::osirdendemic::Model<double> model;

    // constexpr auto total_population = 1;
    model.populations[{
        mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Susceptible_A)}] = 0.99;
    model
        .populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Infectious_A)}] =
        0.01;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Recovered_A)}] =
        0;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Deceased_A)}] =
        0;
    model.populations[{
        mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Susceptible_B)}] = 0.99;
    model
        .populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Infectious_B)}] =
        0.01;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Recovered_B)}] =
        0;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Deceased_B)}] =
        0;
    model.populations[{
        mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Susceptible_C)}] = 0.99;
    model
        .populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Infectious_C)}] =
        0.01;
    model.populations[{mio::Index<mio::osirdendemic::InfectionState>(mio::osirdendemic::InfectionState::Recovered_C)}] =
        0;

    model.parameters.set<mio::osirdendemic::TimeInfectious<ScalarType>>(10);
    model.parameters.set<mio::osirdendemic::RecoveryRate<ScalarType>>(0.99);
    model.parameters.set<mio::osirdendemic::ForceOfInfection<ScalarType>>(1);
    model.parameters.set<mio::osirdendemic::BirthRate<ScalarType>>(6.3e-5);
    model.parameters.set<mio::osirdendemic::DeathRate<ScalarType>>(4e-5);
    //model.check_constraints();

    auto sim = simulate<double>(t0, tmax, dt, model, std::make_unique<mio::EulerIntegratorCore<double>>());

    EXPECT_EQ(sim.get_num_time_points(), 2);

    const auto& results_t1 = sim.get_last_value();
    EXPECT_NEAR(results_t1[0], 0.00417, 1e-12);
    EXPECT_NEAR(results_t1[1], 0.00009, 1e-12);
    EXPECT_NEAR(results_t1[2], 0.98578, 1e-12);
    EXPECT_NEAR(results_t1[3], 0.00996, 1e-12);
    EXPECT_NEAR(results_t1[4], 0.00417, 1e-12);
    EXPECT_NEAR(results_t1[5], 0.00009, 1e-12);
    EXPECT_NEAR(results_t1[6], 0.98575, 1e-12);
    EXPECT_NEAR(results_t1[7], 0.00996, 1e-12);
    EXPECT_NEAR(results_t1[8], 0.00417, 1e-12);
    EXPECT_NEAR(results_t1[9], 0.00009, 1e-12);
    EXPECT_NEAR(results_t1[10], 0.99574, 1e-12);
}
