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
#include "ode_sird_endemic/model.h"
#include "memilio/compartments/simulation.h"
#include <iostream>

int main()
{
    using FP = double;
    mio::osirdendemic::Model<FP> model;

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

    // simulate
    double t0   = 0.0;
    double tmax = 100.0; // days
    double dt   = 1.0; // daily output
    auto result = mio::simulate(t0, tmax, dt, model);

    // print results
    result.print_table({"S_A", "I_A", "R_A", "D_A", "S_B", "I_B", "R_B", "D_B", "S_C", "I_C", "R_C"});
    return 0;
}
