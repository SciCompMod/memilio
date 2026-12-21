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

#include "ode_seir/model.h"
#include "memilio/compartments/simulation.h"
#include "memilio/data/analyze_result.h"
#include "memilio/math/runge_kutta.h"
#include "memilio/mobility/metapopulation_mobility_instant.h"
#include "memilio/utils/logging.h"

#include <iostream>

/*
 * Graph simulation of two regions with daily commuting, computed with the stage-aligned Runge-Kutta scheme.
 */
int main()
{
    mio::set_log_level(mio::LogLevel::warn);

    const ScalarType t0   = 0.;
    const ScalarType tmax = 30.;
    const ScalarType dt   = 0.5; // commuters leave and return every half day

    mio::oseir::Model<ScalarType> model(1);
    model.parameters.set<mio::oseir::TimeExposed<ScalarType>>(5.2);
    model.parameters.set<mio::oseir::TimeInfected<ScalarType>>(6);
    model.parameters.set<mio::oseir::TransmissionProbabilityOnContact<ScalarType>>(0.1);
    mio::ContactMatrixGroup<ScalarType>& contact_matrix =
        model.parameters.get<mio::oseir::ContactPatterns<ScalarType>>();
    contact_matrix[0].get_baseline().setConstant(2.7);

    // the infection starts in the first region
    auto model_region1 = model;
    auto model_region2 = model;

    model_region1.populations[{mio::AgeGroup(0), mio::oseir::InfectionState::Susceptible}] = 9800;
    model_region1.populations[{mio::AgeGroup(0), mio::oseir::InfectionState::Exposed}]     = 100;
    model_region1.populations[{mio::AgeGroup(0), mio::oseir::InfectionState::Infected}]    = 100;
    model_region2.populations[{mio::AgeGroup(0), mio::oseir::InfectionState::Susceptible}] = 10000;

    mio::Graph<mio::SimulationNode<ScalarType, mio::Simulation<ScalarType, mio::oseir::Model<ScalarType>>>,
               mio::MobilityEdge<ScalarType>>
        graph;
    graph.add_node(1001, model_region1, t0);
    graph.add_node(1002, model_region2, t0);
    graph.add_edge(0, 1, Eigen::VectorX<ScalarType>::Constant((size_t)mio::oseir::InfectionState::Count, 0.1));
    graph.add_edge(1, 0, Eigen::VectorX<ScalarType>::Constant((size_t)mio::oseir::InfectionState::Count, 0.1));

    // Use an RKIntegratorCore that records the stages in order to use the stage-aligned scheme.
    // Here, we use the classical Runge-Kutta method with fixed steps of 1/8 day. 
    // Adaptive steps are also possible with the default RKIntegratorCore (Runge-Kutta-Fehlberg 4(5)).
    for (auto& node : graph.nodes()) {
        auto core = std::make_unique<mio::RKIntegratorCore<ScalarType>>(mio::Tableau<ScalarType>::classical_rk4());
        core->set_stage_recording(true);
        node.property.get_simulation().set_integrator_core(std::move(core));
        node.property.get_simulation().get_dt() = 0.125;
    }

    auto sim = mio::make_mobility_sim<ScalarType>(t0, dt, std::move(graph));
    sim.advance(tmax);

    for (auto& node : sim.get_graph().nodes()) {
        std::cout << "Region " << node.id << ":\n";
        auto result = mio::interpolate_simulation_result(node.property.get_result());
        result.print_table({"S", "E", "I", "R"});
    }
}
