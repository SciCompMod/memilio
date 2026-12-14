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

#ifndef ODESIRDENDEMIC_MODEL_H
#define ODESIRDENDEMIC_MODEL_H

#include "memilio/compartments/compartmental_model.h"
#include "memilio/epidemiology/age_group.h"
#include "memilio/epidemiology/populations.h"
#include "memilio/epidemiology/contact_matrix.h"
#include "ode_sird_endemic/infection_state.h"
#include "ode_sird_endemic/parameters.h"

namespace mio
{
namespace osirdendemic
{

/********************
 * define the model *
 ********************/

template <typename FP = ScalarType>
class Model : public mio::CompartmentalModel<FP, InfectionState, mio::Populations<FP, InfectionState>, Parameters<FP>>
{
    using Base = mio::CompartmentalModel<FP, InfectionState, mio::Populations<FP, InfectionState>, Parameters<FP>>;

public:
    using typename Base::ParameterSet;
    using typename Base::Populations;

    Model(const Populations& pop, const ParameterSet& params)
        : Base(pop, params)
    {
    }

    Model()
        : Base(Populations({InfectionState::Count}, 0.), ParameterSet())
    {
    }

    void get_derivatives(Eigen::Ref<const Eigen::VectorX<FP>> pop, Eigen::Ref<const Eigen::VectorX<FP>> y, FP /* t */,
                         Eigen::Ref<Eigen::VectorX<FP>> dydt) const override
    {
        const Parameters<FP>& params = this->parameters;

        size_t S_A = this->populations.get_flat_index({InfectionState::Susceptible_A});
        size_t I_A = this->populations.get_flat_index({InfectionState::Infectious_A});
        size_t R_A = this->populations.get_flat_index({InfectionState::Recovered_A});
        size_t D_A = this->populations.get_flat_index({InfectionState::Deceased_A});
        size_t S_B = this->populations.get_flat_index({InfectionState::Susceptible_B});
        size_t I_B = this->populations.get_flat_index({InfectionState::Infectious_B});
        size_t R_B = this->populations.get_flat_index({InfectionState::Recovered_B});
        size_t D_B = this->populations.get_flat_index({InfectionState::Deceased_B});
        size_t S_C = this->populations.get_flat_index({InfectionState::Susceptible_C});
        size_t I_C = this->populations.get_flat_index({InfectionState::Infectious_C});
        size_t R_C = this->populations.get_flat_index({InfectionState::Recovered_C});

        dydt[S_A] = params.template get<BirthRate<FP>>() -
                    params.template get<ForceOfInfection<FP>>() * y[S_A] * pop[I_A] -
                    params.template get<BirthRate<FP>>() * y[S_A];
        dydt[I_A] = params.template get<ForceOfInfection<FP>>() * y[S_A] * pop[I_A] -
                    (1 / params.template get<TimeInfectious<FP>>() + params.template get<BirthRate<FP>>()) * pop[I_A];
        dydt[R_A] = (params.template get<RecoveryRate<FP>>() / params.template get<TimeInfectious<FP>>()) * pop[I_A] -
                    params.template get<BirthRate<FP>>() * y[R_A];
        dydt[D_A] =
            ((1 - params.template get<RecoveryRate<FP>>()) / params.template get<TimeInfectious<FP>>()) * pop[I_A] -
            params.template get<BirthRate<FP>>() * y[D_A];
        dydt[S_B] =
            params.template get<BirthRate<FP>>() - params.template get<ForceOfInfection<FP>>() * y[S_B] * pop[I_B] -
            params.template get<BirthRate<FP>>() * y[S_B] - params.template get<DeathRate<FP>>() * y[S_B] * y[D_B];
        dydt[I_B] = params.template get<ForceOfInfection<FP>>() * y[S_B] * pop[I_B] -
                    (1 / params.template get<TimeInfectious<FP>>() + params.template get<BirthRate<FP>>()) * pop[I_B] -
                    params.template get<DeathRate<FP>>() * y[I_B] * y[D_B];
        dydt[R_B] = (params.template get<RecoveryRate<FP>>() / params.template get<TimeInfectious<FP>>()) * pop[I_B] -
                    params.template get<BirthRate<FP>>() * y[R_B] -
                    params.template get<DeathRate<FP>>() * y[R_B] * y[D_B];
        dydt[D_B] =
            ((1 - params.template get<RecoveryRate<FP>>()) / params.template get<TimeInfectious<FP>>()) * pop[I_B] -
            params.template get<BirthRate<FP>>() * y[D_B] - params.template get<DeathRate<FP>>() * y[D_B] * y[D_B];
        dydt[S_C] = params.template get<BirthRate<FP>>() -
                    params.template get<ForceOfInfection<FP>>() * y[S_C] * pop[I_C] -
                    params.template get<BirthRate<FP>>() * y[S_C] +
                    ((1 - params.template get<RecoveryRate<FP>>()) / params.template get<TimeInfectious<FP>>()) *
                        y[S_C] * pop[I_C];
        dydt[I_C] = params.template get<ForceOfInfection<FP>>() * y[S_C] * pop[I_C] -
                    (1 / params.template get<TimeInfectious<FP>>() + params.template get<BirthRate<FP>>()) * pop[I_C] +
                    ((1 - params.template get<RecoveryRate<FP>>()) / params.template get<TimeInfectious<FP>>()) *
                        y[I_C] * pop[I_C];
        dydt[R_C] = (params.template get<RecoveryRate<FP>>() / params.template get<TimeInfectious<FP>>()) * pop[I_C] -
                    params.template get<BirthRate<FP>>() * y[R_C] +
                    ((1 - params.template get<RecoveryRate<FP>>()) / params.template get<TimeInfectious<FP>>()) *
                        y[R_C] * pop[I_C];
    }

    /**
     * serialize this.
     * @see mio::serialize
     */
    template <class IOContext>
    void serialize(IOContext& io) const
    {
        auto obj = io.create_object("Model");
        obj.add_element("Parameters", this->parameters);
        obj.add_element("Populations", this->populations);
    }

    /**
     * deserialize an object of this class.
     * @see mio::deserialize
     */
    template <class IOContext>
    static IOResult<Model> deserialize(IOContext& io)
    {
        auto obj = io.expect_object("Model");
        auto par = obj.expect_element("Parameters", Tag<ParameterSet>{});
        auto pop = obj.expect_element("Populations", Tag<Populations>{});
        return apply(
            io,
            [](auto&& par_, auto&& pop_) {
                return Model{pop_, par_};
            },
            par, pop);
    }
};

} // namespace osirdendemic
} // namespace mio

#endif // ODESIRDENDEMIC_MODEL_H
