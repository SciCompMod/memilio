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

#ifndef SIRDENDEMIC_PARAMETERS_H
#define SIRDENDEMIC_PARAMETERS_H

#include "memilio/epidemiology/age_group.h"
#include "memilio/epidemiology/uncertain_matrix.h"
#include "memilio/utils/custom_index_array.h"
#include "memilio/utils/parameter_set.h"
#include "memilio/utils/uncertain_value.h"
#include "memilio/math/eigen.h"
#include <string>

namespace mio
{
namespace osirdendemic
{

/**************************************
 * Define Parameters of the SIR model *
 **************************************/

template <typename FP>
struct TimeInfectious {
    using Type = UncertainValue<FP>;

    static Type get_default()
    {
        return Type(10);
    }

    static std::string name()
    {
        return "TimeInfectious";
    }
};

template <typename FP>
struct ForceOfInfection {
    using Type = UncertainValue<FP>;

    static Type get_default()
    {
        return Type(1);
    }

    static std::string name()
    {
        return "ForceOfInfection";
    }
};

template <typename FP>
struct RecoveryRate {
    using Type = UncertainValue<FP>;

    static Type get_default()
    {
        return Type(0.99);
    }

    static std::string name()
    {
        return "RecoveryRate";
    }
};

template <typename FP>
struct BirthRate {
    using Type = UncertainValue<FP>;

    static Type get_default()
    {
        return Type(6.3e-5);
    }

    static std::string name()
    {
        return "BirthRate";
    }
};

template <typename FP>
struct DeathRate {
    using Type = UncertainValue<FP>;

    static Type get_default()
    {
        return Type(4e-5);
    }

    static std::string name()
    {
        return "DeathRate";
    }
};

template <typename FP>
using Parameters =
    mio::ParameterSet<TimeInfectious<FP>, RecoveryRate<FP>, ForceOfInfection<FP>, BirthRate<FP>, DeathRate<FP>>;

} // namespace osirdendemic
} // namespace mio

#endif // SIRDENDEMIC_PARAMETERS_H
