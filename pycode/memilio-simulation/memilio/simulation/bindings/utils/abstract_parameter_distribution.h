/* 
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Carlotta Gerstein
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

#ifndef PYMIO_ABSTRACT_PARAMETER_DISTRIBUTION_H
#define PYMIO_ABSTRACT_PARAMETER_DISTRIBUTION_H

#include "memilio/utils/abstract_parameter_distribution.h"
#include "memilio/utils/random_number_generator.h"
#include "pybind_util.h"

namespace py = pybind11;

namespace pymio
{
template <class Dist>
void bind_abstract_parameter_distribution(py::module_& m, std::string const& name)
{
    bind_class<mio::AbstractParameterDistribution, EnablePickling::Never>(m, name.c_str())
        .def(py::init<Dist>(), py::arg("dist"))
        .def("get",
             [](mio::AbstractParameterDistribution& self, mio::RandomNumberGenerator& rng) {
                 return self.get(rng);
             })
        .def("params", &mio::AbstractParameterDistribution::params);

    py::implicitly_convertible<Dist, mio::AbstractParameterDistribution>();
}
} // namespace pymio

#endif //PYMIO_ABSTRACT_PARAMETER_DISTRIBUTION_H
