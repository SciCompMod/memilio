/* 
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Martin Siggel, Daniel Abele, Martin J. Kuehn, Jan Kleinert, Maximilian Betz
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
#include "utils/parameter_distributions.h"
#include "memilio/utils/random_number_generator.h"
#include "pybind_util.h"
#include "memilio/utils/parameter_distributions.h"
#include "utils/abstract_parameter_distribution.h"

namespace py = pybind11;

namespace pymio
{

void bind_parameter_distribution(py::module_& m, std::string const& name)
{
    bind_class<mio::ParameterDistribution, EnablePickling::Never>(m, name.c_str())
        .def("add_predefined_sample", &mio::ParameterDistribution::add_predefined_sample)
        .def("remove_predefined_samples", &mio::ParameterDistribution::remove_predefined_samples)
        .def("get_sample", [](mio::ParameterDistribution& self) {
            return self.get_sample(mio::thread_local_rng());
        });
}

void bind_parameter_distribution_normal(py::module_& m, std::string const& name)
{
    bind_class<mio::ParameterDistributionNormal, EnablePickling::IfAvailable, mio::ParameterDistribution>(m,
                                                                                                          name.c_str())
        .def(py::init<double, double, double, double, double>(), py::arg("lb"), py::arg("ub"), py::arg("mean"),
             py::arg("std_dev"), py::arg("quantile"))
        .def(py::init<double, double, double, double>(), py::arg("lb"), py::arg("ub"), py::arg("mean"),
             py::arg("quantile"))
        .def(py::init<double, double>(), py::arg("mean"), py::arg("std_dev"))
        .def_property("mean", &mio::ParameterDistributionNormal::get_mean, &mio::ParameterDistributionNormal::set_mean)
        .def_property("standard_dev", &mio::ParameterDistributionNormal::get_standard_dev,
                      &mio::ParameterDistributionNormal::set_standard_dev);
}

void bind_parameter_distribution_lognormal(py::module_& m, std::string const& name)
{
    bind_class<mio::ParameterDistributionLogNormal, EnablePickling::IfAvailable, mio::ParameterDistribution>(
        m, name.c_str())
        .def(py::init<double, double>(), py::arg("log_mean"), py::arg("log_stddev"))
        .def_property_readonly("log_mean", &mio::ParameterDistributionLogNormal::get_log_mean)
        .def_property_readonly("log_standard_dev", &mio::ParameterDistributionLogNormal::get_log_stddev);
    bind_abstract_parameter_distribution<mio::ParameterDistributionLogNormal>(m, "_Abstract" + std::string(name));
}

void bind_parameter_distribution_uniform(py::module_& m, std::string const& name)
{
    bind_class<mio::ParameterDistributionUniform, EnablePickling::IfAvailable, mio::ParameterDistribution>(m,
                                                                                                           name.c_str())
        .def(py::init<double, double>(), py::arg("lb"), py::arg("ub"))
        .def_property_readonly("lower_bound", &mio::ParameterDistributionUniform::get_lower_bound)
        .def_property_readonly("upper_bound", &mio::ParameterDistributionUniform::get_upper_bound);
}

} // namespace pymio
