#include <cstdint>
#include "JuliaTestPkg.h"
#include <pybind11/embed.h>
#include <pybind11/stl.h>

namespace py = pybind11;

struct CarehomePersonData {
    int id, age_group;
    uint32_t activity_type;
    std::vector<InfectionTuple> infection_history;
    double enter_time;
    double exit_time;
    double viral_shed;
};

PYBIND11_EMBEDDED_MODULE(person_data, m)
{
    py::enum_<mio::abm::InfectionState>(m, "InfectionState")
        .value("Susceptible", mio::abm::InfectionState::Susceptible)
        .value("Exposed", mio::abm::InfectionState::Exposed)
        .value("InfectedNoSymptoms", mio::abm::InfectionState::InfectedNoSymptoms)
        .value("InfectedSymptoms", mio::abm::InfectionState::InfectedSymptoms)
        .value("InfectedSevere", mio::abm::InfectionState::InfectedSevere)
        .value("InfectedCritical", mio::abm::InfectionState::InfectedCritical)
        .value("Recovered", mio::abm::InfectionState::Recovered)
        .value("Dead", mio::abm::InfectionState::Dead);

    py::class_<InfectionTuple>(m, "InfectionTuple")
        .def(py::init<>())
        .def_readwrite("time_point", &InfectionTuple::time_point)
        .def_readwrite("infection_state", &InfectionTuple::infection_state);

    py::class_<CarehomePersonData>(m, "CarehomePersonData")
        .def(py::init<>())
        .def_readwrite("id", &CarehomePersonData::id)
        .def_readwrite("age_group", &CarehomePersonData::age_group)
        .def_readwrite("activity_type", &CarehomePersonData::activity_type)
        .def_readwrite("infection_history", &CarehomePersonData::infection_history)
        .def_readwrite("enter_time", &CarehomePersonData::enter_time)
        .def_readwrite("exit_time", &CarehomePersonData::exit_time)
        .def_readwrite("viral_shed", &CarehomePersonData::viral_shed);
}