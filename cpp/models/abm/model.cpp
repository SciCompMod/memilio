/* 
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Daniel Abele, Majid Abedi, Elisabeth Kluth, Carlotta Gerstein, Martin J. Kuehn, David Kerkmann, Khoa Nguyen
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
#include "abm/model.h"
#include "abm/activity_type.h"
#include "abm/location_id.h"
#include "abm/location_type.h"
#include "abm/intervention_type.h"
#include "abm/model_functions.h"
#include "abm/person.h"
#include "abm/location.h"
#include "abm/mobility_rules.h"
#include "abm/person_id.h"
#include "memilio/epidemiology/age_group.h"
#include "memilio/utils/logging.h"
#include "memilio/utils/mioomp.h"
#include "memilio/utils/stl_util.h"
#include <cassert>
#include <cstdint>

extern "C" {
#include "TwinChainDemonstrator/julia_lib/include/julia_init.h"
}
#include "TwinChainDemonstrator/julia/JuliaTestPkg.h"

namespace mio
{
namespace abm
{

LocationId Model::add_location(LocationType type, uint32_t num_cells)
{
    LocationId id{static_cast<uint32_t>(m_locations.size())};
    m_locations.emplace_back(type, id, parameters.get_num_groups(), m_id, num_cells);
    m_has_locations[size_t(type)] = true;

    // mark caches for rebuild
    m_is_local_population_cache_valid = false;
    m_are_exposure_caches_valid       = false;
    m_exposure_caches_need_rebuild    = true;

    return id;
}

PersonId Model::add_person(const LocationId id, AgeGroup age, ActivityType activity_type)
{
    PersonId person_id = (static_cast<int64_t>(m_id)) << 32 | static_cast<uint32_t>(m_persons.size());
    return add_person(Person(m_rng, get_location(id).get_type(), activity_type, id, m_id, age, person_id));
}

PersonId Model::add_person(Person&& person)
{
    assert(person.get_location() != LocationId::invalid_id() && "Added Person's location must be valid.");
    assert(person.get_location() < LocationId((uint32_t)m_locations.size()) &&
           "Added Person's location is not in Model.");
    assert(person.get_id() != PersonId::invalid_ID() && "Added Person's unique id must be valid.");
    assert(person.get_age() < (AgeGroup)parameters.get_num_groups() && "Added Person's AgeGroup is too large.");
    person.set_assigned_location(ActivityType::Cemetery, m_cemetery_id, m_id);
    m_persons.emplace_back(person);
    m_activeness_statuses.push_back(true);
    m_entered_hospital.push_back(false);
    auto& new_person = m_persons.back();
    if (m_is_local_population_cache_valid) {
        ++m_local_population_cache[new_person.get_location().get()];
        for (CellIndex cell : new_person.get_cells()) {
            auto& local_population_by_age = m_local_population_by_age_cache[new_person.get_location().get()];
            ++local_population_by_age[{cell, new_person.get_age()}];
        }
    }
    return new_person.get_id();
}

void Model::evolve(TimePoint t, TimeSpan dt)
{

    begin_step(t, dt);
    log_info("ABM Model interaction.");
    interaction(t, dt);
    log_info("ABM Model mobility.");
    perform_mobility(t, dt);
}

void Model::interaction(TimePoint t, TimeSpan dt)
{
    const uint32_t num_persons = static_cast<uint32_t>(m_persons.size());
    PRAGMA_OMP(parallel for)
    for (uint32_t person_index = 0; person_index < num_persons; ++person_index) {
        if (m_activeness_statuses[person_index]) {
            assert(m_persons[person_index].get_location_model_id() == m_id &&
                   "Person is not in this model but still active.");
            interact(m_persons[person_index], t, dt);
        }
    }
}

void Model::perform_mobility(TimePoint t, TimeSpan dt)
{
    const uint32_t num_persons = static_cast<uint32_t>(m_persons.size());
    PRAGMA_OMP(parallel for)
    for (uint32_t person_index = 0; person_index < num_persons; ++person_index) {
        if (m_activeness_statuses[person_index]) {
            Person& person    = m_persons[person_index];
            auto personal_rng = PersonalRandomNumberGenerator(m_rng, person);

            auto try_mobility_rule = [&](auto rule) -> bool {
                // run mobility rule and check if change of location can actually happen
                auto target_type = rule(personal_rng, person, t, dt, parameters);
                // the Person cannot move if they have no assigned Location for the target activity, e.g. no workplace
                if (!person.has_assigned_location(target_type)) {
                    return false;
                }
#ifdef MEMILIO_USE_JULIA_LIB
                if (target_type == person.get_activity_type() && person.get_location_type() == LocationType::Hospital) {
                    return true; // person is in Hospital and stays there
                }
#endif
                auto target = person.get_assigned_location(target_type, personal_rng);
                if (target.second == m_id) {
                    const Location& target_location   = get_location(target.first);
                    const LocationId current_location = person.get_location();

                    // the Person cannot move if they do not wear mask as required at targeted location
                    if (target_location.is_mask_required() &&
                        !person.is_compliant(personal_rng, InterventionType::Mask)) {
                        return false;
                    }
                    // the Person cannot move if the capacity of targeted Location is reached
                    if (target_location.get_id() == current_location ||
                        get_number_persons(target_location.get_id()) >= target_location.get_capacity().persons) {
                        return false;
                    }
                    // The person cannot move if he has a positive test result, except he want to go to a hospital, ICU (as a patient) or home.
                    if (!m_testing_strategy.run_and_check(personal_rng, person, target_location, t) &&
                        target_type != ActivityType::Hospital && target_type != ActivityType::ICU &&
                        target_type != ActivityType::Home) {
                        return false;
                    }

                    // update worn mask to target location's requirements
                    if (target_location.is_mask_required()) {
                        // if the current MaskProtection level is lower than required, the Person changes mask
                        if (parameters.get<MaskProtection>()[person.get_mask().get_type()] <
                            parameters.get<MaskProtection>()[target_location.get_required_mask()]) {
                            person.set_mask(target_location.get_required_mask(), t);
                        }
                    }
                    else {
                        person.set_mask(MaskType::None, t);
                    }
                    // all requirements are met, move to target location
                    change_location(person, target_location.get_id(), target_type);
#ifdef MEMILIO_USE_JULIA_LIB
                    if (target_location.get_type() == LocationType::Hospital) {
                        m_entered_hospital[person_index] = true; // person changed its location to hospital
                    }
#endif
                    return true;
                }
                return false;
            };

            for (auto rule : m_mobility_rules) {
                bool applied = try_mobility_rule(rule);
                //only use one mobility rule per person
                if (applied) {
                    break;
                }
            }
        }
    }

#ifdef MEMILIO_USE_JULIA_LIB
    // Call julia hospital function three times a day and update incoming and outgoing persons
    const auto hour = (t + dt).hour_of_day();
    if (hour == 6 || hour == 14 || hour == 22) {
        // Collect persons that entered hospital since last call of julia function
        std::vector<uint32_t> incoming_person_ids;
        std::vector<std::vector<InfectionTuple>> incoming_infection_histories;
        for (uint32_t person_index = 0; person_index < num_persons; ++person_index) {
            if (!m_entered_hospital[person_index]) {
                continue;
            }
            m_entered_hospital[person_index] = false;
            const Person& person             = m_persons[person_index];
            std::vector<InfectionTuple> history;
            if (person.get_infection_state(t + dt) !=
                InfectionState::Susceptible) { // if person is infected or recovered, collect infection history
                for (const auto& [tp, state] : person.get_infection().get_infection_course()) {
                    history.push_back({tp.seconds(), state});
                }
            }
            incoming_person_ids.push_back(person_index);
            incoming_infection_histories.push_back(history);
        }

        std::vector<PersonData> incoming_persons;
        incoming_persons.reserve(incoming_person_ids.size());
        // Build vector of persons entering hospital
        for (size_t i = 0; i < incoming_person_ids.size(); ++i) {
            auto& person = m_persons[incoming_person_ids[i]];
            incoming_persons.push_back(
                {static_cast<int>(incoming_person_ids[i]), static_cast<int>(person.get_age().get()),
                 static_cast<uint32_t>(person.get_activity_type()), incoming_infection_histories[i].data(),
                 incoming_infection_histories[i].size()});
        }
        // Call julia hospital function with incoming persons
        hospital_model(incoming_persons.data(), incoming_persons.size(), (t + dt).hours());
        // Update outgoing persons
    }
#endif

#ifdef MEMILIO_USE_VADERE_COUPLING
    const auto hour = (t + dt).hour_of_day();
    if (hour == 6 || hour == 14 || hour == 22) {
        // call python carehome function
    }
#endif

    // check if a person makes a trip
    size_t num_trips = m_trip_list.num_trips();

    for (; m_trip_list.get_current_index() < num_trips &&
           m_trip_list.get_next_trip_time().seconds() < (t + dt).time_since_midnight().seconds();
         m_trip_list.increase_index()) {
        auto& trip        = m_trip_list.get_next_trip();
        auto& person      = get_person(trip.person_id);
        auto personal_rng = PersonalRandomNumberGenerator(m_rng, person);
        // skip the trip if the person is in quarantine or is dead
        if (person.is_in_quarantine(t, parameters) || person.get_infection_state(t) == InfectionState::Dead) {
            continue;
        }
        auto& target_location = get_location(trip.destination);
        // skip the trip if the Person wears mask as required at targeted location
        if (target_location.is_mask_required() && !person.is_compliant(personal_rng, InterventionType::Mask)) {
            continue;
        }
        // skip the trip if the performed TestingStrategy is positive
        if (!m_testing_strategy.run_and_check(personal_rng, person, target_location, t) &&
            target_location.get_type() != LocationType::Hospital && target_location.get_type() != LocationType::ICU &&
            target_location.get_type() != LocationType::Home) {
            continue;
        }
        // all requirements are met, move to target location
        change_location(person, target_location.get_id(), trip.activity, trip.trip_mode);
        // update worn mask to target location's requirements
        if (target_location.is_mask_required()) {
            // if the current MaskProtection level is lower than required, the Person changes mask
            if (parameters.get<MaskProtection>()[person.get_mask().get_type()] <
                parameters.get<MaskProtection>()[target_location.get_required_mask()]) {
                person.set_mask(target_location.get_required_mask(), t);
            }
        }
        else {
            person.set_mask(MaskType::None, t);
        }
    }
    if (((t).days() < std::floor((t + dt).days()))) {
        m_trip_list.reset_index();
    }
}

void Model::build_compute_local_population_cache() const
{
    PRAGMA_OMP(single)
    {
        log_debug("Building local population cache for ABM.");
        const size_t num_locations = m_locations.size();
        const size_t num_persons   = m_persons.size();
        m_local_population_cache.resize(num_locations);
        m_local_population_by_age_cache.resize(num_locations);

        PRAGMA_OMP(taskloop)
        for (size_t i = 0; i < num_locations; i++) {
            m_local_population_cache[i] = 0;
            m_local_population_by_age_cache[i].resize(
                {CellIndex(m_locations[i].get_cells().size()), AgeGroup(parameters.get_num_groups())});
            for (CellIndex cell = 0; cell < CellIndex(m_locations[i].get_cells().size()); ++cell) {
                for (AgeGroup group = AgeGroup(0); group < AgeGroup(parameters.get_num_groups()); ++group) {
                    auto& local_population_by_age          = m_local_population_by_age_cache[i];
                    local_population_by_age[{cell, group}] = 0;
                }
            }
        } // implicit taskloop barrier
        PRAGMA_OMP(taskloop)
        for (size_t i = 0; i < num_persons; i++) {
            if (m_activeness_statuses[i]) {
                assert(m_persons[i].get_location_model_id() == m_id && "Person is not in this model but still active.");
                ++m_local_population_cache[m_persons[i].get_location().get()];
                for (CellIndex cell : m_persons[i].get_cells()) {
                    auto& local_population_by_age = m_local_population_by_age_cache[m_persons[i].get_location().get()];
                    ++local_population_by_age[{cell, m_persons[i].get_age()}];
                }
            }
        } // implicit taskloop barrier
    } // implicit single barrier
}

void Model::build_exposure_caches()
{
    PRAGMA_OMP(single)
    {
        mio::log_debug("Building exposure caches for ABM.");
        const size_t num_locations = m_locations.size();
        m_air_exposure_rates_cache.resize(num_locations);
        m_contact_exposure_rates_cache.resize(num_locations);
        PRAGMA_OMP(taskloop)
        for (size_t i = 0; i < num_locations; i++) {
            m_air_exposure_rates_cache[i].resize({CellIndex(m_locations[i].get_cells().size()), VirusVariant::Count});
            m_contact_exposure_rates_cache[i].resize({CellIndex(m_locations[i].get_cells().size()), VirusVariant::Count,
                                                      AgeGroup(parameters.get_num_groups())});
        } // implicit taskloop barrier
        m_are_exposure_caches_valid    = false;
        m_exposure_caches_need_rebuild = false;
    } // implicit single barrier
}

void Model::compute_exposure_caches(TimePoint t, TimeSpan dt)
{
    PRAGMA_OMP(single)
    {
        // if cache shape was changed (e.g. by add_location), rebuild it
        if (m_exposure_caches_need_rebuild) {
            build_exposure_caches();
        }
        // use these const values to help omp recognize that the for loops are bounded
        const auto num_locations = m_locations.size();
        const auto num_persons   = m_persons.size();

        // 1) reset all cached values
        // Note: we cannot easily reuse values, as they are time dependent (get_infection_state)
        PRAGMA_OMP(taskloop)
        for (size_t i = 0; i < num_locations; ++i) {
            mio::abm::adjust_contact_rates(m_locations[i], parameters.get_num_groups());
            const auto index         = i;
            auto& local_air_exposure = m_air_exposure_rates_cache[index];
            std::for_each(local_air_exposure.begin(), local_air_exposure.end(), [](auto& r) {
                r = 0.0;
            });
            auto& local_contact_exposure = m_contact_exposure_rates_cache[index];
            std::for_each(local_contact_exposure.begin(), local_contact_exposure.end(), [](auto& r) {
                r = 0.0;
            });
        } // implicit taskloop barrier
        // here is an implicit (and needed) barrier from parallel for

        // 2) add all contributions from each person
        PRAGMA_OMP(taskloop)
        for (size_t i = 0; i < num_persons; ++i) {
            const Person& person = m_persons[i];
            const auto location  = person.get_location().get();
            if (m_activeness_statuses[i]) {
                assert(m_persons[i].get_location_model_id() == m_id && "Person is not in this model but still active.");
                mio::abm::add_exposure_contribution(m_air_exposure_rates_cache[location],
                                                    m_contact_exposure_rates_cache[location], person,
                                                    get_location(person.get_location()), parameters, t, dt);
            }
        } // implicit taskloop barrier

        // 3) normalize contributions for each location

        // make sure that the caches are computed
        if (!m_is_local_population_cache_valid) {
            build_compute_local_population_cache();
            m_is_local_population_cache_valid = true;
        }
        PRAGMA_OMP(taskloop)
        for (size_t location = 0; location < num_locations; ++location) {
            mio::abm::normalize_exposure_contribution(m_contact_exposure_rates_cache[location],
                                                      m_local_population_by_age_cache[location]);
        } // implicit taskloop barrier

    } // implicit single barrier
}

void Model::begin_step(TimePoint t, TimeSpan dt)
{
    if (!m_is_local_population_cache_valid) {
        build_compute_local_population_cache();
        m_is_local_population_cache_valid = true;
    }
    compute_exposure_caches(t, dt);
    m_are_exposure_caches_valid = true;
}

auto Model::get_locations() const -> Range<ConstLocationIterator>
{
    return {m_locations};
}
auto Model::get_locations() -> Range<LocationIterator>
{
    return {m_locations};
}

auto Model::get_persons() const -> Range<ConstPersonIterator>
{
    return {m_persons};
}

auto Model::get_persons() -> Range<PersonIterator>
{
    return {m_persons};
}

auto Model::get_activeness_statuses() const -> Range<ConstActivenessIterator>
{
    return {m_activeness_statuses};
}

auto Model::get_activeness_statuses() -> Range<ActivenessIterator>
{
    return {m_activeness_statuses};
}

std::vector<LocationId> Model::find_locations(ActivityType type, const PersonId person) const
{
    return find_locations(type, get_person(person));
}

size_t Model::get_subpopulation_combined(TimePoint t, InfectionState s) const
{
    // a single pass over all Persons, instead of calling get_subpopulation for every Location
    return std::count_if(m_persons.begin(), m_persons.end(), [&](auto&& p) {
        return p.get_location_model_id() == m_id && p.get_infection_state(t) == s;
    });
}

size_t Model::get_subpopulation_combined_per_location_type(TimePoint t, InfectionState s, LocationType type) const
{
    // a single pass over all Persons, instead of calling get_subpopulation for every Location
    return std::count_if(m_persons.begin(), m_persons.end(), [&](auto&& p) {
        return p.get_location_model_id() == m_id && p.get_location_type() == type && p.get_infection_state(t) == s;
    });
}

TripList& Model::get_trip_list()
{
    return m_trip_list;
}

const TripList& Model::get_trip_list() const
{
    return m_trip_list;
}

TestingStrategy& Model::get_testing_strategy()
{
    return m_testing_strategy;
}

const TestingStrategy& Model::get_testing_strategy() const
{
    return m_testing_strategy;
}

} // namespace abm
} // namespace mio
