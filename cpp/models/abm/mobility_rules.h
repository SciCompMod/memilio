/* 
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Daniel Abele, Majid Abedi, Elisabeth Kluth, Khoa Nguyen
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
#ifndef MIO_ABM_MOBILITY_RULES_H
#define MIO_ABM_MOBILITY_RULES_H

#include "abm/activity_type.h"
#include "abm/parameters.h"
#include "abm/time.h"
#include "abm/person.h"

#include <vector>

namespace mio
{
namespace abm
{

/// @brief Function pointer type of the rules for mobility between Location%s.
using MobilityRuleType = ActivityType (*)(PersonalRandomNumberGenerator&, const Person&, TimePoint, TimeSpan,
                                          const Parameters&);

/**
 * @name Rules for mobility between Location%s.
 * @param[inout] rng PersonalRandomNumberGenerator for the person.
 * @param[in] p Person the rule is applied to.
 * @param[in] t Current time.
 * @param[in] dt Length of the time step.
 * @param[in] params Mobility parameters.
 * @return Location that the Person moves to if the rule is applied, the current Location of the person 
 * if the rule is not applied because of age, time, etc.
 * 
 * @{
 */
/**
 * @brief Completely random mobility to any other Location.
 */
ActivityType random_mobility(PersonalRandomNumberGenerator& rng, const Person& p, TimePoint t, TimeSpan dt,
                             const Parameters& params);

/**
 * @brief School age children go to school in the morning and return later in the day.
 */
ActivityType go_to_school(PersonalRandomNumberGenerator& rng, const Person& p, TimePoint t, TimeSpan dt,
                          const Parameters& params);

/** 
 * @brief Adults may go shopping in their free time.
 */
ActivityType go_to_shop(PersonalRandomNumberGenerator& rng, const Person& person, TimePoint t, TimeSpan dt,
                        const Parameters& params);

/**
 * @brief Person%s might go to social events.
 */
ActivityType go_to_recreation(PersonalRandomNumberGenerator& rng, const Person& person, TimePoint t, TimeSpan dt,
                              const Parameters& params);

/**
 * @brief Adults go to work in the morning and return later in the day.
 */
ActivityType go_to_work(PersonalRandomNumberGenerator& rng, const Person& person, TimePoint t, TimeSpan dt,
                        const Parameters& params);

/**
 * @brief Small children go to daycare in the morning and return later in the day.
 */
ActivityType go_to_daycare(PersonalRandomNumberGenerator& rng, const Person& person, TimePoint t, TimeSpan dt,
                           const Parameters& params);

/**
 * @brief University students go to university in the morning and return later in the day.
 */
ActivityType go_to_university(PersonalRandomNumberGenerator& rng, const Person& person, TimePoint t, TimeSpan dt,
                              const Parameters& params);

/**
 * @brief Person%s who are in quarantine should go home.
 */
ActivityType go_to_quarantine(PersonalRandomNumberGenerator& rng, const Person& person, TimePoint /*t*/,
                              TimeSpan /*dt*/, const Parameters& /*params*/);

/**
 * @brief Infected Person%s may be hospitalized.
 */
ActivityType go_to_hospital(PersonalRandomNumberGenerator& rng, const Person& p, TimePoint t, TimeSpan dt,
                            const Parameters& params);

/**
 * @brief Person%s in the hospital may be put in intensive care.
 */
ActivityType go_to_icu(PersonalRandomNumberGenerator& rng, const Person& p, TimePoint t, TimeSpan dt,
                       const Parameters& params);

/**
 * @brief Person%s in the hospital/icu return home when they recover.
 */
ActivityType return_home_when_recovered(PersonalRandomNumberGenerator& rng, const Person& person, TimePoint t,
                                        TimeSpan dt, const Parameters& params);

/**
 * @brief Person%s in the icu go to cemetery when they are dead.
 */
ActivityType get_buried(PersonalRandomNumberGenerator& rng, const Person& person, TimePoint t, TimeSpan dt,
                        const Parameters& params);
/**@}*/

/**
 * @brief Get the default mobility rules.
 * The order of the rules matters, as at most one rule is applied per Person and time step.
 * @return Vector with the default mobility rules, in the order in which they are checked.
 */
std::vector<MobilityRuleType> default_mobility_rules();

} // namespace abm
} // namespace mio

#endif //MIO_ABM_MOBILITY_RULES_H
