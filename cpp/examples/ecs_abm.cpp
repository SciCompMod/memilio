/*
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Rene Schmieding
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
#include <entt/entt.hpp> // TODO: verify license

#include "ecs_abm/enum_cast.h"

#include <cassert>
#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <limits>
#include <numeric>
#include <random>
#include <type_traits>
#include <vector>

template <class E>
concept IsCountedEnum = requires {
    std::is_enum_v<E>;
    static_cast<std::underlying_type_t<E>>(E::Count) > 0;
};

namespace ebm
{

enum class LocationId : std::underlying_type_t<entt::entity>
{
    Null = entt::null
};

enum class PersonId : std::underlying_type_t<entt::entity>
{
    Null = entt::null
};

template <IsCountedEnum LocationType>
class LocationProvider
{
    using ArrayType = std::array<LocationId, EnumCast(LocationType::Count)>;
    ArrayType m_assigned_locations;

public:
    LocationProvider(ArrayType assigned_locations)
        : m_assigned_locations(assigned_locations)
    {
    }

    explicit LocationProvider()
    {
        m_assigned_locations.fill(LocationId::Null);
    }

    LocationId get_location(LocationType type) const
    {
        return m_assigned_locations[EnumCast(type)];
    }
    void set_location(LocationId location, LocationType type)
    {
        m_assigned_locations[EnumCast(type)] = location;
    }
};

} // namespace ebm

using Time                  = int;
using GoToSocialEventChance = double;

enum class LocationType
{
    Home,
    School,
    Work,
    SocialEvent,
    Count
};

enum class AgeGroup
{
    age_0_to_4,
    age_5_to_14,
    age_15_to_34,
    age_35_to_59,
    Count
};

void evolve(entt::registry& world)
{
    // interact

    // move
    auto locs = world.view<ebm::LocationId, ebm::LocationProvider<LocationType>>();
    locs.each([&world](auto&& loc, auto&& prov) {
        using enum LocationType;
        auto type = world.get<LocationType>(EnumCast(loc));
        auto time = world.ctx().get<Time>() % 24;

        if (time >= 8 && time < 16 && type == Home) {
            ebm::LocationId new_loc = prov.get_location(School);
            if (new_loc == ebm::LocationId::Null) {
                new_loc = prov.get_location(Work);
            }
            loc = new_loc;
            return;
        }
        if (time >= 16 && (type == School || type == Work)) {
            ebm::LocationId new_loc = prov.get_location(Home);
            if (world.ctx().contains<GoToSocialEventChance>()) {
                std::random_device rnd;
                auto rnd_val = std::uniform_real_distribution<double>(0, 1)(rnd);
                if (rnd_val > world.ctx().get<GoToSocialEventChance>()) {
                    new_loc = prov.get_location(SocialEvent);
                }
            }
            loc = new_loc;
            return;
        }
        if (time >= 21) {
            loc = prov.get_location(Home);
        }
    });

    // end
    world.ctx().get<Time>() += 1;
}

using Household = std::vector<std::array<double, EnumCast(AgeGroup::Count)>>;

struct Infection {
};

EnumCast<size_t> weighted_choice(auto&& weights)
{
    std::uniform_real_distribution<double> unidist;
    std::random_device rnd;
    double rnd_val = unidist(rnd) * std::accumulate(weights.begin(), weights.end(), 0.0);
    for (auto w = weights.begin(); w != weights.end(); ++w) {
        rnd_val -= *w;
        if (rnd_val <= 0) {
            return EnumCast(std::distance(weights.begin(), w));
        }
    }
    assert(false && "Weighted choice out of bounds!");
    return EnumCast<size_t>(-1); // This should never be reached
}

int main()
{
    constexpr size_t num_age_groups = EnumCast(AgeGroup::Count);

    // config
    std::array<double, num_age_groups> child  = {1, 1, 0, 0};
    std::array<double, num_age_groups> parent = {0, 0, 1, 1};

    std::vector<std::pair<int, Household>> households = {
        {10, {parent, child}}, //
        {10, {parent, parent, child}}, //
        // {10, {parent, parent,child, child}},
    };

    double initially_infected = 0.1;

    std::array<bool, num_age_groups> school_age = {0, 1, 0, 0};
    std::array<bool, num_age_groups> work_age   = {0, 0, 1, 1};

    std::vector<double> school_weights{2, 1};
    std::vector<double> workplace_weights   = {1, 1, 1};
    std::vector<double> socialevent_weights = {1};

    // derived variables
    std::vector<ebm::LocationId> schools;
    std::vector<ebm::LocationId> workplaces;
    std::vector<ebm::LocationId> socialevents;

    const size_t population_size =
        std::accumulate(households.begin(), households.end(), 0, [](auto&& sum, const auto& house) {
            return sum + house.first * house.second.size();
        });
    const std::vector<size_t> pre_infected = [&]() {
        std::random_device rnd;
        const size_t n = initially_infected * population_size;
        std::vector<size_t> pi(n);
        for (size_t i = 0; i < n; i++) {
            pi[i] = std::uniform_int_distribution<size_t>(i, population_size - i)(rnd);
        }
        return pi;
    }();

    // the good stuff
    entt::registry world;

    world.ctx().emplace<Time>(0);

    // add locations
    const auto create_location_entities = [&world](auto& locations, const auto& weights, LocationType type) {
        locations.resize(weights.size());
        for (size_t i = 0; i < weights.size(); i++) {
            auto id = world.create();
            locations.push_back(EnumCast(id));
            world.emplace<LocationType>(id, type);
        }
    };
    create_location_entities(schools, school_weights, LocationType::School);
    create_location_entities(workplaces, workplace_weights, LocationType::Work);
    create_location_entities(socialevents, socialevent_weights, LocationType::SocialEvent);

    // add population
    size_t population_ctr = 0;
    auto infection_itr    = pre_infected.begin();
    for (const auto& house : households) {
        for (int i = 0; i < house.first; i++) {
            ebm::LocationId home_id = EnumCast(world.create());
            world.emplace<LocationType>(EnumCast(home_id), LocationType::Home);

            for (const auto& member : house.second) {
                auto id = world.create();
                world.emplace<ebm::LocationId>(id, home_id);

                AgeGroup age = weighted_choice(member);
                world.emplace<AgeGroup>(id, age);

                ebm::LocationProvider<LocationType> lp;
                lp.set_location(home_id, LocationType::Home);
                lp.set_location(weighted_choice(socialevent_weights), LocationType::SocialEvent);
                if (school_age[EnumCast(age)]) {
                    lp.set_location(weighted_choice(school_weights), LocationType::School);
                }
                if (work_age[EnumCast(age)]) {
                    lp.set_location(weighted_choice(workplace_weights), LocationType::Work);
                }
                world.emplace<ebm::LocationProvider<LocationType>>(id, lp);

                if (population_ctr == *infection_itr) {
                    world.emplace<Infection>(id);
                    ++infection_itr;
                }

                population_ctr++;
            }
        }
    }

    evolve(world);
}
