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

/*
 * Training data for the ABM GNN surrogate (pycode/memilio-surrogatemodel/memilio/surrogatemodel/abm_gnn).
 *
 * One run simulates a single mobility-based ABM whose locations are split into logical regions. People live
 * in a home region, work partly in other regions (gravity model) and use shops, recreation, hospital and ICU
 * of their home region. Per run the following CSV files are written to --output_dir:
 *   global_features.csv    scenario parameters, ids and seeds (one row)
 *   region_features.csv    households, population and age structure per region
 *   edge_features.csv      assigned persons per (home region, activity region, purpose, age group)
 *   location_features.csv  number and capacity of locations per region and location type at day 0
 *   node_state.csv         persons per (day, home region, age group, infection state)
 *
 * All runs of a scenario share the population and the observable infection states at t0 (initial_seed).
 * The hidden infection courses and the simulation itself use the replicate-specific simulation_seed.
 */

#include "abm/household.h"
#include "abm/infection.h"
#include "abm/location_type.h"
#include "abm/lockdown_rules.h"
#include "abm/model.h"
#include "abm/simulation.h"
#include "abm/time.h"
#include "memilio/utils/logging.h"
#include "memilio/utils/parameter_distributions.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <tuple>
#include <vector>

namespace
{

constexpr size_t num_age_groups       = 4;
constexpr size_t num_infection_states = static_cast<size_t>(mio::abm::InfectionState::Count);
constexpr size_t num_location_types   = static_cast<size_t>(mio::abm::LocationType::Count);

const auto age_group_0_to_4   = mio::AgeGroup(0);
const auto age_group_5_to_14  = mio::AgeGroup(1);
const auto age_group_15_to_34 = mio::AgeGroup(2);
const auto age_group_35_to_59 = mio::AgeGroup(3);

const std::array<const char*, num_infection_states> state_names{"S", "E", "I_NS", "I_Sy", "I_Sev", "I_Crit", "R", "D"};
static_assert(num_location_types == 12, "Update location_type_names when mio::abm::LocationType changes.");
const std::array<const char*, num_location_types> location_type_names{"Home",
                                                                      "School",
                                                                      "Office",
                                                                      "Work",
                                                                      "Recreation",
                                                                      "BasicsShop",
                                                                      "Hospital",
                                                                      "ICU",
                                                                      "Car",
                                                                      "PublicTransport",
                                                                      "TransportWithoutContact",
                                                                      "Cemetery"};

struct Config {
    size_t num_regions              = 64;
    size_t households_per_region    = 40;
    double population_heterogeneity = 0.8;
    size_t num_days                 = 90;
    size_t run_id                   = 0;
    size_t scenario_id              = 0;
    size_t replicate_id             = 0;
    uint32_t initial_seed           = 42;
    uint32_t simulation_seed        = 42;
    double transmission_base        = 0.12;
    bool sample_scenario            = false;
    // Scenario parameters; overwritten by --sample_scenario.
    double transmission_scale     = 1.0;
    double contact_rate_work      = 20.0;
    double contact_rate_school    = 20.0;
    double contact_rate_social    = 5.0;
    double contact_rate_shop      = 20.0;
    double initial_infected_frac  = 0.01;
    double initial_recovered_frac = 0.0;
    double commuter_fraction      = 0.2;
    int lockdown_day              = 10;
    double lockdown_strength      = 0.9;
    std::vector<size_t> region_households;
    std::string output_dir = "abm_surrogate_data";
};

Config parse_args(int argc, char** argv)
{
    Config cfg;
    const std::map<std::string, std::function<void(const std::string&)>> options{
        {"--num_regions",
         [&](auto v) {
             cfg.num_regions = std::stoul(v);
         }},
        {"--households_per_region",
         [&](auto v) {
             cfg.households_per_region = std::stoul(v);
         }},
        {"--population_heterogeneity",
         [&](auto v) {
             cfg.population_heterogeneity = std::stod(v);
         }},
        {"--num_days",
         [&](auto v) {
             cfg.num_days = std::stoul(v);
         }},
        {"--run_id",
         [&](auto v) {
             cfg.run_id = std::stoul(v);
         }},
        {"--scenario_id",
         [&](auto v) {
             cfg.scenario_id = std::stoul(v);
         }},
        {"--replicate_id",
         [&](auto v) {
             cfg.replicate_id = std::stoul(v);
         }},
        {"--initial_seed",
         [&](auto v) {
             cfg.initial_seed = static_cast<uint32_t>(std::stoul(v));
         }},
        {"--simulation_seed",
         [&](auto v) {
             cfg.simulation_seed = static_cast<uint32_t>(std::stoul(v));
         }},
        {"--transmission_base",
         [&](auto v) {
             cfg.transmission_base = std::stod(v);
         }},
        {"--transmission_scale",
         [&](auto v) {
             cfg.transmission_scale = std::stod(v);
         }},
        {"--contact_rate_work",
         [&](auto v) {
             cfg.contact_rate_work = std::stod(v);
         }},
        {"--contact_rate_school",
         [&](auto v) {
             cfg.contact_rate_school = std::stod(v);
         }},
        {"--contact_rate_social",
         [&](auto v) {
             cfg.contact_rate_social = std::stod(v);
         }},
        {"--contact_rate_shop",
         [&](auto v) {
             cfg.contact_rate_shop = std::stod(v);
         }},
        {"--initial_infected_frac",
         [&](auto v) {
             cfg.initial_infected_frac = std::stod(v);
         }},
        {"--initial_recovered_frac",
         [&](auto v) {
             cfg.initial_recovered_frac = std::stod(v);
         }},
        {"--commuter_fraction",
         [&](auto v) {
             cfg.commuter_fraction = std::stod(v);
         }},
        {"--lockdown_day",
         [&](auto v) {
             cfg.lockdown_day = std::stoi(v);
         }},
        {"--lockdown_strength",
         [&](auto v) {
             cfg.lockdown_strength = std::stod(v);
         }},
        {"--output_dir",
         [&](auto v) {
             cfg.output_dir = v;
         }},
    };
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--sample_scenario") {
            cfg.sample_scenario = true;
        }
        else if (options.count(arg) && i + 1 < argc) {
            options.at(arg)(argv[++i]);
        }
        else {
            if (arg != "--help") {
                std::cerr << "Unknown or incomplete option " << arg << ".\n";
            }
            std::cerr << "Options: --sample_scenario";
            for (const auto& option : options) {
                std::cerr << " " << option.first;
            }
            std::cerr << "\n";
            std::exit(arg == "--help" ? 0 : 1);
        }
    }
    return cfg;
}

/// Scenario parameters drawn deterministically from the scenario id (identical for all replicates).
void sample_scenario_parameters(Config& cfg)
{
    std::seed_seq seed_sequence{static_cast<uint32_t>(cfg.scenario_id), 0x51cedu};
    std::mt19937 rng(seed_sequence);
    auto uniform = [&rng](double low, double high) {
        return std::uniform_real_distribution<double>(low, high)(rng);
    };
    // The order of the draws defines the parameters of each scenario id. Do not reorder.
    cfg.transmission_scale      = std::exp(uniform(std::log(0.35), std::log(3.0)));
    cfg.contact_rate_work       = uniform(5.0, 30.0);
    cfg.contact_rate_school     = uniform(5.0, 30.0);
    cfg.contact_rate_social     = uniform(1.0, 20.0);
    cfg.contact_rate_shop       = uniform(5.0, 30.0);
    cfg.initial_infected_frac   = uniform(0.002, 0.03);
    cfg.initial_recovered_frac  = uniform(0.0, 0.20);
    cfg.commuter_fraction       = uniform(0.05, 0.40);
    cfg.lockdown_strength       = uniform(0.0, 0.95);
    const auto max_lockdown_day = static_cast<int>(std::min<size_t>(std::max<size_t>(cfg.num_days, 1), 40));
    cfg.lockdown_day            = std::uniform_int_distribution<int>(0, max_lockdown_day)(rng);
}

/// Households per region: log-normal multipliers drawn from the scenario id, normalized to mean one.
std::vector<size_t> sample_region_households(const Config& cfg)
{
    std::seed_seq seed_sequence{static_cast<uint32_t>(cfg.scenario_id), 0x706f7075u};
    std::mt19937 rng(seed_sequence);
    std::lognormal_distribution<double> distribution(0.0, std::clamp(cfg.population_heterogeneity, 0.0, 0.95));
    std::vector<double> multipliers(cfg.num_regions);
    for (auto& multiplier : multipliers) {
        multiplier = distribution(rng);
    }
    const auto mean = std::accumulate(multipliers.begin(), multipliers.end(), 0.0) / multipliers.size();
    std::vector<size_t> households;
    for (const auto multiplier : multipliers) {
        households.push_back(static_cast<size_t>(
            std::max(1.0, std::round(static_cast<double>(cfg.households_per_region) * multiplier / mean))));
    }
    return households;
}

/// Log-normal duration with the given mean in days.
mio::AbstractParameterDistribution lognormal_with_mean(double mean, double sigma = 0.3)
{
    return mio::AbstractParameterDistribution(
        mio::ParameterDistributionLogNormal(std::log(mean) - 0.5 * sigma * sigma, sigma));
}

/**
 * Age-specific COVID-19 parameters of the ODE GNN surrogate for the age groups 0-4, 5-14, 15-34 and 35-59.
 */
void set_parameters(mio::abm::Model& model, const Config& cfg)
{
    const std::array<double, num_age_groups> time_no_symptoms{2.74, 2.74, 2.565, 2.565};
    const std::array<double, num_age_groups> time_symptoms{7.02625, 7.02625, 7.0665, 6.9385};
    const std::array<double, num_age_groups> time_severe{5.0, 5.0, 5.925, 7.55};
    const std::array<double, num_age_groups> time_critical{6.95, 6.95, 6.86, 17.36};
    const std::array<double, num_age_groups> recovered_per_no_symptoms{0.25, 0.25, 0.2, 0.2};
    const std::array<double, num_age_groups> severe_per_symptoms{0.0075, 0.0075, 0.019, 0.0615};
    const std::array<double, num_age_groups> critical_per_severe{0.075, 0.075, 0.075, 0.15};
    const std::array<double, num_age_groups> deaths_per_critical{0.05, 0.05, 0.14, 0.14};

    auto& params = model.parameters;
    for (size_t age = 0; age < num_age_groups; ++age) {
        const auto index =
            mio::Index<mio::abm::VirusVariant, mio::AgeGroup>(mio::abm::VirusVariant::Wildtype, mio::AgeGroup(age));
        params.get<mio::abm::TimeExposedToNoSymptoms>()[index]           = lognormal_with_mean(3.335);
        params.get<mio::abm::TimeInfectedNoSymptomsToSymptoms>()[index]  = lognormal_with_mean(time_no_symptoms[age]);
        params.get<mio::abm::TimeInfectedNoSymptomsToRecovered>()[index] = lognormal_with_mean(time_no_symptoms[age]);
        params.get<mio::abm::TimeInfectedSymptomsToSevere>()[index]      = lognormal_with_mean(time_symptoms[age]);
        params.get<mio::abm::TimeInfectedSymptomsToRecovered>()[index]   = lognormal_with_mean(time_symptoms[age]);
        params.get<mio::abm::TimeInfectedSevereToCritical>()[index]      = lognormal_with_mean(time_severe[age]);
        params.get<mio::abm::TimeInfectedSevereToRecovered>()[index]     = lognormal_with_mean(time_severe[age]);
        params.get<mio::abm::TimeInfectedSevereToDead>()[index]          = lognormal_with_mean(time_severe[age]);
        params.get<mio::abm::TimeInfectedCriticalToDead>()[index]        = lognormal_with_mean(time_critical[age]);
        params.get<mio::abm::TimeInfectedCriticalToRecovered>()[index]   = lognormal_with_mean(time_critical[age]);

        params.get<mio::abm::SymptomsPerInfectedNoSymptoms>()[index] = 1.0 - recovered_per_no_symptoms[age];
        params.get<mio::abm::SeverePerInfectedSymptoms>()[index]     = severe_per_symptoms[age];
        params.get<mio::abm::CriticalPerInfectedSevere>()[index]     = critical_per_severe[age];
        params.get<mio::abm::DeathsPerInfectedSevere>()[index]       = 0.0;
        params.get<mio::abm::DeathsPerInfectedCritical>()[index]     = deaths_per_critical[age];
    }

    params.get<mio::abm::AgeGroupGotoSchool>()                    = false;
    params.get<mio::abm::AgeGroupGotoSchool>()[age_group_5_to_14] = true;
    params.get<mio::abm::AgeGroupGotoWork>()                      = false;
    params.get<mio::abm::AgeGroupGotoWork>().set_multiple({age_group_15_to_34, age_group_35_to_59}, true);
    params.get<mio::abm::AerosolTransmissionRates>() = cfg.transmission_base * cfg.transmission_scale;
    params.check_constraints();
}

/// Household mix of a region: half two-person (child, parent), half three-person (child, two parents).
mio::abm::HouseholdGroup make_households(size_t num_households)
{
    auto child = mio::abm::HouseholdMember(num_age_groups);
    child.set_age_weight(age_group_0_to_4, 1);
    child.set_age_weight(age_group_5_to_14, 1);
    auto parent = mio::abm::HouseholdMember(num_age_groups);
    parent.set_age_weight(age_group_15_to_34, 1);
    parent.set_age_weight(age_group_35_to_59, 1);

    auto two_person = mio::abm::Household();
    two_person.add_members(child, 1);
    two_person.add_members(parent, 1);
    auto three_person = mio::abm::Household();
    three_person.add_members(child, 1);
    three_person.add_members(parent, 2);

    auto group = mio::abm::HouseholdGroup();
    group.add_households(two_person, static_cast<int>(num_households / 2));
    group.add_households(three_person, static_cast<int>(num_households - num_households / 2));
    return group;
}

uint64_t mix_hash(uint64_t value)
{
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31);
}

/// Work region of a commuter: gravity model on a ring, weight = households / distance^2.
size_t choose_work_region(const Config& cfg, size_t home_region, size_t person_index)
{
    if (cfg.num_regions <= 1) {
        return home_region;
    }
    const auto hash = mix_hash((static_cast<uint64_t>(cfg.scenario_id) + 1ULL) * 0x9e3779b97f4a7c15ULL ^
                               (static_cast<uint64_t>(home_region) + 1ULL) * 0xbf58476d1ce4e5b9ULL ^
                               (static_cast<uint64_t>(person_index) + 1ULL) * 0x94d049bb133111ebULL);
    std::vector<double> weights(cfg.num_regions, 0.0);
    for (size_t region = 0; region < cfg.num_regions; ++region) {
        if (region != home_region) {
            const auto forward  = region > home_region ? region - home_region : home_region - region;
            const auto distance = std::max<size_t>(1, std::min(forward, cfg.num_regions - forward));
            weights[region]     = static_cast<double>(cfg.region_households[region]) / (distance * distance);
        }
    }
    const auto total = std::accumulate(weights.begin(), weights.end(), 0.0);
    auto draw        = static_cast<double>(mix_hash(hash) >> 11) * (1.0 / static_cast<double>(1ULL << 53)) * total;
    for (size_t region = 0; region < cfg.num_regions; ++region) {
        if (weights[region] > 0.0 && draw <= weights[region]) {
            return region;
        }
        draw -= weights[region];
    }
    return (home_region + 1) % cfg.num_regions;
}

/// Draw the observable t0 states with the placement RNG, the hidden courses with the simulation RNG.
void seed_infections(mio::abm::Model& model, mio::abm::TimePoint start_date, const Config& cfg)
{
    auto infected  = std::max(0.0, cfg.initial_infected_frac);
    auto recovered = std::max(0.0, cfg.initial_recovered_frac);
    if (infected + recovered > 1.0) {
        const auto total = infected + recovered;
        infected /= total;
        recovered /= total;
    }
    const std::vector<ScalarType> distribution{std::max(0.0, 1.0 - infected - recovered),
                                               0.40 * infected,
                                               0.25 * infected,
                                               0.25 * infected,
                                               0.07 * infected,
                                               0.03 * infected,
                                               recovered,
                                               0.0};

    std::vector<mio::abm::InfectionState> states;
    for (size_t idx = 0; idx < model.get_persons().size(); ++idx) {
        states.push_back(
            mio::abm::InfectionState(mio::DiscreteDistribution<size_t>::get_instance()(model.get_rng(), distribution)));
    }
    model.reset_rng(std::vector<uint32_t>{cfg.simulation_seed});
    for (size_t idx = 0; idx < model.get_persons().size(); ++idx) {
        if (states[idx] != mio::abm::InfectionState::Susceptible) {
            auto& person = model.get_persons()[idx];
            auto rng     = mio::abm::PersonalRandomNumberGenerator(model.get_rng(), person);
            person.add_new_infection(mio::abm::Infection(rng, mio::abm::VirusVariant::Wildtype, person.get_age(),
                                                         model.parameters, start_date, states[idx]));
        }
    }
}

/// Region of the single location a person is assigned to for an activity, or -1 if there is none.
template <class Person>
long assigned_region(const Person& person, mio::abm::ActivityType activity, const std::vector<size_t>& region_of)
{
    const auto& locations = person.get_assigned_locations()[static_cast<size_t>(activity)];
    return locations.empty() ? -1 : static_cast<long>(region_of.at(locations.front().get()));
}

void write_static_features(const mio::abm::Model& model, const std::vector<size_t>& region_of, const Config& cfg,
                           const std::filesystem::path& dir)
{
    std::ofstream global(dir / "global_features.csv");
    global << "run_id,scenario_id,replicate_id,num_regions,households_per_region,num_days,initial_seed,"
              "simulation_seed,commuter_fraction,sample_scenario,transmission_scale,contact_rate_work,"
              "contact_rate_school,contact_rate_social,contact_rate_shop,initial_infected_frac,"
              "initial_recovered_frac,lockdown_day,lockdown_strength,population_heterogeneity,transmission_base\n"
           << cfg.run_id << "," << cfg.scenario_id << "," << cfg.replicate_id << "," << cfg.num_regions << ","
           << cfg.households_per_region << "," << cfg.num_days << "," << cfg.initial_seed << "," << cfg.simulation_seed
           << "," << cfg.commuter_fraction << "," << int(cfg.sample_scenario) << "," << cfg.transmission_scale << ","
           << cfg.contact_rate_work << "," << cfg.contact_rate_school << "," << cfg.contact_rate_social << ","
           << cfg.contact_rate_shop << "," << cfg.initial_infected_frac << "," << cfg.initial_recovered_frac << ","
           << cfg.lockdown_day << "," << cfg.lockdown_strength << "," << cfg.population_heterogeneity << ","
           << cfg.transmission_base << "\n";

    std::vector<size_t> population(cfg.num_regions * num_age_groups, 0);
    std::map<std::tuple<long, long, std::string, size_t>, size_t> edges;
    const std::vector<std::pair<mio::abm::ActivityType, std::string>> purposes{
        {mio::abm::ActivityType::Work, "work"},
        {mio::abm::ActivityType::School, "school"},
        {mio::abm::ActivityType::BasicsShop, "shop"},
        {mio::abm::ActivityType::Recreation, "social"}};
    for (const auto& person : model.get_persons()) {
        const auto home = assigned_region(person, mio::abm::ActivityType::Home, region_of);
        const auto age  = person.get_age().get();
        if (home < 0) {
            continue;
        }
        ++population[home * num_age_groups + age];
        for (const auto& [activity, purpose] : purposes) {
            const auto destination = assigned_region(person, activity, region_of);
            if (destination >= 0) {
                ++edges[{home, destination, purpose, age}];
            }
        }
    }

    std::ofstream regions(dir / "region_features.csv");
    regions << "run_id,scenario_id,region,households,population,age_group_0,age_group_1,age_group_2,age_group_3\n";
    for (size_t region = 0; region < cfg.num_regions; ++region) {
        const auto first = population.begin() + region * num_age_groups;
        regions << cfg.run_id << "," << cfg.scenario_id << "," << region << "," << cfg.region_households[region] << ","
                << std::accumulate(first, first + num_age_groups, size_t(0));
        for (size_t age = 0; age < num_age_groups; ++age) {
            regions << "," << first[age];
        }
        regions << "\n";
    }

    std::ofstream edge_file(dir / "edge_features.csv");
    edge_file << "run_id,src_region,dst_region,purpose,age_group,count\n";
    for (const auto& [key, count] : edges) {
        edge_file << cfg.run_id << "," << std::get<0>(key) << "," << std::get<1>(key) << "," << std::get<2>(key) << ","
                  << std::get<3>(key) << "," << count << "\n";
    }

    std::vector<size_t> num_locations(cfg.num_regions * num_location_types, 0);
    std::vector<size_t> capacity(cfg.num_regions * num_location_types, 0);
    for (const auto& location : model.get_locations()) {
        const auto idx = region_of.at(location.get_id().get()) * num_location_types + size_t(location.get_type());
        ++num_locations[idx];
        for (uint32_t cell = 0; cell < location.get_cells().size(); ++cell) {
            capacity[idx] += location.get_capacity(cell).persons;
        }
    }
    std::ofstream location_file(dir / "location_features.csv");
    location_file << "run_id,day,region,location_type,num_locations,capacity\n";
    for (size_t region = 0; region < cfg.num_regions; ++region) {
        for (size_t type = 0; type < num_location_types; ++type) {
            const auto idx = region * num_location_types + type;
            location_file << cfg.run_id << ",0," << region << "," << location_type_names[type] << ","
                          << num_locations[idx] << "," << capacity[idx] << "\n";
        }
    }
}

void write_node_state(std::ofstream& out, const mio::abm::Simulation<>& sim, const std::vector<size_t>& region_of,
                      const Config& cfg, size_t day)
{
    std::vector<size_t> counts(cfg.num_regions * num_age_groups * num_infection_states, 0);
    for (const auto& person : sim.get_model().get_persons()) {
        const auto region = assigned_region(person, mio::abm::ActivityType::Home, region_of);
        const auto state  = static_cast<size_t>(person.get_infection_state(sim.get_time()));
        ++counts[(region * num_age_groups + person.get_age().get()) * num_infection_states + state];
    }
    for (size_t region = 0; region < cfg.num_regions; ++region) {
        for (size_t age = 0; age < num_age_groups; ++age) {
            for (size_t state = 0; state < num_infection_states; ++state) {
                out << cfg.run_id << "," << day << ",home," << region << "," << age << "," << state_names[state] << ","
                    << counts[(region * num_age_groups + age) * num_infection_states + state] << "\n";
            }
        }
    }
}

} // namespace

int main(int argc, char** argv)
{
    mio::set_log_level(mio::LogLevel::warn);
    auto cfg = parse_args(argc, argv);
    if (cfg.sample_scenario) {
        sample_scenario_parameters(cfg);
    }
    cfg.region_households = sample_region_households(cfg);
    const std::filesystem::path output_dir(cfg.output_dir);
    std::filesystem::create_directories(output_dir);

    auto model = mio::abm::Model(num_age_groups);
    model.reset_rng(std::vector<uint32_t>{cfg.initial_seed});
    set_parameters(model, cfg);

    // region_of[location id] = region of the location; locations created by the model belong to region 0.
    std::vector<size_t> region_of(model.get_locations().size(), 0);
    auto add_location = [&](mio::abm::LocationType type, size_t region, double contacts, uint32_t persons,
                            uint32_t volume) {
        const auto id = model.add_location(type);
        model.get_location(id).get_infection_parameters().set<mio::abm::MaximumContacts>(contacts);
        model.get_location(id).set_capacity(persons, volume);
        region_of.resize(id.get() + 1, region);
        return id;
    };

    struct RegionalLocations {
        mio::abm::LocationId recreation, hospital, icu, shop, school, work;
    };
    std::vector<RegionalLocations> regional;
    for (size_t region = 0; region < cfg.num_regions; ++region) {
        using Type = mio::abm::LocationType;
        regional.push_back({add_location(Type::Recreation, region, cfg.contact_rate_social, 100, 500),
                            add_location(Type::Hospital, region, 5, 50, 2500),
                            add_location(Type::ICU, region, 5, 20, 1000),
                            add_location(Type::BasicsShop, region, cfg.contact_rate_shop, 100, 1000),
                            add_location(Type::School, region, cfg.contact_rate_school, 150, 1500),
                            add_location(Type::Work, region, cfg.contact_rate_work, 150, 1500)});
    }

    for (size_t region = 0; region < cfg.num_regions; ++region) {
        const auto first_person = model.get_persons().size();
        mio::abm::add_household_group_to_model(model, make_households(cfg.region_households[region]));
        region_of.resize(model.get_locations().size(), region);
        const auto& own = regional[region];
        for (size_t idx = first_person; idx < model.get_persons().size(); ++idx) {
            const auto pid = model.get_persons()[idx].get_id();
            const auto age = model.get_persons()[idx].get_age();
            model.assign_location(pid, own.hospital, mio::abm::ActivityType::Hospital);
            model.assign_location(pid, own.icu, mio::abm::ActivityType::ICU);
            model.assign_location(pid, own.shop, mio::abm::ActivityType::BasicsShop);
            model.assign_location(pid, own.recreation, mio::abm::ActivityType::Recreation);
            if (age == age_group_5_to_14) {
                model.assign_location(pid, own.school, mio::abm::ActivityType::School);
            }
            if (age == age_group_15_to_34 || age == age_group_35_to_59) {
                const auto commutes = static_cast<double>((idx - first_person) % 100) / 100.0 < cfg.commuter_fraction;
                const auto work_region = commutes ? choose_work_region(cfg, region, idx) : region;
                model.assign_location(pid, regional[work_region].work, mio::abm::ActivityType::Work);
            }
        }
    }

    const auto start_date = mio::abm::TimePoint(0);
    seed_infections(model, start_date, cfg);
    model.reset_rng(std::vector<uint32_t>{cfg.simulation_seed});
    mio::abm::close_social_events(start_date + mio::abm::days(cfg.lockdown_day), cfg.lockdown_strength,
                                  model.parameters);
    write_static_features(model, region_of, cfg, output_dir);

    std::ofstream node_state(output_dir / "node_state.csv");
    node_state << "run_id,day,aggregation,region,age_group,infection_state,count\n";
    auto sim = mio::abm::Simulation(start_date, std::move(model));
    write_node_state(node_state, sim, region_of, cfg, 0);
    for (size_t day = 1; day <= cfg.num_days; ++day) {
        sim.advance(start_date + mio::abm::days(static_cast<int>(day)));
        write_node_state(node_state, sim, region_of, cfg, day);
    }
    std::cout << "Wrote ABM surrogate data to " << output_dir << "\n";
    return 0;
}
