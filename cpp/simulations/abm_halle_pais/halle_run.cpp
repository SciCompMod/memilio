/*
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Sascha Korf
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
/**
 * @file halle_run.cpp
 * @brief Runs the Halle ABM once and writes the daily totals as CSV, for scan.py.
 */
#include "halle_model.h"
#include "memilio/utils/logging.h"

#include <fstream>
#include <iostream>
#include <map>
#include <string>

int main(int argc, char** argv)
{
    std::map<std::string, std::string> args{{"days", "90"},
                                            {"start", "2022-07-01"},
                                            {"weekday", "0"},
                                            {"severe_factor", "1"},
                                            {"deaths_per_severe", ""},
                                            {"seed", ""},
                                            {"persons", ""},
                                            {"contacts", ""},
                                            {"history", ""},
                                            {"shedding", ""},
                                            {"dark_figure", ""},
                                            {"test_prob", ""},
                                            {"test_ratio", ""},
                                            {"out", ""}};
    for (int i = 1; i + 1 < argc; i += 2) {
        const auto key = std::string(argv[i]).substr(2);
        if (args.count(key) == 0) {
            std::cerr << "Unknown option " << argv[i] << "\n";
            return 2;
        }
        args[key] = argv[i + 1];
    }
    for (const auto& key :
         {"persons", "contacts", "history", "shedding", "dark_figure", "test_prob", "test_ratio", "out"}) {
        if (args[key].empty()) {
            std::cerr << "Missing option --" << key << "\n";
            return 2;
        }
    }
    mio::set_log_level(mio::LogLevel::warn);

    auto start = mio::parse_date(args["start"]);
    if (!start) {
        std::cerr << start.error().formatted_message() << "\n";
        return 2;
    }
    mio::halle::ScenarioOptions options;
    options.start_weekday = std::stoi(args["weekday"]);
    options.severe_factor = std::stod(args["severe_factor"]);
    if (!args["deaths_per_severe"].empty()) {
        options.deaths_per_severe = std::stod(args["deaths_per_severe"]);
    }
    if (!args["seed"].empty()) {
        options.seed = static_cast<uint32_t>(std::stoul(args["seed"]));
    }
    const std::vector<double> theta{std::stod(args["shedding"]), std::stod(args["dark_figure"]),
                                    std::stod(args["test_prob"]), std::stod(args["test_ratio"])};
    auto result = mio::halle::run_once(args["persons"], args["contacts"], args["history"], theta, start.value(),
                                       std::stoi(args["days"]), options);
    if (!result) {
        std::cerr << result.error().formatted_message() << "\n";
        return 1;
    }
    std::ofstream out(args["out"]);
    out << "day,deaths,admissions,icu,reported\n";
    for (size_t d = 0; d < result.value().days.size(); ++d) {
        out << result.value().days[d];
        for (const auto value : result.value().values[d]) {
            out << ',' << value;
        }
        out << '\n';
    }
    return out.good() ? 0 : 1;
}
