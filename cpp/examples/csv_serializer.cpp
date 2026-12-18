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
#include "memilio/io/csv_serializer.h"
#include "memilio/io/default_serialize.h"
#include "memilio/io/directories.h"

#include <filesystem>
#include <iostream>
#include <vector>

struct WeatherDTO {
    double temperature;
    double humidity;
    std::string wind_direction;
    double wind_speed;

    auto default_serialize()
    {
        return mio::Members("WeatherDTO")
            .add("temperature", temperature)
            .add("humidity", humidity)
            .add("wind_direction", wind_direction)
            .add("wind_speed", wind_speed);
    }
};

int main()
{
    auto csv_filepath = mio::create_directories_or_exit(mio::example_results_dir("csv_serializer")) / "weather.csv";

    // Use a container of a flat datatype, i.e. a vector of a struct (or class) containing strings, ints, doubles, etc.
    // The items of the outermost container will be turned into rows, the struct members into columns.
    // While lists, vectors, optional members and nested classes are supported for (de)serialization, writing a CSV
    // with the correct format can be more difficult for such classes

    // NOTE: the header line is currrently ignored, but must exist

    if (std::filesystem::exists(csv_filepath)) {
        std::cout << "CSV file exists, contents will not be overwritten\n";
    }
    else {
        WeatherDTO day1{15, 0.60, "N", 24};
        WeatherDTO day2{23, 0.47, "NW", 15};
        WeatherDTO day3{21, 0.52, "S", 3};

        auto result = mio::write_csv(csv_filepath, std::vector{day1, day2, day3});

        if (!result) {
            std::cout << result.error().formatted_message() << "\n";
            return result.error().code().value();
        }
        std::cout << "Successfully wrote CSV into " << csv_filepath << "\n";
    }

    auto result = mio::read_csv(csv_filepath, mio::Tag<std::vector<WeatherDTO>>{});

    if (!result) {
        std::cout << result.error().formatted_message() << "\n";
        return result.error().code().value();
    }
    std::cout << "The weather for the next days will be:\n";
    for (auto& forecast : result.value()) {
        std::cout << "  " << forecast.temperature << "°C  " << (forecast.humidity * 100) << "% humidity\n";
    }
}
