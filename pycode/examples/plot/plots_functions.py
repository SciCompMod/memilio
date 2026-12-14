import os
import pickle
import numpy as np
import pandas as pd

import memilio.plot.plotMap as pm


# ============================================================
# Definitions
# ============================================================

AGE_GROUP_NAMES = {
    0: "0-4",
    1: "5-14",
    2: "15-34",
    3: "35-59",
    4: "60-79",
    5: "80+"
}

COMPARTMENT_NAMES = {
    0: "Susceptible",
    1: "Exposed",
    2: "Infected_No_Symptoms",
    3: "Infected_Symptoms",
    4: "Infected_Severe",
    5: "Infected_Critical",
    6: "Recovered",
    7: "Dead"
}


# ============================================================
# Paths
# ============================================================

BASE_DIR = os.getcwd()

DATA_FILE = os.path.join(
    BASE_DIR,
    "generated_datasets_outbreak",
    "GNN_data_30days_3dampings_classic50.pickle"
)

POPULATION_FILE = os.path.join(
    BASE_DIR,
    "data",
    "Germany",
    "pydata",
    "county_current_population.json"
)

OUTPUT_PATH = os.path.join(
    BASE_DIR,
    "plots"
)

os.makedirs(
    OUTPUT_PATH,
    exist_ok=True
)


# ============================================================
# Load data
# ============================================================

def load_data(data_file, population_file):
    """Load simulation data and population data."""

    with open(data_file, "rb") as f:
        counties = pickle.load(f)

    inputs = counties["inputs"]
    labels = counties["labels"]

    population = pd.read_json(
        population_file
    )

    county_ids = population[
        "ID_County"
    ].to_numpy()

    if len(county_ids) != 400:
        raise RuntimeError(
            f"Expected 400 counties, "
            f"but found {len(county_ids)}."
        )

    return inputs, labels, population, county_ids


# ============================================================
# Extract one compartment
# ============================================================

def extract_compartment(
    data,
    sample_idx,
    day_idx,
    age_groups,
    compartment_idx,
    num_compartments=8
):
    """
    Extract one compartment and sum it over the selected
    age groups.

    data:
        shape [samples, days, counties, features]

    age_groups:
        e.g. [0, 1, 2]

    compartment_idx:
        e.g. 1 for Exposed
    """

    values_per_age = []

    for age_idx in age_groups:

        feature_idx = (
            age_idx * num_compartments
            + compartment_idx
        )

        values_per_age.append(
            data[
                sample_idx,
                day_idx,
                :,
                feature_idx
            ]
        )

    values_per_age = np.stack(
        values_per_age,
        axis=0
    )

    # Sum over selected age groups
    values = values_per_age.sum(
        axis=0
    )

    return values


# ============================================================
# Relative scaling
# ============================================================

def scale_relative(
    values,
    county_ids,
    population,
    age_groups
):
    """
    Scale county values relative to the population of the
    selected age groups using MEmilio.
    """

    df_plot = pd.DataFrame({
        "ID_County": county_ids,
        "Count": values
    })

    # Convert age-group indices to names expected by MEmilio
    selected_age_groups = [
        AGE_GROUP_NAMES[idx]
        for idx in age_groups
    ]

    # MEmilio population file uses >79 instead of 80+
    selected_age_groups = [
        ">79" if age == "80+" else age
        for age in selected_age_groups
    ]

    df_map = pm.scale_dataframe_relative(
        df_plot,
        selected_age_groups,
        population
    )

    # plot_map should only receive one data column
    df_map = df_map[
        ["ID_County", "Count (rel)"]
    ].copy()

    return df_map


# ============================================================
# Plot one compartment
# ============================================================

def plot_single_compartment(
    df_map,
    compartment_idx,
    age_groups,
    sample_idx,
    day_idx,
    output_path
):
    """Plot one compartment."""

    compartment_name = COMPARTMENT_NAMES[
        compartment_idx
    ]

    # e.g. [0,1,2] -> "012"
    age_group_string = "".join(
        str(idx)
        for idx in age_groups
    )

    # robust color scale
    vmin = np.percentile(
        df_map["Count (rel)"],
        2
    )

    vmax = np.percentile(
        df_map["Count (rel)"],
        98
    )

    # Filename-friendly compartment name
    compartment_file_name = (
        compartment_name.lower()
    )

    fig_name = (
        f"{compartment_file_name}_"
        f"year_groups_{age_group_string}_"
        f"sample_{sample_idx}_"
        f"input_day_{day_idx}"
    )

    title_name = compartment_name.replace(
        "_",
        " "
    )

    pm.plot_map(
        df_map,

        scale_colors=np.array([
            vmin,
            vmax
        ]),

        legend=[
            title_name
        ],

        title=(
            f"{title_name} (relative)\n"
            f"Age groups: {age_group_string}, "
            f"Sample {sample_idx}, "
            f"Input Day {day_idx}"
        ),

        plot_colorbar=True,

        output_path=output_path,

        fig_name=fig_name,

        dpi=300,

        outercolor=[
            205 / 255,
            238 / 255,
            251 / 255
        ]
    )


# ============================================================
# Main function
# ============================================================

def plot_compartments(
    age_groups,
    compartments,
    sample_idx=0,
    day_idx=0,
    data_file=DATA_FILE,
    population_file=POPULATION_FILE,
    output_path=OUTPUT_PATH
):
    """
    Plot selected compartments for selected age groups.

    Example:
        age_groups=[0,1,2]
        compartments=[1,2,3]

    creates separate maps for:
        Exposed
        Infected No Symptoms
        Infected Symptoms
    """

    # --------------------------------------------------------
    # Validate input
    # --------------------------------------------------------

    invalid_age_groups = [
        idx for idx in age_groups
        if idx not in AGE_GROUP_NAMES
    ]

    if invalid_age_groups:
        raise ValueError(
            f"Invalid age groups: "
            f"{invalid_age_groups}"
        )

    invalid_compartments = [
        idx for idx in compartments
        if idx not in COMPARTMENT_NAMES
    ]

    if invalid_compartments:
        raise ValueError(
            f"Invalid compartments: "
            f"{invalid_compartments}. "
            f"Valid indices are 0-7."
        )

    # --------------------------------------------------------
    # Load data
    # --------------------------------------------------------

    inputs, labels, population, county_ids = load_data(
        data_file,
        population_file
    )

    print("inputs:", inputs.shape)
    print("labels:", labels.shape)

    # Undo log(1+x)
    inputs_real = np.expm1(
        inputs
    )

    # --------------------------------------------------------
    # Plot every requested compartment separately
    # --------------------------------------------------------

    for compartment_idx in compartments:

        compartment_name = COMPARTMENT_NAMES[
            compartment_idx
        ]

        print(
            f"Plotting {compartment_name} "
            f"for age groups {age_groups}"
        )

        values = extract_compartment(
            data=inputs_real,
            sample_idx=sample_idx,
            day_idx=day_idx,
            age_groups=age_groups,
            compartment_idx=compartment_idx
        )

        df_map = scale_relative(
            values=values,
            county_ids=county_ids,
            population=population,
            age_groups=age_groups
        )

        plot_single_compartment(
            df_map=df_map,
            compartment_idx=compartment_idx,
            age_groups=age_groups,
            sample_idx=sample_idx,
            day_idx=day_idx,
            output_path=output_path
        )


# ============================================================
# Example
# ============================================================

plot_compartments(
    age_groups=[0, 1, 2],
    compartments=[0, 1, 2, 3],
    sample_idx=0,
    day_idx=0
)