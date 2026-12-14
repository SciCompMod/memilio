# import os
# import pickle
# import numpy as np
# import pandas as pd

# import memilio.plot.plotMap as pm

# age_groups = {
#     0: '0-4',
#     1: '5-14',
#     2: '15-34',
#     3: '35-59',
#     4: '60-79',
#     5: '80+'
# }

# # Compartments to plot
# compartments_to_plot = {
#     0: "Susceptible",
#     1: "Exposed",
#     2: "Infected_No_Symptoms",
#     3: "Infected_Symptoms"
# }

# age_group_values = list(age_groups.values())
# age_group_values[-1] = age_group_values[-1].replace('80+', '>79')

# # ============================================================
# # Base path
# # ============================================================

# BASE_DIR = os.getcwd()

# # ============================================================
# # Settings
# # ============================================================

# DATA_FILE = os.path.join(
#     BASE_DIR,
#     "generated_datasets_outbreak",
#     "GNN_data_30days_3dampings_classic50.pickle"
# )

# POPULATION_FILE = os.path.join(
#     BASE_DIR,
#     "data",
#     "Germany",
#     "pydata",
#     "county_current_population.json"
# )
# OUTPUT_PATH = os.path.join(BASE_DIR,"plots")

# sample_idx = 0
# day_idx = 0
# compartment_idx = 3

# num_age_groups = 6
# num_compartments = 8

# # ============================================================
# # Load simulation data
# # ============================================================

# with open(DATA_FILE, "rb") as f:
#     counties = pickle.load(f)

# inputs = counties["inputs"]
# labels = counties["labels"]

# print("inputs:", inputs.shape)
# print("labels:", labels.shape)

# # ============================================================
# # Undo log(1+x) transformation
# # ============================================================

# labels_real = np.expm1(inputs)

# # ============================================================
# # Extract one compartment
# # ============================================================

# values_per_age = []

# for age_idx in range(num_age_groups):
#     feature_idx = age_idx * num_compartments + compartment_idx
#     values_per_age.append(
#         labels_real[
#             sample_idx,
#             day_idx,
#             :,
#             feature_idx
#         ]
#     )

# values_per_age = np.stack(values_per_age, axis=0)
# values = values_per_age.sum(axis=0)

# print("values shape:", values.shape)
# print("min:", values.min())
# print("max:", values.max())

# # ============================================================
# # Get county IDs
# # ============================================================

# population = pd.read_json(POPULATION_FILE)

# print(population.head())
# print(population.columns)

# county_ids = population["ID_County"].to_numpy()

# if len(county_ids) != 400:
#     raise RuntimeError(
#         f"Expected 400 counties, but population file contains {len(county_ids)}."
#     )

# # ============================================================
# # Build dataframe
# # ============================================================

# df_plot = pd.DataFrame({
#     "ID_County": county_ids,
#     "Count": values
# })

# df_map = pm.scale_dataframe_relative(
#     df_plot,
#     age_group_values,
#     population
# )

# # Nur die relative Spalte für den Plot behalten
# df_map = df_map[["ID_County", "Count (rel)"]].copy()

# print(df_map.head())
# print(df_map.columns)
# print(df_map.shape)

# # ============================================================
# # Plot
# # ============================================================

# vmin = np.percentile(df_map["Count (rel)"], 2)
# vmax = np.percentile(df_map["Count (rel)"], 98)

# pm.plot_map(
#     df_map,
#     scale_colors=np.array([vmin, vmax]),
#     legend=["Infected Symptoms"],
#     title=(
#         f"Infected Symptoms (relative)\n"
#         f"Sample {sample_idx}, Day {day_idx + 1}"
#     ),
#     plot_colorbar=True,
#     output_path=OUTPUT_PATH,
#     fig_name=f"infected_symptoms_relative_sample_{sample_idx}_day_{day_idx + 1}",
#     dpi=300,
#     outercolor=[205 / 255, 238 / 255, 251 / 255]
# )

import os
import pickle
import numpy as np
import pandas as pd

import memilio.plot.plotMap as pm


# ============================================================
# Age groups
# ============================================================

age_groups = {
    0: '0-4',
    1: '5-14',
    2: '15-34',
    3: '35-59',
    4: '60-79',
    5: '80+'
}

age_group_values = list(age_groups.values())
age_group_values[-1] = age_group_values[-1].replace('80+', '>79')


# ============================================================
# Compartments to plot
# ============================================================

compartments_to_plot = {
    0: "Susceptible",
    1: "Exposed",
    2: "Infected_No_Symptoms",
    3: "Infected_Symptoms"
}


# ============================================================
# Base path
# ============================================================

BASE_DIR = os.getcwd()


# ============================================================
# Settings
# ============================================================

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

# create plots folder if it does not exist
os.makedirs(OUTPUT_PATH, exist_ok=True)


# Which simulation?
sample_idx = 0

# Which INPUT day?
# 0 = first input day
# 4 = last input day
day_idx = 0

num_age_groups = 6
num_compartments = 8


# ============================================================
# Load simulation data
# ============================================================

with open(DATA_FILE, "rb") as f:
    counties = pickle.load(f)

inputs = counties["inputs"]
labels = counties["labels"]

print("inputs:", inputs.shape)
print("labels:", labels.shape)


# ============================================================
# Undo log(1+x) transformation
# ============================================================

inputs_real = np.expm1(inputs)


# ============================================================
# Get county IDs / population
# ============================================================

population = pd.read_json(
    POPULATION_FILE
)

print(population.head())
print(population.columns)

county_ids = population["ID_County"].to_numpy()

if len(county_ids) != 400:
    raise RuntimeError(
        f"Expected 400 counties, but population file "
        f"contains {len(county_ids)}."
    )


# ============================================================
# Loop over compartments
# ============================================================

for compartment_idx, compartment_name in compartments_to_plot.items():

    print("\n==============================================")
    print(
        f"Plotting compartment {compartment_idx}: "
        f"{compartment_name}"
    )
    print("==============================================")


    # ========================================================
    # Extract compartment for all 6 age groups
    # ========================================================

    values_per_age = []

    for age_idx in range(num_age_groups):

        feature_idx = (
            age_idx * num_compartments
            + compartment_idx
        )

        values_per_age.append(
            inputs_real[
                sample_idx,
                day_idx,
                :,
                feature_idx
            ]
        )


    # shape: [6, 400]
    values_per_age = np.stack(
        values_per_age,
        axis=0
    )


    # ========================================================
    # Sum over all age groups
    # ========================================================

    # shape: [400]
    values = values_per_age.sum(axis=0)

    print("values shape:", values.shape)
    print("absolute min:", values.min())
    print("absolute max:", values.max())


    # ========================================================
    # Build dataframe
    # ========================================================

    df_plot = pd.DataFrame({
        "ID_County": county_ids,
        "Count": values
    })


    # ========================================================
    # Relative scaling using MEmilio
    # ========================================================

    df_map = pm.scale_dataframe_relative(
        df_plot,
        age_group_values,
        population
    )


    # Keep only county ID + relative value
    df_map = df_map[
        ["ID_County", "Count (rel)"]
    ].copy()

    print(df_map.head())
    print("relative min:", df_map["Count (rel)"].min())
    print("relative max:", df_map["Count (rel)"].max())


    # ========================================================
    # Robust color scale
    # ========================================================

    vmin = np.percentile(
        df_map["Count (rel)"],
        2
    )

    vmax = np.percentile(
        df_map["Count (rel)"],
        98
    )


    # ========================================================
    # Plot
    # ========================================================

    pm.plot_map(
        df_map,

        scale_colors=np.array([
            vmin,
            vmax
        ]),

        legend=[
            compartment_name.replace("_", " ")
        ],

        title=(
            f"{compartment_name.replace('_', ' ')} (relative)\n"
            f"Sample {sample_idx}, Input Day {day_idx}"
        ),

        plot_colorbar=True,

        output_path=OUTPUT_PATH,

        fig_name=(
            f"{compartment_name.lower()}_relative_"
            f"sample_{sample_idx}_"
            f"input_day_{day_idx}"
        ),

        dpi=300,

        outercolor=[
            205 / 255,
            238 / 255,
            251 / 255
        ]
    )