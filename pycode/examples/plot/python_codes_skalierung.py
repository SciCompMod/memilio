import os
import pickle

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import memilio.plot.plotMap as pm


# Map settings
RELATIVE = True               # False = person counts. True = share of the selected population.
SCIENTIFIC_NOTATION = True      # One power of ten above each colorbar, or plain numbers if False.
COLOR_PERCENTILES = (0, 100)     # Use (0, 100) to cover the full range from minimum to maximum.
COLORBAR_DECIMALS = 2           # Minimum decimal places in scientific notation.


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
    2: "Infected No Symptoms",
    3: "Infected Symptoms",
    4: "Infected Severe",
    5: "Infected Critical",
    6: "Recovered",
    7: "Dead"
}


COMPARTMENT_ABBREVIATIONS = {
    0: "S",
    1: "E",
    2: "INS",
    3: "ISy",
    4: "ISev",
    5: "ICr",
    6: "R",
    7: "D"
}


NUM_AGE_GROUPS = 6
NUM_COMPARTMENTS = 8


# ============================================================
# Paths
# ============================================================

BASE_DIR = os.getcwd()

DATA_FILE = os.path.join(
    BASE_DIR,
    "generated_data_mobility_3",
    "GNN_data_90days_3dampings_classic1k.pickle"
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

def load_data(
    data_file,
    population_file
):
    """
    Load simulation data and population data.
    """

    with open(data_file, "rb") as f:
        counties = pickle.load(f)

    if "inputs" not in counties:
        raise KeyError(
            "The dataset does not contain the key 'inputs'."
        )

    if "labels" not in counties:
        raise KeyError(
            "The dataset does not contain the key 'labels'."
        )

    inputs = np.asarray(
        counties["inputs"]
    )

    labels = np.asarray(
        counties["labels"]
    )

    population = pd.read_json(
        population_file
    )

    if "ID_County" not in population.columns:
        raise KeyError(
            "Population data does not contain "
            "'ID_County'."
        )

    county_ids = population[
        "ID_County"
    ].to_numpy()

    # --------------------------------------------------------
    # Sanity checks
    # --------------------------------------------------------

    if inputs.ndim != 4:
        raise ValueError(
            "Expected inputs with shape "
            "[samples, days, counties, features], "
            f"but got {inputs.shape}."
        )

    if labels.ndim != 4:
        raise ValueError(
            "Expected labels with shape "
            "[samples, days, counties, features], "
            f"but got {labels.shape}."
        )

    if inputs.shape[2] != len(county_ids):
        raise ValueError(
            f"Inputs contain {inputs.shape[2]} counties, "
            f"but population data contains "
            f"{len(county_ids)} counties."
        )

    if labels.shape[2] != len(county_ids):
        raise ValueError(
            f"Labels contain {labels.shape[2]} counties, "
            f"but population data contains "
            f"{len(county_ids)} counties."
        )

    expected_features = (
        NUM_AGE_GROUPS * NUM_COMPARTMENTS
    )

    if inputs.shape[3] != expected_features:
        raise ValueError(
            f"Expected {expected_features} input features, "
            f"but found {inputs.shape[3]}."
        )

    if labels.shape[3] != expected_features:
        raise ValueError(
            f"Expected {expected_features} label features, "
            f"but found {labels.shape[3]}."
        )

    return (
        inputs,
        labels,
        population,
        county_ids
    )


# ============================================================
# Helper functions
# ============================================================

def format_age_groups_text(
    age_groups
):
    """
    Example:
        [0, 1, 2]
        ->
        '0-4, 5-14, 15-34'
    """

    return ", ".join(
        AGE_GROUP_NAMES[idx]
        for idx in age_groups
    )


def format_age_groups_filename(
    age_groups
):
    """
    Example:
        [0, 1, 2]
        ->
        '012'
    """

    return "".join(
        str(idx)
        for idx in age_groups
    )


def get_display_day(
    day_idx,
    data_source,
    input_width
):
    """
    Convert internal zero-based day index to the displayed
    trajectory day.

    Inputs
    ------
    day_idx = 0 -> Day 1
    day_idx = 1 -> Day 2
    ...
    day_idx = 4 -> Day 5

    Labels
    ------
    With input_width = 5:

    day_idx = 0 -> Day 6
    day_idx = 1 -> Day 7
    ...
    """

    if data_source == "inputs":
        return day_idx + 1

    if data_source == "labels":
        return input_width + day_idx + 1

    raise ValueError(
        "data_source must be 'inputs' or 'labels'."
    )


# ============================================================
# Extract compartment
# ============================================================

def extract_compartment(
    data,
    day_idx,
    age_groups,
    compartment_idx,
    sample_number=1,
    average_over_samples=False
):
    """
    Extract one compartment for the selected age groups.

    The selected age groups are summed.

    If average_over_samples=True:
        mean over all samples is calculated.

    Returns
    -------
    values : np.ndarray
        Shape [num_counties], e.g. [400].
    """

    # --------------------------------------------------------
    # Feature indices belonging to this compartment
    # --------------------------------------------------------

    feature_indices = [
        age_idx * NUM_COMPARTMENTS + compartment_idx
        for age_idx in age_groups
    ]

    # ========================================================
    # Average over all samples
    # ========================================================

    if average_over_samples:

        # First select sample/day/county normally:
        #
        # shape:
        # [samples, counties, features]
        day_data = data[
            :,
            day_idx,
            :,
            :
        ]

        # THEN select features.
        #
        # shape:
        # [samples, counties, selected_age_groups]
        selected_values = day_data[
            :,
            :,
            feature_indices
        ]

        # Sum over selected age groups
        #
        # [samples, counties]
        selected_values = selected_values.sum(
            axis=2
        )

        # Mean over samples
        #
        # [counties]
        values = selected_values.mean(
            axis=0
        )

    # ========================================================
    # One specific sample
    # ========================================================

    else:

        # User counts samples from 1.
        # Python counts from 0.
        sample_idx = sample_number - 1

        # First:
        #
        # [counties, features]
        day_data = data[
            sample_idx,
            day_idx,
            :,
            :
        ]

        # Then select age-group features:
        #
        # [counties, selected_age_groups]
        selected_values = day_data[
            :,
            feature_indices
        ]

        # Sum over selected age groups
        #
        # [counties]
        values = selected_values.sum(
            axis=1
        )

    # ========================================================
    # Safety check
    # ========================================================

    if values.ndim != 1:
        raise RuntimeError(
            f"Expected one-dimensional county values, "
            f"but got shape {values.shape}."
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
    Scale the compartment values relative to the population
    of the selected age groups using MEmilio.
    """

    df_plot = pd.DataFrame({
        "ID_County": county_ids,
        "Count": values
    })

    # Convert indices to MEmilio age-group notation
    selected_age_groups = [
        AGE_GROUP_NAMES[idx]
        for idx in age_groups
    ]

    # MEmilio population file expects >79 instead of 80+
    selected_age_groups = [
        ">79" if age == "80+" else age
        for age in selected_age_groups
    ]

    df_map = pm.scale_dataframe_relative(
        df_plot,
        selected_age_groups,
        population
    )

    if "Count (rel)" not in df_map.columns:
        raise RuntimeError(
            "MEmilio did not create the expected "
            "'Count (rel)' column."
        )

    # IMPORTANT:
    # plot_map gets exactly one data column.
    df_map = df_map[
        [
            "ID_County",
            "Count (rel)"
        ]
    ].copy()

    return df_map


# ============================================================
# Plot one compartment
# ============================================================

def plot_single_compartment(
    df_map,
    compartment_idx,
    age_groups,
    sample_number,
    day_idx,
    output_path,
    data_source,
    average_over_samples,
    input_width
):
    """
    Plot one compartment.
    """
    from matplotlib.ticker import FuncFormatter

    compartment_name = (
        COMPARTMENT_NAMES[
            compartment_idx
        ]
    )

    compartment_abbr = (
        COMPARTMENT_ABBREVIATIONS[
            compartment_idx
        ]
    )

    age_groups_text = (
        format_age_groups_text(
            age_groups
        )
    )

    age_group_string = (
        format_age_groups_filename(
            age_groups
        )
    )

    display_day = get_display_day(
        day_idx=day_idx,
        data_source=data_source,
        input_width=input_width
    )

    # ========================================================
    # Color scale
    # ========================================================

    is_relative = "Count (rel)" in df_map.columns
    value_column = "Count (rel)" if is_relative else "Count"
    values = df_map[value_column].to_numpy(dtype=float)
    finite_values = values[np.isfinite(values)]
    if not finite_values.size:
        raise ValueError(f"No finite values for {compartment_name}.")

    lower, upper = COLOR_PERCENTILES
    if not 0 <= lower < upper <= 100:
        raise ValueError("COLOR_PERCENTILES must satisfy 0 <= lower < upper <= 100.")
    vmin, vmax = np.percentile(finite_values, [lower, upper])
    if vmin == vmax:
        # Use the full range if both percentiles coincide.
        vmin, vmax = finite_values.min(), finite_values.max()
    if vmin == vmax:
        delta = abs(vmin) * 1e-6 if vmin else 1e-12
        vmin = max(0.0, vmin - delta)
        vmax += delta

    # ========================================================
    # Filename and title
    # ========================================================

    if average_over_samples:

        sample_text = (
            "Averaged over all samples"
        )

        fig_name = (
            f"{compartment_abbr}_"
            f"year_groups_{age_group_string}_"
            f"mean_samples_"
            f"day_{display_day}"
        )

    else:

        sample_text = (
            f"Sample {sample_number}"
        )

        fig_name = (
            f"{compartment_abbr}_"
            f"year_groups_{age_group_string}_"
            f"sample_{sample_number}_"
            f"day_{display_day}"
        )

    # Keep absolute and relative exports separate.
    mode = "relative" if is_relative else "absolute"
    unit = "relative" if is_relative else "persons"
    fig_name += f"_{mode}"
    title_text = (
        f"{compartment_name} ({unit})\n"
        f"Day {display_day} - {sample_text}"
    )

    # ========================================================
    # Plot using MEmilio
    # ========================================================

    pm.plot_map(
        df_map,

        scale_colors=np.array([
            vmin,
            vmax
        ]),

        # Prevent duplicate compartment title
        legend=[""],

        title=title_text,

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

    # ========================================================
    # Format the colorbar and add age groups below Germany
    # ========================================================

    fig = plt.gcf()

    for ax in fig.axes:
        # MEmilio may supply its own colorbar axes, so do not assume an axes index.
        cbar = getattr(ax, "_colorbar", None)
        if (cbar is None and ax.get_label() != "<colorbar>"
                and "outline" not in ax.spines):
            continue
        if cbar is not None and cbar.orientation != "vertical":
            continue

        # Use the actual limits, not the extra ticks outside the visible range.
        low, high = sorted(ax.get_ylim())
        largest = max(abs(low), abs(high))
        exponent = int(np.floor(np.log10(largest))) if SCIENTIFIC_NOTATION and largest else 0
        factor = 10.0 ** exponent

        # Keep at least the requested precision. For example, a step of 0.25
        # needs two decimals even if the default is one.
        ticks = ax.get_yticks()
        visible = ticks[(ticks >= low) & (ticks <= high)] / factor
        digits = COLORBAR_DECIMALS if SCIENTIFIC_NOTATION else 0
        while digits < 12 and not np.allclose(
            np.round(visible, digits), visible, rtol=0, atol=1e-12
        ):
            digits += 1

        fmt = FuncFormatter(
            lambda value, pos, scale=factor, places=digits:
                f"{value / scale:.{places}f}"
        )
        if SCIENTIFIC_NOTATION:
            fmt.set_offset_string(rf"$\times 10^{{{exponent}}}$")
        if cbar is not None:
            cbar.formatter = fmt
            cbar.update_ticks()
        else:
            ax.yaxis.set_major_formatter(fmt)
        ax.yaxis.set_offset_position("left")

    fig.text(
        0.55,
        0.08,
        f"age groups: {age_groups_text}",
        ha="center",
        va="center",
        fontsize=10
    )

    # plot_map already saves once.
    # Save again with the formatted colorbar and age-group text.
    save_path = os.path.join(
        output_path,
        fig_name + ".png"
    )

    fig.savefig(
        save_path,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    print(
        f"Saved: {save_path}"
    )


# ============================================================
# Main function
# ============================================================

def plot_compartments(
    age_groups,
    compartments,
    sample_number=1,
    day_idx=0,
    data_source="inputs",
    average_over_samples=False,
    data_file=DATA_FILE,
    population_file=POPULATION_FILE,
    output_path=OUTPUT_PATH
):
    """
    Plot selected compartments separately.

    Parameters
    ----------
    age_groups:
        List of age-group indices.

        Example:
            [0, 1, 2]

    compartments:
        List of compartment indices.

        Example:
            [0, 1, 2, 3, 4, 5, 6, 7]

    sample_number:
        Human-readable sample number.

        IMPORTANT:
            sample_number=1 -> first sample
            sample_number=2 -> second sample

        This parameter is ignored if
        average_over_samples=True.

    day_idx:
        Internal zero-based day index.

        inputs:
            0 -> Day 1
            ...
            4 -> Day 5

        labels:
            0 -> Day 6
            ...

    data_source:
        "inputs" or "labels".

    average_over_samples:
        False:
            plot one selected sample.

        True:
            plot the mean over all samples.
    """

    # ========================================================
    # Validate selections
    # ========================================================

    if len(age_groups) == 0:
        raise ValueError(
            "age_groups must not be empty."
        )

    if len(compartments) == 0:
        raise ValueError(
            "compartments must not be empty."
        )

    # Remove accidental duplicates while preserving order
    age_groups = list(
        dict.fromkeys(age_groups)
    )

    compartments = list(
        dict.fromkeys(compartments)
    )

    invalid_age_groups = [
        idx
        for idx in age_groups
        if idx not in AGE_GROUP_NAMES
    ]

    if invalid_age_groups:
        raise ValueError(
            f"Invalid age groups: "
            f"{invalid_age_groups}. "
            f"Valid indices are 0-5."
        )

    invalid_compartments = [
        idx
        for idx in compartments
        if idx not in COMPARTMENT_NAMES
    ]

    if invalid_compartments:
        raise ValueError(
            f"Invalid compartments: "
            f"{invalid_compartments}. "
            f"Valid indices are 0-7."
        )

    if data_source not in {
        "inputs",
        "labels"
    }:
        raise ValueError(
            "data_source must be either "
            "'inputs' or 'labels'."
        )

    # ========================================================
    # Load data
    # ========================================================

    (
        inputs,
        labels,
        population,
        county_ids
    ) = load_data(
        data_file,
        population_file
    )

    print(
        "inputs:",
        inputs.shape
    )

    print(
        "labels:",
        labels.shape
    )

    # ========================================================
    # Select source + undo log(1+x)
    # ========================================================

    if data_source == "inputs":

        data_real = np.expm1(
            inputs
        )

    else:

        data_real = np.expm1(
            labels
        )

    # ========================================================
    # Validate day
    # ========================================================

    if not (
        0 <= day_idx < data_real.shape[1]
    ):
        raise IndexError(
            f"day_idx={day_idx} is invalid "
            f"for {data_source}. "
            f"Valid internal range is "
            f"0-{data_real.shape[1] - 1}."
        )

    # ========================================================
    # Validate sample number
    # ========================================================

    if not average_over_samples:

        # User-facing sample numbers START AT 1
        if not (
            1
            <= sample_number
            <= data_real.shape[0]
        ):
            raise IndexError(
                f"sample_number={sample_number} "
                f"is invalid. "
                f"Valid sample numbers are "
                f"1-{data_real.shape[0]}."
            )

    input_width = inputs.shape[1]

    display_day = get_display_day(
        day_idx=day_idx,
        data_source=data_source,
        input_width=input_width
    )

    # ========================================================
    # Plot every requested compartment separately
    # ========================================================

    for compartment_idx in compartments:

        compartment_name = (
            COMPARTMENT_NAMES[
                compartment_idx
            ]
        )

        compartment_abbr = (
            COMPARTMENT_ABBREVIATIONS[
                compartment_idx
            ]
        )

        if average_over_samples:

            print(
                f"Plotting "
                f"{compartment_name} "
                f"({compartment_abbr}), "
                f"age groups {age_groups}, "
                f"Day {display_day}, "
                f"averaged over all "
                f"{data_real.shape[0]} samples."
            )

        else:

            print(
                f"Plotting "
                f"{compartment_name} "
                f"({compartment_abbr}), "
                f"age groups {age_groups}, "
                f"Day {display_day}, "
                f"Sample {sample_number}."
            )

        # ----------------------------------------------------
        # Extract compartment values
        # ----------------------------------------------------

        values = extract_compartment(
            data=data_real,
            day_idx=day_idx,
            age_groups=age_groups,
            compartment_idx=compartment_idx,
            sample_number=sample_number,
            average_over_samples=average_over_samples
        )

        # ----------------------------------------------------
        # Select the quantity shown on the map.
        # --------------------------------------------------------

        if RELATIVE:
            df_map = scale_relative(
                values=values,
                county_ids=county_ids,
                population=population,
                age_groups=age_groups
            )
        else:
            # Values have already been back-transformed and summed over ages.
            df_map = pd.DataFrame({"ID_County": county_ids, "Count": values})

        # ----------------------------------------------------
        # Plot
        # ----------------------------------------------------

        plot_single_compartment(
            df_map=df_map,
            compartment_idx=compartment_idx,
            age_groups=age_groups,
            sample_number=sample_number,
            day_idx=day_idx,
            output_path=output_path,
            data_source=data_source,
            average_over_samples=average_over_samples,
            input_width=input_width
        )


# ============================================================
# Examples
# ============================================================


# ------------------------------------------------------------
# Example 1:
# All 8 compartments,
# all age groups,
# first sample,
# first INPUT day
# ------------------------------------------------------------

# plot_compartments(
#     age_groups=[0, 1, 2, 3, 4, 5],
#     compartments=[0, 1, 2, 3, 4, 5, 6, 7],
#     sample_number=1,
#     day_idx=0,
#     data_source="inputs",
#     average_over_samples=False
# )


# ------------------------------------------------------------
# Example 2:
# All 8 compartments,
# all age groups,
# second sample,
# first INPUT day
# ------------------------------------------------------------

plot_compartments(
    age_groups=[0, 1, 2, 3, 4, 5],
    compartments=[0, 1, 2, 3, 4, 5, 6, 7],
    sample_number=1,
    day_idx=0,
    data_source="inputs",
    average_over_samples=False
)


# ------------------------------------------------------------
# Example 3:
# Exposed + both infectious compartments,
# age groups 0,1,2,
# Sample 1,
# first LABEL day = Day 6
# ------------------------------------------------------------

# plot_compartments(
#     age_groups=[0, 1, 2],
#     compartments=[1, 2, 3],
#     sample_number=1,
#     day_idx=0,
#     data_source="labels",
#     average_over_samples=False
# )
