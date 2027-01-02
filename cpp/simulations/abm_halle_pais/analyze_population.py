#############################################################################
# Copyright (C) 2020-2026 MEmilio
#
# Authors: Sascha Korf
#
# Contact: Martin J. Kuehn <Martin.Kuehn@DLR.de>
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#############################################################################
"""Compare the synthetic Halle population used by the Halle ABM with official statistics of 2022.

Reads halle_population_data.csv (columns PersonID, home_id, age, Viertel, Home,
school_id, event_id, shopping_id, work_id) and writes only totals, never single
persons, into the output folder:

  comparison.csv         every quantity with an official figure, and the ratio
  checks.csv             quantities without an official figure, e.g. missing values
  age_distribution.png   Halle residents per age group and the official number
  household_size.png     distribution of household sizes
  viertel.png            persons per district (Viertel); -99 = outside Halle
  location_sizes.png     persons per school, workplace, shop and event location

Every person carries a school_id and a work_id, whatever their age. The model
only assigns schools to age group 5-14 and workplaces to 15-59, so the location
sizes here are counted for those ages only, as in halle_model.cpp.

Usage (from the repository root):
    python3 cpp/simulations/abm_halle_pais/analyze_population.py \
        --population data/Germany/Halle/halle_population_data.csv \
        --out halle_population_plots
"""
import argparse
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

OUTSIDE_HALLE = -99
ID_COLUMNS = ['age', 'home_id', 'school_id', 'event_id', 'shopping_id', 'work_id']

# Age index of the population file, see age_group_from_input in halle_model.cpp.
AGE_LABELS = ['0-4', '5-6', '7-15', '16-18', '19-21', '22-35', '36-60', '61-65', '66-75', '76-80', '81+']
AGE_UPPER = [5, 7, 16, 19, 22, 36, 61, 66, 76, 81]  # first age that is not in the group any more
SCHOOL_AGE_INDICES = [1, 2]        # model age group 5-14
WORK_AGE_INDICES = [3, 4, 5, 6]    # model age groups 15-34 and 35-59

# Halle (Saale) on 2022-12-31 by single year of age, 0 to 84, the last entry is 85 and older. Statistisches
# Landesamt Sachsen-Anhalt, report A I "Bevoelkerung nach Alter und Geschlecht" 2022 (6A104), table 1.2. Based on
# the census of 2011, like the incidences published in 2022; the census of 2022 counted 226,586 on 2022-05-15.
POPULATION_BY_AGE = [
    1869, 2136, 2133, 2259, 2482, 2334, 2329, 2255, 2282, 2207, 2238, 2121, 2176, 2225, 2217, 2126, 2056,
    2123, 2320, 2758, 3268, 3540, 3785, 3691, 3606, 3626, 3337, 3012, 2845, 2668, 2857, 2924, 3905, 3747,
    3596, 3519, 3417, 3335, 3341, 3315, 3212, 3069, 2956, 2839, 2888, 2724, 2368, 2327, 2325, 2355, 2584,
    3028, 2998, 2974, 3006, 2982, 3121, 3076, 3221, 3153, 3234, 2976, 2938, 2865, 2559, 2677, 2768, 2796,
    2819, 2866, 2904, 2784, 2779, 2552, 2201, 2106, 1764, 1856, 2521, 2542, 2372, 2714, 2485, 2334, 1906,
    8579]
# Employees subject to social insurance on 2022-06-30, report 6A606, table 7. Without civil servants,
# self-employed persons and students.
EMPLOYED_IN_HALLE = 100081
EMPLOYED_RESIDENTS = 91292
COMMUTERS_IN = 41722
COMMUTERS_OUT = 33240
# Share of households with one person, census on 2022-05-15, press release 216/2024 of the same office.
SINGLE_HOUSEHOLDS_PERCENT = 54.9

BLUE, ORANGE, AQUA = '#2a78d6', '#eb6834', '#1baf7a'
INK, MUTED, GRID = '#0b0b0b', '#52514e', '#e4e3df'


def style():
    plt.rcParams.update({
        'figure.facecolor': '#fcfcfb', 'axes.facecolor': '#fcfcfb',
        'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'text.color': INK,
        'xtick.color': MUTED, 'ytick.color': MUTED,
        'axes.spines.top': False, 'axes.spines.right': False,
        'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.8,
        'axes.axisbelow': True, 'font.size': 11, 'axes.titlesize': 13,
        'axes.titleweight': 'bold', 'legend.frameon': False,
        'savefig.dpi': 150, 'savefig.bbox': 'tight'})


def official_age_groups():
    """Official population summed up to the age groups of the population file."""
    return np.array([part.sum() for part in np.split(np.array(POPULATION_BY_AGE), AGE_UPPER)])


def age_counts(df):
    return df.age.value_counts().reindex(range(len(AGE_LABELS)), fill_value=0).to_numpy()


def plot_age(df, out):
    fig, ax = plt.subplots(figsize=(10, 5))
    x = np.arange(len(AGE_LABELS))
    resident = df.Viertel != OUTSIDE_HALLE
    for shift, label, counts, color in [
            (-0.27, 'Synthetic, Halle residents', age_counts(df[resident]), BLUE),
            (0, 'Official, end of 2022', official_age_groups(), AQUA),
            (0.27, 'Synthetic, from outside Halle', age_counts(df[~resident]), ORANGE)]:
        ax.bar(x + shift, counts, width=0.25, color=color, label=label)
    ax.set_xticks(x, AGE_LABELS)
    ax.set_xlabel('Age group of the population file')
    ax.set_ylabel('Persons')
    ax.set_title('Age structure')
    ax.grid(axis='x', visible=False)
    ax.legend(loc='upper left')
    fig.savefig(os.path.join(out, 'age_distribution.png'))
    plt.close(fig)


def plot_households(df, out):
    sizes = df[df.Viertel != OUTSIDE_HALLE].groupby('home_id').size()
    share = sizes.value_counts(normalize=True).sort_index() * 100
    fig, ax = plt.subplots(figsize=(7, 4.5))
    bars = ax.bar(share.index, share.values, width=0.8, color=BLUE,
                  edgecolor='#fcfcfb', linewidth=2)
    ax.bar_label(bars, labels=[f'{v:.1f}%' for v in share.values], color=MUTED, padding=3)
    ax.set_xticks(share.index)
    ax.set_xlabel('Persons per household')
    ax.set_ylabel('Share of households (%)')
    ax.set_title(f'Household sizes, Halle residents (mean {sizes.mean():.2f})')
    ax.grid(axis='x', visible=False)
    fig.savefig(os.path.join(out, 'household_size.png'))
    plt.close(fig)


def plot_viertel(df, out):
    counts = df.Viertel.value_counts().sort_values()
    colors = [ORANGE if v == OUTSIDE_HALLE else BLUE for v in counts.index]
    labels = ['outside (-99)' if v == OUTSIDE_HALLE else str(v) for v in counts.index]
    fig, ax = plt.subplots(figsize=(8, 0.22 * len(counts) + 1.5))
    ax.barh(labels, counts.values, height=0.75, color=colors)
    ax.set_xlabel('Persons')
    ax.set_title('Persons per district (Viertel)')
    ax.grid(axis='y', visible=False)
    ax.tick_params(axis='y', labelsize=8)
    fig.savefig(os.path.join(out, 'viertel.png'))
    plt.close(fig)


def location_sizes(df):
    return {
        'School (ages 5-15)': df[df.age.isin(SCHOOL_AGE_INDICES)].groupby('school_id').size(),
        'Work (ages 16-60)': df[df.age.isin(WORK_AGE_INDICES)].groupby('work_id').size(),
        'Basics shop (all)': df.groupby('shopping_id').size(),
        'Social event (all)': df.groupby('event_id').size(),
    }


def plot_locations(sizes, out):
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    for ax, (name, s) in zip(axes.flat, sizes.items()):
        bins = np.logspace(0, np.log10(s.max() + 1), 30)
        ax.hist(s.values, bins=bins, color=BLUE, edgecolor='#fcfcfb', linewidth=1)
        ax.set_xscale('log')
        ax.set_title(name)
        ax.set_xlabel('Persons assigned (log scale)')
        ax.set_ylabel('Locations')
        ax.text(0.98, 0.95, f'n = {len(s):,}\nmedian = {s.median():,.0f}\nmax = {s.max():,}',
                transform=ax.transAxes, ha='right', va='top', color=MUTED)
        ax.grid(axis='x', visible=False)
    fig.suptitle('Location sizes', fontweight='bold')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'location_sizes.png'))
    plt.close(fig)


def compare(df):
    """Quantities of the population file next to their official figure."""
    resident = df[df.Viertel != OUTSIDE_HALLE]
    outside = df[df.Viertel == OUTSIDE_HALLE]
    households = resident.groupby('home_id').size()
    rows = [('Halle residents', len(resident), sum(POPULATION_BY_AGE))]
    rows += [(f'Residents aged {label}', count, official)
             for label, count, official in zip(AGE_LABELS, age_counts(resident), official_age_groups())]
    rows += [
        ('Persons from outside / commuters into Halle', len(outside), COMMUTERS_IN),
        ('One-person households in percent', 100 * (households == 1).mean(), SINGLE_HOUSEHOLDS_PERCENT),
        ('Persons working in Halle in the model / employed there', df.age.isin(WORK_AGE_INDICES).sum(),
         EMPLOYED_IN_HALLE),
        ('Residents working in the model / employed residents', resident.age.isin(WORK_AGE_INDICES).sum(),
         EMPLOYED_RESIDENTS),
        ('Residents working outside Halle', 0, COMMUTERS_OUT)]
    table = pd.DataFrame(rows, columns=['quantity', 'population_file', 'official'])
    table['ratio'] = table.population_file / table.official
    return table.round(3)


def check(df, sizes):
    """Totals that need no official figure, to find errors in the file."""
    resident = df[df.Viertel != OUTSIDE_HALLE]
    outside = df[df.Viertel == OUTSIDE_HALLE]
    households = resident.groupby('home_id').agg(size=('age', 'size'), oldest=('age', 'max'))
    rows = [('Persons', len(df)),
            ('Persons with a missing value in a column of the model', df[ID_COLUMNS].isna().any(axis=1).sum()),
            ('Persons with an age index outside 0-10', (~df.age.isin(range(len(AGE_LABELS)))).sum()),
            ('Repeated PersonID', df.PersonID.duplicated().sum() if 'PersonID' in df else np.nan),
            ('Persons from outside not of working age (16-60)', (~outside.age.isin(WORK_AGE_INDICES)).sum()),
            ('Homes shared by residents and persons from outside',
             len(set(resident.home_id) & set(outside.home_id))),
            ('Households of residents', len(households)),
            ('Mean household size', households['size'].mean()),
            ('Largest household', households['size'].max()),
            ('Households with more than 10 persons', (households['size'] > 10).sum()),
            ('Households with nobody older than 15', (households.oldest <= max(SCHOOL_AGE_INDICES)).sum()),
            ('Persons per home from outside, mean', outside.groupby('home_id').size().mean()),
            ('Districts (Viertel)', resident.Viertel.nunique())]
    rows += [(f'Persons from outside aged {label}', count) for label, count in zip(AGE_LABELS, age_counts(outside))]
    if 'PersonID' in df:
        pairs = outside.merge(resident.drop_duplicates('PersonID'), on='PersonID')
        rows += [('Persons from outside with the PersonID of a resident', len(pairs)),
                 ('Of these, with the same age group', (pairs.age_x == pairs.age_y).sum())]
    for name, size in sizes.items():
        rows += [(f'{name}: locations', len(size)), (f'{name}: median size', size.median()),
                 (f'{name}: 95% quantile of the size', size.quantile(0.95)), (f'{name}: largest', size.max())]
    return pd.DataFrame(rows, columns=['quantity', 'value']).round(3)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n', maxsplit=1)[0])
    parser.add_argument('--population', default='data/Germany/Halle/halle_population_data.csv')
    parser.add_argument('--out', default='halle_population_plots')
    args = parser.parse_args()

    df = pd.read_csv(args.population)
    missing = [column for column in ID_COLUMNS + ['Viertel'] if column not in df]
    if missing:
        raise SystemExit(f'{args.population} has no column {", ".join(missing)}.')
    os.makedirs(args.out, exist_ok=True)
    style()

    sizes = location_sizes(df)
    comparison, checks = compare(df), check(df, sizes)
    comparison.to_csv(os.path.join(args.out, 'comparison.csv'), index=False)
    checks.to_csv(os.path.join(args.out, 'checks.csv'), index=False)
    print(comparison.to_string(index=False))
    print()
    print(checks.to_string(index=False))
    plot_age(df, args.out)
    plot_households(df, args.out)
    plot_viertel(df, args.out)
    plot_locations(sizes, args.out)
    print(f'Written to {args.out}/')


if __name__ == '__main__':
    main()
