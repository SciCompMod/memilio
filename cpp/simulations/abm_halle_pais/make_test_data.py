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
"""Write made-up input files in the format of the Halle files, to test the model without real data.

Nothing here comes from the real files. Sizes follow the README and the comments in halle_model.cpp
(286,022 persons, 15 shops, schools of about 100, small workplaces with a long tail). Age shares, infection
and vaccination dates are rough guesses. Results with these files say how the model reacts, not what
happened in Halle. The contact matrices are the ones in the comments of cpp/examples/abm_aims_halle.cpp.

    python3 make_test_data.py <output folder> [number of persons]
"""
import datetime
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
START = datetime.date(2022, 7, 1)
#: Share per age index of the population file: 0-4, 5-6, 7-15, 16-18, 19-21, 22-35, 36-60, 61-65, 66-75, 76-80, 81+
AGE_SHARES = [0.045, 0.018, 0.078, 0.025, 0.035, 0.200, 0.325, 0.065, 0.110, 0.040, 0.059]
COHORT_BINS = {'18-20': 0.03, '20-29': 0.17, '30-39': 0.17, '40-49': 0.15, '50-59': 0.18, '60-69': 0.16, '70+': 0.14}
#: Guessed share of the cohort with a known infection in the 30 days before the start.
RECENT_SHARE = 0.025


def write_population(path, n, rng):
    age = rng.choice(len(AGE_SHARES), size=n, p=AGE_SHARES)
    home = np.repeat(np.arange(n), rng.choice([1, 2, 3, 4, 5], size=n, p=[0.5, 0.3, 0.1, 0.07, 0.03]))[:n]
    rng.shuffle(home)
    work_sizes = np.minimum(1 + rng.lognormal(2.4, 1.2, size=n), 4464 * n / 286022 + 1)
    work = rng.choice(n, size=n, p=_sizes_to_shares(work_sizes, n))
    columns = [age, home, rng.integers(0, max(1, n // 1000), n), rng.integers(0, max(1, n // 300), n),
               rng.integers(0, 15, n), work]
    # Columns that only analyze_population.py reads, from their own generator so that the others do not change.
    extra = np.random.default_rng(1)
    outside = (age >= 3) & (age <= 6) & (extra.random(n) < 0.26)
    viertel = np.where(outside, -99, extra.integers(1, 44, n))
    np.savetxt(path, np.column_stack(columns + [np.arange(n), viertel]), fmt='%d', delimiter=',', comments='',
               header='age,home_id,school_id,event_id,shopping_id,work_id,PersonID,Viertel')


def _sizes_to_shares(sizes, n):
    """Use as many workplaces as are needed to employ about n persons, all others get share 0."""
    shares = np.where(np.cumsum(sizes) <= n, sizes, 0.0)
    return shares / shares.sum()


def write_cohort(path, n, rng):
    def day(first, last):
        return (START - datetime.timedelta(days=int(rng.integers(first, last)))).isoformat()

    bins = rng.choice(list(COHORT_BINS), size=n, p=list(COHORT_BINS.values()))
    names = [f'ih_infection_{i}_date' for i in range(1, 5)] + [f'ih_vaccine_{i}_date' for i in range(1, 4)]
    with open(path, 'w') as out:
        out.write('age_group,' + ','.join(names) + '\n')
        for name in bins:
            infections = [day(31, 850)] if rng.random() < 0.5 else []
            if rng.random() < RECENT_SHARE:
                infections.append(day(1, 30))
            doses = rng.choice([0, 1, 2, 3], p=[0.12, 0.03, 0.2, 0.65])
            vaccinations = [day(*w) for w in ((330, 540), (290, 330), (120, 280))[:doses]]
            row = infections + ['NA'] * (4 - len(infections)) + vaccinations + ['NA'] * (3 - doses)
            out.write(name + ',' + ','.join(row) + '\n')


def write_contacts(folder):
    source = open(os.path.join(HERE, '..', '..', 'examples', 'abm_aims_halle.cpp')).read()
    names = {'baseline_home': 'baseline_home', 'baseline_school': 'baseline_school_pf_aver',
             'baseline_work': 'baseline_work', 'baseline_other': 'baseline_other'}
    os.makedirs(folder, exist_ok=True)
    for name, target in names.items():
        block = re.search(r'/\* ' + name + r'\s*\n(.*?)\*/', source, re.S).group(1)
        matrix = np.array([[float(x) for x in line.split()] for line in block.strip().splitlines()])
        assert matrix.shape == (6, 6), name
        np.savetxt(os.path.join(folder, target + '.txt'), matrix, fmt='%.4f')


if __name__ == '__main__':
    out_dir = sys.argv[1]
    persons = int(sys.argv[2]) if len(sys.argv) > 2 else 286022
    generator = np.random.default_rng(20220701)
    write_contacts(os.path.join(out_dir, 'contacts'))
    write_population(os.path.join(out_dir, 'test_population.csv'), persons, generator)
    write_cohort(os.path.join(out_dir, 'test_history.csv'), 5000, generator)
