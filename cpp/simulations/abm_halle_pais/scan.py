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
"""Scan the four fitted parameters of the Halle ABM and compare the runs with the observed data.

Every scenario is run with the same parameter samples and seeds, so differences between scenarios come from the
scenario. Finished runs are skipped, so an interrupted scan can be started again with the same command.

    python3 scan.py --binary build/bin/abm_halle_run --data <folder with the Halle files> --out <folder>
        --samples 100 --scenario current --scenario "friday:weekday=4"

A scenario is "name" or "name:option=value,...", with the options weekday, severe_factor and deaths_per_severe of
halle_run.cpp. Only daily totals are written, never anything about single persons:

    runs/<scenario>_<sample>.csv    daily totals of one run, for the model population
    parameters.csv                  parameters and seed of every sample
    distances.csv, summary.csv      comparison with the observed data (needs halle_observed.csv)
    scan.png                        median and 80% range of the runs per scenario, and the observed data
    info.json                       commit, options and settings
"""
import argparse
import datetime
import glob
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

#: Fitted parameters with the bounds of fitting_bayesflow.py, and the option names of halle_run.cpp.
BOUNDS = {'shedding': (1.4, 2.0), 'dark_figure': (
    2.5, 5.5), 'test_prob': (0.01, 0.045), 'test_ratio': (2.0, 15.0)}
CHANNELS = ['deaths', 'admissions', 'icu', 'reported']
FLOWS = ['deaths', 'admissions', 'reported']


def sample_parameters(number, seed):
    """Latin hypercube sample of the four parameters, with one seed per sample."""
    rng = np.random.default_rng(seed)
    columns = {}
    for name, (low, high) in BOUNDS.items():
        columns[name] = low + (high - low) * \
            (rng.permutation(number) + rng.random(number)) / number
    columns['seed'] = 1000 * seed + 10 * np.arange(number)
    return pd.DataFrame(columns)


def parse_scenario(text):
    name, _, options = text.partition(':')
    return name, dict(option.split('=') for option in options.split(',') if option)


def run(args, name, options, index, row):
    path = os.path.join(args.out, 'runs', f'{name}_{index}.csv')
    if os.path.exists(path):
        return True
    call = [args.binary, '--persons', args.persons, '--contacts', args.contacts, '--history', args.history,
            '--days', str(args.days), '--seed', str(int(row['seed'])), '--out', path + '.part']
    for key in BOUNDS:
        call += ['--' + key, repr(float(row[key]))]
    for key, value in options.items():
        call += ['--' + key, value]
    result = subprocess.run(call, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        print(f'{name} {index} failed: {result.stderr.strip()[-300:]}')
        return False
    os.rename(path + '.part', path)
    return True


def weekly(frame):
    """Seven-day sums of new deaths, admissions and reported cases, and the seven-day mean of the ICU occupancy."""
    daily = frame[CHANNELS].astype(float).copy()
    daily['deaths'] = daily['deaths'].diff().fillna(daily['deaths'])
    out = daily.rolling(7).sum()
    out['icu'] = daily['icu'].rolling(7).mean()
    return out.iloc[6:].reset_index(drop=True)


def evaluate(args, scenarios, parameters):
    observed_path = os.path.join(
        args.data, 'halle_observed.csv') if args.observed is None else args.observed
    observed, scale = None, 1.0
    with open(args.persons) as handle:
        agents = sum(1 for _ in handle) - 1
    if os.path.exists(observed_path):
        observed = weekly(pd.read_csv(observed_path).iloc[:args.days])
        meta_path = os.path.splitext(observed_path)[0] + '_meta.json'
        with open(meta_path) as handle:
            scale = json.load(handle)['halle_population'] / agents
    print(f'{agents} agents, simulated numbers are multiplied by {scale:.3f}')

    figure, axes = plt.subplots(1, 4, figsize=(17, 4.2))
    rows, summary = [], []
    colors = ['#155489', '#E89A63', '#5D8A2B', '#A34427', '#741194', '#20A398']
    for number, name in enumerate(scenarios):
        curves = {}
        for index in parameters.index:
            path = os.path.join(args.out, 'runs', f'{name}_{index}.csv')
            if os.path.exists(path):
                curves[index] = weekly(pd.read_csv(path)) * scale
        if not curves:
            continue
        for axis, channel in zip(axes, CHANNELS):
            values = np.array([curve[channel] for curve in curves.values()])
            low, mid, high = np.quantile(values, [0.1, 0.5, 0.9], axis=0)
            days = np.arange(values.shape[1]) + 6
            color = colors[number % len(colors)]
            axis.plot(days, mid, color=color, label=name)
            axis.fill_between(days, low, high, color=color, alpha=0.2, lw=0)
            entry = {'scenario': name, 'channel': channel, 'runs': len(curves), 'median_mean': mid.mean(),
                     'lowest_run_mean': values.mean(axis=1).min(), 'highest_run_mean': values.mean(axis=1).max()}
            if observed is not None:
                entry['observed_mean'] = observed[channel].mean()
                entry['median_over_observed'] = mid.mean(
                ) / max(observed[channel].mean(), 1e-9)
            summary.append(entry)
        if observed is not None:
            for index, curve in curves.items():
                # Mean squared difference of the logarithms, so that every channel counts the same.
                parts = {c: float(
                    np.mean((np.log1p(curve[c]) - np.log1p(observed[c]))**2)) for c in CHANNELS}
                rows.append({'scenario': name, 'sample': index, **parameters.loc[index].to_dict(), **parts,
                             'distance': sum(parts.values())})
    for axis, channel in zip(axes, CHANNELS):
        if observed is not None:
            axis.plot(np.arange(len(observed)) + 6,
                      observed[channel], color='black', lw=2, label='observed')
        axis.set_yscale('symlog', linthresh=1)
        axis.set_title(
            f'{channel}, 7-day {"sum" if channel in FLOWS else "mean"}')
        axis.set_xlabel('day')
    axes[0].legend(fontsize=8)
    figure.tight_layout()
    figure.savefig(os.path.join(args.out, 'scan.png'), dpi=150)
    pd.DataFrame(summary).round(3).to_csv(
        os.path.join(args.out, 'summary.csv'), index=False)
    print(pd.DataFrame(summary).round(2).to_string(index=False))
    if rows:
        distances = pd.DataFrame(rows).sort_values('distance')
        distances.to_csv(os.path.join(args.out, 'distances.csv'), index=False)
        print('\nbest runs:\n' + distances.head(10).round(3).to_string(index=False))


def main():
    parser = argparse.ArgumentParser(
        description=__doc__.split('\n', maxsplit=1)[0])
    parser.add_argument('--binary', required=True)
    parser.add_argument('--data', required=True,
                        help='Folder with the population, history and observed files.')
    parser.add_argument(
        '--persons', help='Default: halle_population_data.csv in --data')
    parser.add_argument(
        '--history', help='Default: 260304_infections_vaccines_halle.csv in --data')
    parser.add_argument('--contacts', help='Default: contacts in --data')
    parser.add_argument(
        '--observed', help='Default: halle_observed.csv in --data')
    parser.add_argument('--out', required=True)
    parser.add_argument('--samples', type=int, default=100)
    parser.add_argument('--days', type=int, default=90)
    parser.add_argument('--jobs', type=int, default=10)
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--scenario', action='append',
                        help='name or name:option=value,... (repeatable)')
    args = parser.parse_args()
    args.persons = args.persons or os.path.join(
        args.data, 'halle_population_data.csv')
    args.history = args.history or os.path.join(
        args.data, '260304_infections_vaccines_halle.csv')
    args.contacts = args.contacts or os.path.join(args.data, 'contacts')
    args.binary = os.path.abspath(args.binary)
    scenarios = dict(parse_scenario(text)
                     for text in args.scenario or ['current'])

    observed = args.observed or os.path.join(args.data, 'halle_observed.csv')
    needed = [args.binary, args.persons, args.history, args.contacts]
    if os.path.exists(observed):
        needed.append(os.path.splitext(observed)[0] + '_meta.json')
    else:
        print(f'No observed data at {observed}, the runs are not compared with any.')
    missing = [path for path in needed if not os.path.exists(path)]
    if missing:
        raise SystemExit('Not found: ' + ', '.join(missing))

    settings = {'samples': args.samples, 'days': args.days, 'seed': args.seed, 'scenarios': scenarios,
                'persons': os.path.basename(args.persons)}
    info_path = os.path.join(args.out, 'info.json')
    if os.path.exists(info_path):
        with open(info_path) as handle:
            old = json.load(handle)
        if any(old[key] != settings[key] for key in ('samples', 'days', 'seed', 'persons')) or any(
                old['scenarios'].get(name, options) != options for name, options in scenarios.items()):
            raise SystemExit(
                f'{args.out} holds a scan with other settings, choose another --out.')
    os.makedirs(os.path.join(args.out, 'runs'), exist_ok=True)
    for left_over in glob.glob(os.path.join(args.out, 'runs', '*.part')):
        os.remove(left_over)
    here = os.path.dirname(os.path.abspath(__file__))

    def git(*command):
        return subprocess.run(['git', '-C', here, *command], capture_output=True, text=True, check=False).stdout.strip()

    settings.update(commit=git('rev-parse', 'HEAD'), uncommitted_changes=bool(git('status', '--short', '--', '../..')),
                    date=datetime.datetime.now().isoformat(timespec='seconds'))
    with open(info_path, 'w') as handle:
        json.dump(settings, handle, indent=2)

    parameters = sample_parameters(args.samples, args.seed)
    parameters.to_csv(os.path.join(
        args.out, 'parameters.csv'), index_label='sample')
    tasks = [(name, options, index, row) for index, row in parameters.iterrows()
             for name, options in scenarios.items()]
    with ThreadPoolExecutor(args.jobs) as pool:
        done = 0
        for ok in pool.map(lambda task: run(args, *task), tasks):
            done += ok
            if done % 10 == 0 and ok:
                print(
                    f'{datetime.datetime.now():%H:%M:%S} {done} of {len(tasks)} runs done', flush=True)
    print(f'{done} of {len(tasks)} runs done')
    evaluate(args, scenarios, parameters)


if __name__ == '__main__':
    main()
