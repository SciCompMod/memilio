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
"""Build the observed data the Halle ABM is fitted to.

Writes one row per day of the fit window with the real counts for Halle (Saale),
county 15002, in the same channels as the model output (halle_model.h):

  deaths      cumulative deaths since the start of the window. RKI dates a death
              by the reference date of its case, so the series is shifted by
              DEATH_DELAY_DAYS, as in paper_abm_bs_testing.cpp.
  admissions  new hospital admissions. Only published per state, so the
              Sachsen-Anhalt series is scaled by the population share of Halle.
              RKI dates an admission by the reporting date of its case.
  icu         COVID-19 patients in intensive care (DIVI) in the hospitals of Halle,
              wherever the patients live.
  icu_state   the same for Sachsen-Anhalt, scaled by the population share of Halle
              like the admissions. Not used by the fit, for comparison with icu.
  reported    newly reported cases by reporting date, Halle.

All values are daily and unsmoothed; the fit compares 7-day sums of the flows. Do not
download moving averages (-m 7) for it, they would smooth the data a second time.
RKI publishes admissions only as 7-day sums. Their daily values are reconstructed by
memilio-epidata and not reliable for single days, but their 7-day sums are the published ones.

With --report <folder>, the 7-day values are also written as a table and a plot.
A JSON file with the populations needed to scale the model output is written
next to the CSV.

Input files are the outputs of the memilio-epidata console scripts. With their
default output folder (data/ of the repository) they write into data/Germany/pydata,
the default --data-dir:
    getcasedata                       -> cases_all_county.json
    getcasedata --rep-date -r         -> cases_all_county_repdate.json (-r reuses the
                                         download of the previous call)
    getdividata                       -> county_divi.json, state_divi.json
    gethospitalizationdata            -> hospit_state_all_dates.json
    getpopuldata                      -> county_current_population.json
With -o <dir> they write into <dir>/Germany/pydata instead. The *_ma1 variants of
the case files are accepted as well. The case files are cumulative and have no row
on days without a new case in the county, so missing days take the last value.
"""
import argparse
import csv
import datetime
import json
import os

HALLE_COUNTY_ID = 15002
SACHSEN_ANHALT_STATE_ID = 15
CHANNELS = ['deaths', 'admissions', 'icu', 'icu_state', 'reported']
WINDOW = 7
#: Needed files, with the accepted names, and the command that writes them.
SOURCES = {
    'population': (('county_current_population.json',), 'getpopuldata'),
    'reported': (('cases_all_county_repdate.json', 'cases_all_county_repdate_ma1.json'), 'getcasedata --rep-date -r'),
    'deaths': (('cases_all_county.json', 'cases_all_county_ma1.json'), 'getcasedata'),
    'icu': (('county_divi.json',), 'getdividata'),
    'icu_state': (('state_divi.json',), 'getdividata'),
    'admissions': (('hospit_state_all_dates.json',), 'gethospitalizationdata')}
#: Days from the reference date of a case to the death, see paper_abm_bs_testing.cpp.
DEATH_DELAY_DAYS = 18


def find_files(data_dir):
    """Path of the first existing file of every source. Stops with a list of all missing ones."""
    found, missing = {}, []
    for source, (names, command) in SOURCES.items():
        paths = [os.path.join(data_dir, name) for name in names if os.path.exists(os.path.join(data_dir, name))]
        if paths:
            found[source] = paths[0]
        else:
            missing.append(f'  {names[0]:34s} from {command}')
    if missing:
        raise SystemExit(f'Missing in {data_dir}:\n' + '\n'.join(missing))
    return found


def load(path):
    with open(path) as handle:
        return os.path.basename(path), json.load(handle)


def series(records, key, value, filter_key, filter_value, source):
    """Extract a {date: value} mapping for one county or state."""
    out = {}
    for record in records:
        if record.get(filter_key) == filter_value:
            out[datetime.date.fromisoformat(record[key][:10])] = float(record[value])
    if not out:
        raise SystemExit(f'{source} has no entries for {filter_key} {filter_value}.')
    return out


def at(values, date, source):
    if date not in values:
        raise SystemExit(f'{source} has no entry for {date}; it covers {min(values)} to {max(values)}. '
                         'Download more recent data.')
    return values[date]


def cumulative_at(values, date, source):
    """Value of a cumulative series on date, carrying the last entry forward over missing days."""
    if not min(values) <= date <= max(values):
        raise SystemExit(f'{source} covers {min(values)} to {max(values)}, not {date}. '
                         'Download more recent data.')
    while date not in values:
        date -= datetime.timedelta(days=1)
    return values[date]


def weekly(key, daily):
    """7-day values as in the fit: the mean for the occupancy, the sum of new events for the others."""
    if key == 'deaths':
        daily = [value - before for value, before in zip(daily, [0] + daily[:-1])]
    sums = [sum(daily[day - WINDOW + 1:day + 1]) for day in range(WINDOW - 1, len(daily))]
    return [value / WINDOW for value in sums] if key.startswith('icu') else sums


def report(folder, dates, curves):
    """Write the 7-day values of every day as a table and a plot."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    values = {key: weekly(key, curves[key]) for key in CHANNELS}
    days = dates[WINDOW - 1:]
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, 'observed_7day.csv'), 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['last_date'] + CHANNELS)
        for index, date in enumerate(days):
            writer.writerow([date.isoformat()] + [round(values[key][index], 2) for key in CHANNELS])

    figure, axes = plt.subplots(1, 4, figsize=(17, 4))
    for axis, key in zip(axes, ['deaths', 'admissions', 'icu', 'reported']):
        axis.plot(days, values[key], color='#155489', label='hospitals of Halle' if key == 'icu' else None)
        if key == 'icu':
            axis.plot(days, values['icu_state'], color='#E89A63', label='Sachsen-Anhalt, scaled')
            axis.legend()
        axis.set_title(f'{key}, 7-day {"mean" if key == "icu" else "sum"}')
        axis.set_ylim(bottom=0)
        axis.tick_params(axis='x', rotation=45)
    figure.tight_layout()
    figure.savefig(os.path.join(folder, 'observed_7day.png'), dpi=150)
    print(f'Wrote the 7-day values to {folder}.')


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--data-dir', default='data/Germany/pydata',
                        help='Directory holding the memilio-epidata output.')
    parser.add_argument('--start-date', default='2022-07-01')
    parser.add_argument('--num-days', type=int, default=90)
    parser.add_argument('--out', default='data/Germany/Halle/halle_observed.csv')
    parser.add_argument('--report', help='Folder for a table and a plot of the 7-day values.')
    args = parser.parse_args()
    files = find_files(args.data_dir)

    start = datetime.date.fromisoformat(args.start_date)
    dates = [start + datetime.timedelta(days=d) for d in range(args.num_days)]

    name, records = load(files['population'])
    population = {r['ID_County']: r['Population'] for r in records}
    halle_population = population[HALLE_COUNTY_ID]
    state_population = sum(p for county, p in population.items()
                           if county // 1000 == SACHSEN_ANHALT_STATE_ID)

    name, records = load(files['reported'])
    confirmed = series(records, 'Date', 'Confirmed', 'ID_County', HALLE_COUNTY_ID, name)
    reported = [cumulative_at(confirmed, d, name) - cumulative_at(confirmed, d - datetime.timedelta(days=1), name)
                for d in dates]

    name, records = load(files['deaths'])
    deaths_by_refdate = series(records, 'Date', 'Deaths', 'ID_County', HALLE_COUNTY_ID, name)
    delay = datetime.timedelta(days=DEATH_DELAY_DAYS)
    deaths_at_start = cumulative_at(deaths_by_refdate, start - delay - datetime.timedelta(days=1), name)
    deaths = [cumulative_at(deaths_by_refdate, d - delay, name) - deaths_at_start for d in dates]

    name, records = load(files['icu'])
    icu_by_date = series(records, 'Date', 'ICU', 'ID_County', HALLE_COUNTY_ID, name)
    icu = [at(icu_by_date, d, name) for d in dates]

    name, records = load(files['admissions'])
    state_admissions = series(records, 'Date', 'hospitalized', 'ID_State', SACHSEN_ANHALT_STATE_ID, name)
    share = halle_population / state_population
    admissions = [share * at(state_admissions, d, name) for d in dates]

    name, records = load(files['icu_state'])
    icu_by_date = series(records, 'Date', 'ICU', 'ID_State', SACHSEN_ANHALT_STATE_ID, name)
    icu_state = [share * at(icu_by_date, d, name) for d in dates]

    os.makedirs(os.path.dirname(args.out) or '.', exist_ok=True)
    with open(args.out, 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['date', 'day'] + CHANNELS)
        for day, row in enumerate(zip(dates, deaths, admissions, icu, icu_state, reported)):
            writer.writerow([row[0].isoformat(), day] + [round(v, 4) for v in row[1:]])

    meta = {'start_date': args.start_date, 'num_days': args.num_days,
            'halle_population': halle_population, 'sachsen_anhalt_population': state_population,
            'death_delay_days': DEATH_DELAY_DAYS}
    meta_path = os.path.splitext(args.out)[0] + '_meta.json'
    with open(meta_path, 'w') as handle:
        json.dump(meta, handle, indent=2)

    print(f'Wrote {args.out} and {meta_path}: {args.num_days} days from {start}, '
          f'{deaths[-1]:.0f} deaths, {sum(admissions):.0f} admissions, '
          f'ICU {min(icu):.0f}-{max(icu):.0f}, {sum(reported):.0f} reported cases.')
    if args.report:
        report(args.report, dates, dict(zip(CHANNELS, (deaths, admissions, icu, icu_state, reported))))


if __name__ == '__main__':
    main()
