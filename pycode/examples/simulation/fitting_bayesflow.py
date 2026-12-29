#############################################################################
# Copyright (C) 2020-2026 MEmilio
#
# Authors: Carlotta Gerstein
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

import json
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import pickle
from joblib import Parallel, delayed
import keras
import bayesflow as bf
import memilio.simulation as mio
import memilio.simulation.halle_abm as halle_abm
import os
os.environ["KERAS_BACKEND"] = "tensorflow"


name = "fitting_abm"
# Model, results and plots of the fit to 7-day values. Different from the files of earlier fits to daily values,
# which must not be mixed with it. The simulated training and validation data are stored as daily values of the
# model population under the old names, so existing ones can be used.
fit_name = f"{name}_weekly"

data_dir = "data/Germany/Halle"

inference_params = ['viral_shedding_rate', 'dark_figure',
                    'testing_probability_symptomatic', 'ratio_symptomatic_to_asymptomatic']
summary_vars = ['deaths', 'admissions', 'icu', 'reported']
WINDOW = 7  # days

bounds = {
    'viral_shedding_rate': (1.4, 2.0),
    'dark_figure': (2.5, 5.5),
    'testing_probability_symptomatic': (0.01, 0.045),
    'ratio_symptomatic_to_asymptomatic': (2.0, 15.0)
}
DATE_TIME = mio.Date(2022, 7, 1)


def set_fontsize(base_fontsize=17):
    fontsize = base_fontsize
    plt.rcParams.update({
        'font.size': fontsize,
        'axes.titlesize': fontsize * 1,
        'axes.labelsize': fontsize,
        'xtick.labelsize': fontsize * 0.8,
        'ytick.labelsize': fontsize * 0.8,
        'legend.fontsize': fontsize * 0.8,
        'font.family': "Arial"
    })


plt.style.use('default')

dpi = 300

colors = {"Blue": "#155489",
          "Medium blue": "#64A7DD",
          "Light blue": "#B4DCF6",
          "Lilac blue": "#AECCFF",
          "Turquoise": "#76DCEC",
          "Light green": "#B6E6B1",
          "Medium green": "#54B48C",
          "Green": "#5D8A2B",
          "Teal": "#20A398",
          "Yellow": "#FBD263",
          "Orange": "#E89A63",
          "Rose": "#CF7768",
          "Red": "#A34427",
          "Purple": "#741194",
          "Grey": "#C0BFBF",
          "Dark grey": "#616060",
          "Light grey": "#F1F1F1"}


def population_scale():
    """Population of Halle over the number of agents, the factor from model output to observed numbers."""
    with open(f"{data_dir}/halle_observed_meta.json") as f:
        halle_population = json.load(f)["halle_population"]
    with open(f"{data_dir}/halle_population_data.csv") as f:
        num_agents = sum(1 for line in f if line.strip()) - 1  # without header
    return halle_population / num_agents


def to_weekly(data, scale=1.0):
    """Turn daily values into the values that are fitted.

    Deaths (cumulative since the start), admissions and reported cases become sums over the last 7 days, the ICU
    occupancy becomes the mean over the last 7 days. The first value belongs to day 6, so T days give T - 6 values.
    7-day values do not depend on the weekday, unlike daily ones with their weekly reporting pattern.

    :param data: Dictionary with an array of shape (samples, days) for every entry of summary_vars. Other entries,
        such as the parameters, are kept.
    :param scale: Factor for all summary_vars, population_scale() for model output and 1 for observed data.
    :returns: New dictionary, data is not changed.
    """
    result = dict(data)
    for key in summary_vars:
        daily = np.asarray(data[key], dtype=float)
        if key == 'deaths':
            daily = np.diff(daily, axis=-1, prepend=0)
        windows = np.lib.stride_tricks.sliding_window_view(
            daily, WINDOW, axis=-1)
        result[key] = scale * (windows.mean(axis=-1)
                               if key == 'icu' else windows.sum(axis=-1))
    return result


def plot_results(results, validation_data, synthetic=False):
    synthetic = "_synthetic" if synthetic else ""
    fig, ax = plt.subplots(1, len(summary_vars), figsize=(12, 6))
    if len(summary_vars) == 1:
        ax = [ax]
    for i, key in enumerate(summary_vars):
        qs_80 = np.quantile(results[key], q=[0.1, 0.9], axis=0)
        qs_90 = np.quantile(results[key], q=[0.05, 0.95], axis=0)
        qs_95 = np.quantile(results[key], q=[0.025, 0.975], axis=0)

        days = np.arange(results[key].shape[1]) + WINDOW - 1
        ax[i].plot(days, np.median(
            results[key], axis=0), color=colors["Blue"], label='Simulated median')
        ax[i].fill_between(days, qs_80[0], qs_80[1], alpha=0.5,
                           color=colors["Blue"], label="80% CI")
        ax[i].fill_between(days, qs_90[0], qs_90[1], alpha=0.3,
                           color=colors["Blue"], label="90% CI")
        ax[i].fill_between(days, qs_95[0], qs_95[1], alpha=0.1,
                           color=colors["Blue"], label="95% CI")
        ax[i].plot(days,
                   validation_data[key][0], color=colors["Red"], label='True data')
        ax[i].set_title(f"{key}, 7-day {'mean' if key == 'icu' else 'sum'}")
    ax[1].set_xlabel("time [days]")
    ax[0].set_ylabel("number of people")
    ax[0].legend(loc="upper left")
    fig.tight_layout()
    fig.savefig(f"{name}/predictions_{fit_name}{synthetic}.png", dpi=dpi)
    plt.close()


def run_abm(viral_shedding_rate, dark_figure, testing_probability_symptomatic, ratio_symptomatic_to_asymptomatic):
    mio.set_log_level(mio.LogLevel.Warning)
    file_path = os.path.dirname(os.path.abspath(__file__))

    person_file = f"{data_dir}/halle_population_data.csv"
    contact_dir = f"{data_dir}/contacts"
    history_file = f"{data_dir}/260304_infections_vaccines_halle.csv"
    start_date = DATE_TIME
    num_days_sim = 90

    samples = [viral_shedding_rate, dark_figure,
               testing_probability_symptomatic, ratio_symptomatic_to_asymptomatic]

    result = halle_abm.run_once(
        person_file, contact_dir, history_file, samples, start_date, num_days_sim)
    result = np.vstack([np.asarray(result[0]), np.asarray(result[1]).T])
    return {'deaths': result[1],
            'admissions': result[2],
            'icu': result[3],
            'reported': result[4]}


def prior():
    return {
        'viral_shedding_rate': np.random.uniform(*bounds['viral_shedding_rate']),
        'dark_figure': np.random.uniform(*bounds['dark_figure']),
        'testing_probability_symptomatic': np.random.uniform(*bounds['testing_probability_symptomatic']),
        'ratio_symptomatic_to_asymptomatic': np.random.uniform(*bounds['ratio_symptomatic_to_asymptomatic'])
    }


def load_real_data():
    """Observed daily values for Halle, see prepare_observed_data.py."""
    df = pd.read_csv(f"{data_dir}/halle_observed.csv")
    return {key: df[key].to_numpy()[np.newaxis, :] for key in summary_vars}


def create_train_data(filename, number_samples=1000):

    simulator = bf.simulators.make_simulator(
        [prior, run_abm]
    )
    trainings_data = simulator.sample_parallel(number_samples)
    with open(filename, 'wb') as f:
        pickle.dump(trainings_data, f, pickle.HIGHEST_PROTOCOL)


def load_pickle(path):
    with open(path, "rb") as f:
        return pickle.load(f)


def is_state_key(k: str) -> bool:
    return 'state' in k


def concat_dicts(base: dict, new: dict) -> dict:
    missing = set(base) - set(new)
    if missing:
        raise KeyError(f"new dict missing keys: {sorted(missing)}")
    for k in base:
        base[k] = np.concatenate([base[k], new[k]], axis=0)
    return base


def _run_single_abm(params):
    return run_abm(**params)          # each key: (T,)


def stack_results(result_list):
    return {k: np.stack([r[k] for r in result_list], axis=0)   # (S, T)
            for k in summary_vars}


def get_workflow():

    simulator = bf.make_simulator(
        [prior, run_abm]
    )
    adapter = (
        bf.Adapter()
        .to_array()
        .convert_dtype("float64", "float32")
        .constrain("viral_shedding_rate", lower=bounds["viral_shedding_rate"][0], upper=bounds["viral_shedding_rate"][1])
        .constrain("dark_figure", lower=bounds["dark_figure"][0], upper=bounds["dark_figure"][1])
        .constrain("testing_probability_symptomatic", lower=bounds["testing_probability_symptomatic"][0], upper=bounds["testing_probability_symptomatic"][1])
        .constrain("ratio_symptomatic_to_asymptomatic", lower=bounds["ratio_symptomatic_to_asymptomatic"][0], upper=bounds["ratio_symptomatic_to_asymptomatic"][1])
        .concatenate(inference_params, into="inference_variables", axis=-1)
        .expand_dims(summary_vars, axis=-1)
        .concatenate(summary_vars, into="summary_variables", axis=-1)
    )

    summary_network = bf.networks.TimeSeriesNetwork(
        summary_dim=len(bounds)*2, dropout=0.1
    )
    inference_network = bf.networks.FlowMatching()

    workflow = bf.BasicWorkflow(
        simulator=simulator,
        adapter=adapter,
        summary_network=summary_network,
        inference_network=inference_network,
        standardize='all'
    )

    return workflow


def run_training(num_training_files=20, num_epochs=200):
    train_template = name+"/trainings_data{i}_"+name+".pickle"
    val_path = f"{name}/validation_data_{name}.pickle"

    # training data
    train_files = [train_template.format(i=i)
                   for i in range(1, 1+num_training_files)]
    trainings_data = None
    for p in train_files:
        d = load_pickle(p)
        if trainings_data is None:
            trainings_data = d
        else:
            trainings_data = concat_dicts(trainings_data, d)

    # validation data
    validation_data = load_pickle(val_path)

    scale = population_scale()
    trainings_data = to_weekly(trainings_data, scale)
    validation_data = to_weekly(validation_data, scale)

    # check data
    workflow = get_workflow()
    print("summary_variables shape:", workflow.adapter(
        trainings_data)["summary_variables"].shape)
    print("inference_variables shape:", workflow.adapter(
        trainings_data)["inference_variables"].shape)

    history = workflow.fit_offline(
        data=trainings_data, epochs=num_epochs, batch_size=64, validation_data=validation_data
    )

    workflow.estimator.save(
        filepath=os.path.join(f"{name}/model_{fit_name}.keras")
    )

    plots = workflow.plot_default_diagnostics(
        test_data=validation_data, calibration_ecdf_kwargs={
            'difference': True, 'stacked': True}
    )
    plots['losses'].savefig(f'{name}/losses_{fit_name}.png')
    plots['recovery'].savefig(f'{name}/recovery_{fit_name}.png')
    plots['calibration_ecdf'].savefig(
        f'{name}/calibration_ecdf_{fit_name}.png')


def run_inference(num_samples=1000, on_synthetic_data=False, n_jobs=None):
    val_path = f"{name}/validation_data_{name}.pickle"
    synthetic = "_synthetic" if on_synthetic_data else ""

    scale = population_scale()
    if on_synthetic_data:
        validation_data = load_pickle(val_path)
        real_data_dict = to_weekly({key: validation_data[key][0:1]
                                    for key in summary_vars}, scale)
    else:
        real_data_dict = to_weekly(load_real_data())

    workflow = get_workflow()
    workflow.load_estimator(path=os.path.join(
        f"{name}/model_{fit_name}.keras"))

    if os.path.exists(f'{name}/results_{fit_name}{synthetic}.pickle'):
        results = load_pickle(f'{name}/results_{fit_name}{synthetic}.pickle')
        print("loaded results from file")
    else:
        samples = workflow.sample(
            conditions=real_data_dict, num_samples=num_samples)

        param_list = [
            {k: float(samples[k][0, i][0]) for k in inference_params}
            for i in range(num_samples)
        ]

        if n_jobs is None:
            n_jobs = int(os.environ.get("SLURM_CPUS_PER_TASK", 1))

        results = Parallel(n_jobs=n_jobs, verbose=10)(
            delayed(_run_single_abm)(params) for params in param_list)
        results = stack_results(results)       # (S, T)

        with open(f'{name}/results_{fit_name}{synthetic}.pickle', 'wb') as f:
            pickle.dump(results, f, pickle.HIGHEST_PROTOCOL)

    # the stored results are daily values of the model population
    plot_results(to_weekly(results, scale), real_data_dict,
                 synthetic=on_synthetic_data)


if __name__ == "__main__":

    set_fontsize()

    if not os.path.exists(name):
        os.makedirs(name)
    create_train_data(
        filename=f'{name}/validation_data_{name}.pickle', number_samples=100)
    create_train_data(
        filename=f'{name}/trainings_data1_{name}.pickle', number_samples=1000)
    run_training(num_training_files=1)
    run_inference(num_samples=100, on_synthetic_data=True)
