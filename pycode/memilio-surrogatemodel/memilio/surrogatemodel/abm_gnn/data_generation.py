#############################################################################
# Copyright (C) 2020-2026 MEmilio
#
# Authors: Henrik Zunker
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
"""
Data generation for the ABM GNN surrogate.

``simulate`` runs the C++ generator ``abm_surrogate_data_generation_example``
(cpp/examples/abm_surrogate_data_generation.cpp) for ranges of scenarios and
replicates. ``build`` converts the raw CSV runs into one graph sample per run
with node histories, static node features, origin-destination edges, scenario
features, intervention schedules and log1p-transformed regional targets.
Optionally, all replicates of a scenario are aggregated into mean and quantile
targets.
"""

import argparse
import csv
import pickle
import subprocess
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd

STATES = ["S", "E", "I_NS", "I_Sy", "I_Sev", "I_Crit", "R", "D"]
NUM_AGE_GROUPS = 4
EDGE_PURPOSES = ["school", "shop", "social", "work"]
LOCATION_TYPES = ["Home", "School", "Work",
                  "Recreation", "BasicsShop", "Hospital", "ICU"]
# Data generated before the ABM renamed SocialEvent to Recreation.
LOCATION_ALIASES = {"SocialEvent": "Recreation"}
# Scenario features and the scales that bring them to order one.
SCENARIO_FEATURES = {"transmission_scale": 1.0, "contact_rate_work": 30.0,
                     "contact_rate_school": 30.0, "contact_rate_social": 20.0,
                     "contact_rate_shop": 30.0}
INTERVENTION_FEATURES = ["day_fraction", "lockdown_active", "social_event_closure",
                         "work_contact_scale", "school_contact_scale",
                         "shop_contact_scale", "social_contact_scale"]
REQUIRED_FILES = ["global_features.csv", "region_features.csv", "edge_features.csv",
                  "location_features.csv", "node_state.csv"]


def parse_ids(text):
    """Parse ids such as ``"0-799,900"`` into a sorted list of integers."""
    ids = set()
    for part in filter(None, (item.strip() for item in text.split(","))):
        first, _, last = part.partition("-")
        ids.update(range(int(first), int(last or first) + 1))
    return sorted(ids)


def simulate(binary, output_dir, scenarios, replicates, jobs=4, extra_args=()):
    """Run the C++ generator for all (scenario, replicate) pairs in parallel.

    Runs of the same scenario share parameters, population and the observable
    states at t0; the replicate only changes the simulation seed. Completed runs
    (marked by a ``.complete`` file) are skipped, so the call can be resumed.

    :param binary: Path to ``abm_surrogate_data_generation_example``.
    :param output_dir: Directory receiving one ``scenario_<s>_seed_<r>`` folder per run.
    :param scenarios: Iterable of scenario ids.
    :param replicates: Iterable of replicate ids (should be below 100000).
    :param jobs: Number of parallel simulations.
    :param extra_args: Additional command line options passed to the generator.
    """
    output_dir = Path(output_dir)

    def run(task):
        scenario, replicate = task
        run_dir = output_dir / f"scenario_{scenario}_seed_{replicate}"
        seed = scenario * 100000 + replicate
        command = [str(binary), "--scenario_id", scenario, "--replicate_id", replicate,
                   "--run_id", seed, "--initial_seed", 500000 + scenario,
                   "--simulation_seed", seed, "--sample_scenario",
                   "--output_dir", run_dir, *extra_args]
        subprocess.run([str(item) for item in command], check=True,
                       stdout=subprocess.DEVNULL)
        (run_dir / ".complete").touch()

    tasks = [(s, r) for s in scenarios for r in replicates
             if not (output_dir / f"scenario_{s}_seed_{r}" / ".complete").exists()]
    with ThreadPoolExecutor(jobs) as pool:
        list(pool.map(run, tasks))
    return len(tasks)


def _od_edges(path, population):
    """Directed origin-destination edges from assigned persons (home -> activity region).

    Every region pair with assignments yields an edge in both directions (a
    self loop for pairs within one region). Features: direction flags, log
    flow, flow relative to the home and activity population, age mix, purpose
    mix and a within-region flag.
    """
    flows = pd.read_csv(path)
    by_age = flows.pivot_table(index=["src_region", "dst_region"], columns="age_group",
                               values="count", aggfunc="sum", fill_value=0)
    by_age = by_age.reindex(columns=range(NUM_AGE_GROUPS), fill_value=0)
    by_purpose = flows.pivot_table(index=["src_region", "dst_region"], columns="purpose",
                                   values="count", aggfunc="sum", fill_value=0)
    by_purpose = by_purpose.reindex(
        index=by_age.index, columns=EDGE_PURPOSES, fill_value=0)
    src = by_age.index.get_level_values(0).to_numpy()
    dst = by_age.index.get_level_values(1).to_numpy()
    age = by_age.to_numpy(np.float32)
    total = age.sum(axis=1)
    region_population = population.sum(axis=1).astype(np.float64)
    pair_features = np.column_stack([
        np.log1p(total.astype(np.float64)),
        total / np.maximum(region_population[src], 1.0),
        total / np.maximum(region_population[dst], 1.0)]).astype(np.float32)
    mix = np.concatenate([age / total[:, None],
                          by_purpose.to_numpy(np.float32) / total[:, None]], axis=1)

    within = src == dst
    pair = np.repeat(np.arange(len(src)), np.where(within, 1, 2))
    reverse = np.r_[False, pair[1:] == pair[:-1]]
    direction = np.column_stack([~reverse, reverse | within[pair]])
    edge_index = np.stack([np.where(reverse, dst[pair], src[pair]),
                           np.where(reverse, src[pair], dst[pair])]).astype(np.int64)
    edge_attr = np.concatenate([direction, pair_features[pair], mix[pair],
                                within[pair, None]], axis=1).astype(np.float32)
    return edge_index, edge_attr


def read_run(run_dir, input_days, target_start_day, target_horizon):
    """Convert one generated run into the arrays of one graph sample."""
    run_dir = Path(run_dir)
    with open(run_dir / "global_features.csv", newline="") as file:
        glob = next(csv.DictReader(file))
    num_regions = int(glob["num_regions"])

    nodes = pd.read_csv(run_dir / "node_state.csv")
    nodes = nodes[nodes["aggregation"] == "home"]
    counts = np.zeros((nodes["day"].max() + 1, num_regions, NUM_AGE_GROUPS, len(STATES)),
                      dtype=np.float32)
    counts[nodes["day"], nodes["region"], nodes["age_group"],
           nodes["infection_state"].map(STATES.index)] = nodes["count"]
    if counts.shape[0] < max(input_days, target_start_day + target_horizon):
        raise ValueError(f"{run_dir} has too few simulated days.")
    history = np.log1p(counts[:input_days].reshape(
        input_days, num_regions, -1).transpose(1, 0, 2))
    # Persistence of the last observed day, the base of the residual targets.
    base_log = np.log1p(np.expm1(np.clip(history[:, -1], 0.0, None)).reshape(
        num_regions, NUM_AGE_GROUPS, len(STATES)).sum(axis=1))
    population = counts[0].sum(axis=2)

    regions = pd.read_csv(
        run_dir / "region_features.csv").sort_values("region")
    region_population = regions["population"].to_numpy(np.float64)
    ages = regions[[f"age_group_{a}" for a in range(NUM_AGE_GROUPS)]].to_numpy(
        np.float64)
    locations = pd.read_csv(run_dir / "location_features.csv")
    locations = locations[locations["day"] == 0].replace(
        {"location_type": LOCATION_ALIASES})
    locations = locations[locations["location_type"].isin(LOCATION_TYPES)]
    location_static = np.zeros(
        (num_regions, len(LOCATION_TYPES), 2), dtype=np.float32)
    location_static[locations["region"], locations["location_type"].map(LOCATION_TYPES.index)] = \
        locations[["num_locations", "capacity"]].to_numpy(np.float32)
    static = np.concatenate([
        np.log1p(regions[["population", "households"]].to_numpy(np.float32)),
        (region_population / region_population.sum())[:, None],
        ages / np.where(region_population > 0,
                        region_population, np.inf)[:, None],
        np.log1p(location_static.reshape(num_regions, -1))], axis=1).astype(np.float32)

    num_days = max(1.0, float(glob["num_days"]))
    days = np.arange(target_start_day, target_start_day + target_horizon)
    lockdown = (days >= int(float(glob["lockdown_day"]))).astype(np.float64)
    closure = lockdown * float(glob["lockdown_strength"])
    ones = np.ones_like(closure)
    edge_index, edge_attr = _od_edges(
        run_dir / "edge_features.csv", population)
    return {
        "node_history": history.astype(np.float32),
        "node_static": static,
        "targets": np.log1p(counts[target_start_day:target_start_day + target_horizon].sum(axis=2)),
        "residual_base_log": base_log.astype(np.float32),
        "interventions": np.stack([days / num_days, lockdown, closure, ones, ones, ones,
                                   1.0 - closure], axis=1).astype(np.float32),
        "scenario_features": np.asarray([float(glob[name]) / scale for name, scale
                                         in SCENARIO_FEATURES.items()], dtype=np.float32),
        "edge_index": edge_index, "edge_attr": edge_attr,
        "metadata": {"run_dir": str(run_dir), **{key: int(float(glob[key])) for key in
                                                 ("run_id", "scenario_id", "replicate_id")}},
    }


def _split_indices(scenario_ids, validation, calibration, test):
    splits = {"train": [], "validation": [], "calibration": [], "test": []}
    lookup = {**{s: "validation" for s in validation},
              **{s: "calibration" for s in calibration}, **{s: "test" for s in test}}
    for index, scenario in enumerate(scenario_ids):
        splits[lookup.get(int(scenario), "train")].append(index)
    return splits


def build_dataset(data_dirs, input_days, target_start_day, target_horizon,
                  validation=(), calibration=(), test=(), workers=8):
    """Read all complete runs below ``data_dirs`` into one dataset dictionary.

    :param data_dirs: Directories containing ``scenario_<s>_seed_<r>`` run folders.
    :param input_days: Number of observed days (0 .. input_days - 1) per sample.
    :param target_start_day: First forecast day.
    :param target_horizon: Number of forecast days.
    :param validation: Scenario ids of the validation split (all others are training).
    :param calibration: Scenario ids of the calibration split.
    :param test: Scenario ids of the test split.
    :param workers: Number of processes reading runs in parallel.
    :returns: Dictionary with stacked arrays, per-sample edge lists, metadata and split indices.
    """
    run_dirs = sorted(path for root in data_dirs for path in Path(root).iterdir()
                      if all((path / name).exists() for name in REQUIRED_FILES))
    if not run_dirs:
        raise FileNotFoundError(f"No complete runs found in {data_dirs}.")
    reader = partial(read_run, input_days=input_days, target_start_day=target_start_day,
                     target_horizon=target_horizon)
    with ProcessPoolExecutor(workers) as pool:
        runs = list(pool.map(reader, run_dirs, chunksize=16))
    if len({run["node_history"].shape for run in runs}) != 1:
        raise ValueError("All runs must have the same number of regions.")
    metadata = [run["metadata"] for run in runs]
    dataset = {key: np.stack([run[key] for run in runs]) for key in
               ("node_history", "node_static", "targets", "residual_base_log",
                "interventions", "scenario_features")}
    dataset.update({
        "edge_index": [run["edge_index"] for run in runs],
        "edge_attr": [run["edge_attr"] for run in runs],
        "sample_metadata": metadata,
        "split_indices": _split_indices([m["scenario_id"] for m in metadata],
                                        validation, calibration, test),
        "input_days": input_days, "target_start_day": target_start_day,
        "target_horizon": target_horizon, "transform_counts": True,
        "target_feature_names": [f"total_{state}" for state in STATES],
        "scenario_feature_names": list(SCENARIO_FEATURES),
        "intervention_feature_names": INTERVENTION_FEATURES,
    })
    return dataset


def aggregate_replicates(dataset, quantiles=(0.1, 0.5, 0.9), min_replicates=2):
    """Aggregate all replicates of a scenario into one sample with mean and quantile targets.

    Inputs (history, static features, edges, scenario, interventions) are taken
    from the first replicate; they are identical for all replicates at t0.
    The returned dataset stores ``target_mean``, ``target_quantiles`` and the
    median as ``targets``, all in log1p space.
    """
    scenario_ids = np.asarray([m["scenario_id"]
                              for m in dataset["sample_metadata"]])
    groups = [np.flatnonzero(scenario_ids == s)
              for s in np.unique(scenario_ids)]
    groups = [g for g in groups if len(g) >= min_replicates]
    first = [int(g[0]) for g in groups]
    mean_counts, quantile_counts, base_log = [], [], []
    for indices in groups:
        counts = np.expm1(np.clip(dataset["targets"][indices], 0.0, None)).astype(
            np.float64)
        mean_counts.append(counts.mean(axis=0))
        quantile_counts.append(np.quantile(counts, quantiles, axis=0))
        base = np.expm1(
            np.clip(dataset["residual_base_log"][indices], 0.0, None))
        base_log.append(np.log1p(base.astype(np.float64).mean(axis=0)))
    target_quantiles = np.log1p(np.stack(quantile_counts).astype(np.float32))
    split_of = {i: split for split, indices in dataset["split_indices"].items()
                for i in indices}
    metadata = [{"scenario_id": int(scenario_ids[g[0]]), "run_id": dataset["sample_metadata"][g[0]]["run_id"],
                 "replicate_id": -1, "num_replicates": len(g)} for g in groups]
    result = {key: value for key, value in dataset.items()
              if not isinstance(value, (np.ndarray, list)) or key.endswith("_names")}
    result.update({key: dataset[key][first] for key in
                   ("node_history", "node_static", "interventions", "scenario_features")})
    result.update({
        "edge_index": [dataset["edge_index"][i] for i in first],
        "edge_attr": [dataset["edge_attr"][i] for i in first],
        "residual_base_log": np.stack(base_log).astype(np.float32),
        "target_mean": np.log1p(np.stack(mean_counts).astype(np.float32)),
        "target_quantiles": target_quantiles,
        "targets": target_quantiles[:, int(np.argmin(np.abs(np.asarray(quantiles) - 0.5)))],
        "quantile_levels": list(quantiles),
        "sample_metadata": metadata,
        "split_indices": {split: [k for k, i in enumerate(first) if split_of[i] == split]
                          for split in dataset["split_indices"]},
    })
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    sim = commands.add_parser(
        "simulate", help="Run the C++ generator for many scenarios.")
    sim.add_argument("--binary", required=True,
                     help="Path to abm_surrogate_data_generation_example.")
    sim.add_argument("--output_dir", required=True)
    sim.add_argument("--scenarios", required=True, help="e.g. 0-999")
    sim.add_argument("--replicates", default="1-20", help="e.g. 1-20")
    sim.add_argument("--jobs", type=int, default=4)
    sim.add_argument("extra_args", nargs=argparse.REMAINDER,
                     help="Options after '--' are passed to the generator.")
    build = commands.add_parser(
        "build", help="Convert raw runs into a training dataset.")
    build.add_argument("--data_dir", action="append", required=True)
    build.add_argument("--output_file", required=True)
    build.add_argument("--input_days", type=int, default=5)
    build.add_argument("--target_start_day", type=int, default=5)
    build.add_argument("--target_horizon", type=int, default=60)
    build.add_argument("--validation_scenarios", default="800-899")
    build.add_argument("--calibration_scenarios", default="900-999")
    build.add_argument("--test_scenarios", default="")
    build.add_argument("--aggregate_output_file", default="",
                       help="Also write the replicate aggregate (mean and quantile targets).")
    build.add_argument("--min_replicates", type=int, default=20)
    build.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()

    if args.command == "simulate":
        extra = [a for a in args.extra_args if a != "--"]
        count = simulate(args.binary, args.output_dir, parse_ids(args.scenarios),
                         parse_ids(args.replicates), args.jobs, extra)
        print(f"Simulated {count} runs into {args.output_dir}")
        return
    dataset = build_dataset(args.data_dir, args.input_days, args.target_start_day,
                            args.target_horizon, parse_ids(
                                args.validation_scenarios),
                            parse_ids(args.calibration_scenarios), parse_ids(
                                args.test_scenarios),
                            args.workers)
    outputs = [(args.output_file, dataset)]
    if args.aggregate_output_file:
        outputs.append((args.aggregate_output_file,
                        aggregate_replicates(dataset, min_replicates=args.min_replicates)))
    for path, data in outputs:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        with open(path, "wb") as file:
            pickle.dump(data, file, protocol=pickle.HIGHEST_PROTOCOL)
        sizes = {split: len(indices)
                 for split, indices in data["split_indices"].items()}
        print(
            f"Wrote {path}: targets {data['targets'].shape}, splits {sizes}")


if __name__ == "__main__":
    main()
