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
Training and evaluation of the ABM GNN surrogate.

Subcommands:
  train       train a point (count WAPE) or quantile (p10/p50/p90) model
  evaluate    evaluate a trained run directory on a split, optionally save predictions
  references  persistence, replicate-mean (leave-one-out) and split-half noise references
  calibrate   split-conformal (CQR) calibration of saved quantile predictions

All metrics are computed on counts (expm1 of the log1p values) of arrays
shaped [samples, days, regions, (quantiles,) states]: ``wape`` over all
states, ``active_wape`` over E and all infected states, ``national_wape`` of
the sums over all regions.
"""

import argparse
import csv
import json
import math
import pickle
import random
from pathlib import Path

import numpy as np
import torch
from torch_geometric.data import Data
from torch_geometric.loader import DataLoader

from memilio.surrogatemodel.abm_gnn.network_architectures import (
    SPATIAL_ENCODERS, AbmGNN, monotone_quantiles)

QUANTILE_LEVELS = (0.1, 0.5, 0.9)
ACTIVE_STATES = slice(1, 6)  # E, I_NS, I_Sy, I_Sev, I_Crit
MODEL_KEYS = ("hidden_channels", "num_layers", "decoder", "spatial_encoder", "dropout",
              "attention_heads")


def load_dataset(path):
    with open(path, "rb") as file:
        return pickle.load(file)


class GraphDataset(torch.utils.data.Dataset):
    """One PyG graph per sample of a split of a dataset from ``data_generation.py``."""

    def __init__(self, data, split, target_key="targets"):
        self.data, self.target_key = data, target_key
        self.indices = np.asarray(data["split_indices"][split], dtype=np.int64)
        _, self.num_nodes, self.input_days, self.history_dim = data["node_history"].shape
        self.horizon = int(data["target_horizon"])
        self.num_outputs = int(data[target_key].shape[-1])

    def __len__(self):
        return len(self.indices)

    def __getitem__(self, item):
        i, data = int(self.indices[item]), self.data
        metadata = data["sample_metadata"][i]
        target = torch.as_tensor(
            data[self.target_key][i]).transpose(0, 1)  # nodes first
        base = torch.as_tensor(data["residual_base_log"][i])[
            :, None].expand_as(target)
        return Data(node_history=torch.as_tensor(data["node_history"][i]),
                    node_static=torch.as_tensor(data["node_static"][i]),
                    edge_index=torch.as_tensor(
                        data["edge_index"][i], dtype=torch.long),
                    edge_attr=torch.as_tensor(data["edge_attr"][i]),
                    scenario_features=torch.as_tensor(
                        data["scenario_features"][i]).reshape(1, -1),
                    intervention=torch.as_tensor(data["interventions"][i]),
                    y_abs=target.reshape(self.num_nodes, -1),
                    base_log=base.reshape(self.num_nodes, -1),
                    num_nodes=self.num_nodes)

    def target(self):
        return torch.as_tensor(self.data[self.target_key][self.indices])

    def ids(self, key):
        return np.asarray([self.data["sample_metadata"][i].get(key, -1) for i in self.indices])


def to_counts(log_values):
    return torch.expm1(torch.as_tensor(log_values).clamp_min(0.0))


def point_metrics(prediction, target):
    """WAPE metrics of count tensors shaped [..., regions, states]."""
    error = (prediction - target).abs()
    axes = tuple(range(error.dim() - 1))
    state_error, state_total = error.sum(axes), target.sum(axes)
    total = target.sum().clamp_min(1e-8)
    return {"wape": float(error.sum() / total),
            "active_wape": float(state_error[ACTIVE_STATES].sum()
                                 / state_total[ACTIVE_STATES].sum().clamp_min(1e-8)),
            "national_wape": float((prediction.sum(-2) - target.sum(-2)).abs().sum() / total),
            "state_wape": (state_error / state_total.clamp_min(1e-8)).tolist()}


def quantile_metrics(quantiles, target, alpha=0.2):
    """Metrics of count tensors: quantiles [..., 3, states] (p10, p50, p90), target [..., states]."""
    lower, median, upper = quantiles.unbind(-2)
    error = target.unsqueeze(-2) - quantiles
    levels = torch.tensor(
        QUANTILE_LEVELS, dtype=error.dtype).reshape(-1, 1)
    pinball = torch.maximum(levels * error, (levels - 1.0) * error)
    axes = tuple(range(target.dim() - 1))
    score = (upper - lower) + 2.0 / alpha * ((lower - target).clamp_min(0.0)
                                             + (target - upper).clamp_min(0.0))
    return {**{f"median_{key}": value for key, value in point_metrics(median, target).items()},
            "normalized_pinball": float((pinball.sum(axes) / target.sum(axes).clamp_min(1.0)).mean()),
            "coverage_p10_p90": float(((target >= lower) & (target <= upper)).float().mean()),
            "mean_interval_width": float((upper - lower).mean()),
            "normalized_interval_score": float(score.mean() / target.mean().clamp_min(1e-8))}


def metrics(prediction_log, target_log, task):
    counts = (to_counts(prediction_log), to_counts(target_log))
    return point_metrics(*counts) if task == "point" else quantile_metrics(*counts)


def objective(raw, batch, args, horizon, num_outputs, state_scale=None):
    """Point task: count WAPE (+ optional active and national WAPE terms).
    Quantile task: pinball loss normalized by training state means + weighted median WAPE."""
    target = to_counts(batch.y_abs)
    if args.task == "quantile":
        quantiles = to_counts(monotone_quantiles(
            raw, batch.base_log, horizon, num_outputs))
        target = target.reshape(-1, horizon, num_outputs)
        error = target.unsqueeze(-2) - quantiles
        levels = torch.tensor(
            QUANTILE_LEVELS, device=raw.device).reshape(-1, 1)
        pinball = torch.maximum(
            levels * error, (levels - 1.0) * error).sum((0, 1))
        cells = target.numel() // num_outputs
        median_wape = (
            quantiles[:, :, 1] - target).abs().sum() / (state_scale.sum() * cells)
        return (pinball / (state_scale * cells)).mean() + args.median_wape_weight * median_wape

    prediction = to_counts(raw + batch.base_log)
    error = (prediction - target).abs()
    loss = error.sum() / target.sum().clamp_min(1e-8)
    if args.active_loss_weight > 0:
        active = target.reshape(-1, num_outputs)[:, ACTIVE_STATES]
        loss = loss + args.active_loss_weight * error.reshape(-1, num_outputs)[:, ACTIVE_STATES].sum() \
            / active.sum().clamp_min(1.0)
    if args.national_loss_weight > 0:
        national = torch.zeros(batch.num_graphs, 2,
                               prediction.shape[1], device=raw.device)
        national.index_add_(0, batch.batch, torch.stack(
            [prediction, target], dim=1))
        loss = loss + args.national_loss_weight * (national[:, 0] - national[:, 1]).abs().sum() \
            / national[:, 1].sum().clamp_min(1e-8)
    return loss


def build_model(config, dataset):
    data = dataset.data
    return AbmGNN(dataset.history_dim, data["node_static"].shape[-1], dataset.input_days,
                  data["edge_attr"][0].shape[1], data["scenario_features"].shape[1],
                  data["interventions"].shape[2], dataset.horizon,
                  dataset.num_outputs *
                  (3 if config["task"] == "quantile" else 1),
                  **{key: config[key] for key in MODEL_KEYS})


@torch.no_grad()
def predict(model, dataset, device, task, batch_size=16):
    """Log1p predictions [samples, days, regions, (3,) states] for all samples of a split."""
    model.eval()
    outputs = []
    for batch in DataLoader(dataset, batch_size=batch_size):
        batch = batch.to(device)
        raw = model(batch)
        outputs.append((raw + batch.base_log if task == "point" else monotone_quantiles(
            raw, batch.base_log, dataset.horizon, dataset.num_outputs)).cpu())
    shape = (-1, dataset.num_nodes, dataset.horizon) + \
        ((3,) if task == "quantile" else ()) + (dataset.num_outputs,)
    return torch.cat(outputs).reshape(shape).transpose(1, 2)


def evaluate_split(model, data, split, config, device, output_dir=None):
    """Metrics of one split; writes ``<split>_predictions.npz`` if ``output_dir`` is given."""
    dataset = GraphDataset(data, split, config["target_key"])
    prediction = predict(model, dataset, device, config["task"])
    result = metrics(prediction, dataset.target(), config["task"])
    if output_dir is not None:
        np.savez_compressed(Path(output_dir) / f"{split}_predictions.npz", prediction=prediction.numpy(),
                            target=dataset.target().numpy(), sample_index=dataset.indices,
                            scenario_id=dataset.ids("scenario_id"),
                            replicate_id=dataset.ids("replicate_id"),
                            quantile_levels=np.asarray(
                                QUANTILE_LEVELS if config["task"] == "quantile" else []),
                            transform_counts=np.asarray(True),
                            label_names=np.asarray(data["target_feature_names"]))
    return result


def train(args):
    """Train with AdamW, early stopping on the validation split and gradient accumulation."""
    random.seed(args.seed)
    np.random.seed(args.seed)
    torch.manual_seed(args.seed)
    torch.cuda.manual_seed_all(args.seed)
    torch.backends.cudnn.deterministic, torch.backends.cudnn.benchmark = True, False
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    device = torch.device(args.device if args.device != "auto" else
                          ("cuda" if torch.cuda.is_available() else "cpu"))
    data = load_dataset(args.dataset_file)
    train_set = GraphDataset(data, "train", args.target_key)
    validation_set = GraphDataset(data, "validation", args.target_key)
    model = build_model(vars(args), train_set).to(device)
    state_scale = None
    if args.task == "quantile":  # mean count per state and cell of the training targets
        counts = to_counts(train_set.target().double())
        state_scale = (counts.sum(tuple(range(counts.dim() - 1))).clamp_min(1.0)
                       / (counts.numel() // train_set.num_outputs)).float().to(device)
        del counts
    optimizer = torch.optim.AdamW(model.parameters(), lr=args.learning_rate,
                                  weight_decay=args.weight_decay)
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
        optimizer, factor=0.5, patience=max(3, args.early_stopping_patience // 4))
    loader = DataLoader(train_set, batch_size=args.batch_size, shuffle=True)
    selection = "wape" if args.task == "point" else "normalized_pinball"
    best, best_epoch, history = math.inf, 0, []

    for epoch in range(1, args.epochs + 1):
        model.train()
        optimizer.zero_grad(set_to_none=True)
        losses = []
        for step, batch in enumerate(loader, start=1):
            batch = batch.to(device)
            loss = objective(model(batch), batch, args, train_set.horizon, train_set.num_outputs,
                             state_scale)
            group_start = (step - 1) // args.grad_accum_steps * \
                args.grad_accum_steps
            (loss / min(args.grad_accum_steps, len(loader) - group_start)).backward()
            if step % args.grad_accum_steps == 0 or step == len(loader):
                if args.grad_clip > 0:
                    torch.nn.utils.clip_grad_norm_(
                        model.parameters(), args.grad_clip)
                optimizer.step()
                optimizer.zero_grad(set_to_none=True)
            losses.append(loss.item())
        validation = metrics(predict(model, validation_set, device, args.task),
                             validation_set.target(), args.task)
        scheduler.step(validation[selection])
        history.append({"epoch": epoch, "train_loss": float(np.mean(losses)),
                        "learning_rate": optimizer.param_groups[0]["lr"],
                        **{f"validation_{key}": value for key, value in validation.items()
                           if not isinstance(value, list)}})
        print(f"epoch={epoch:04d} train_loss={history[-1]['train_loss']:.5g} "
              f"validation_{selection}={validation[selection]:.5g}", flush=True)
        if validation[selection] < best - 1e-5:
            best, best_epoch = validation[selection], epoch
            torch.save(model.state_dict(), output_dir / "best_model.pt")
        elif epoch - best_epoch >= args.early_stopping_patience:
            break

    with open(output_dir / "training_history.csv", "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(history[0]))
        writer.writeheader()
        writer.writerows(history)
    model.load_state_dict(torch.load(output_dir / "best_model.pt", map_location=device,
                                     weights_only=True))
    config = {key: str(value) if isinstance(value, Path) else value
              for key, value in vars(args).items() if key != "func"}
    summary = {"config": config, "best_epoch": best_epoch, "num_train_samples": len(train_set),
               "num_parameters": sum(p.numel() for p in model.parameters()),
               "state_scale": None if state_scale is None else state_scale.tolist(),
               "split_metrics": {split: evaluate_split(model, data, split, config, device,
                                                       output_dir if args.save_predictions else None)
                                 for split in args.evaluate_splits.split(",")}}
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary["split_metrics"], indent=2))


def evaluate(args):
    """Evaluate ``best_model.pt`` of a run directory with the configuration in its ``summary.json``."""
    run_dir = Path(args.run_dir)
    config = json.loads((run_dir / "summary.json").read_text())["config"]
    data = load_dataset(args.dataset_file or config["dataset_file"])
    device = torch.device(args.device if args.device != "auto" else
                          ("cuda" if torch.cuda.is_available() else "cpu"))
    model = build_model(config, GraphDataset(
        data, args.split, config["target_key"])).to(device)
    model.load_state_dict(torch.load(run_dir / "best_model.pt", map_location=device,
                                     weights_only=True))
    if args.output_dir:
        Path(args.output_dir).mkdir(parents=True, exist_ok=True)
    result = evaluate_split(model, data, args.split,
                            config, device, args.output_dir or None)
    print(json.dumps(result, indent=2))


def references(args):
    """Naive and stochastic reference levels of a dataset split (no model involved).

    persistence:              last observed day for all forecast days
    replicate_mean_loo:       mean of the other replicates of the same scenario
                              (an ideal point forecast of one stochastic run is about this good)
    split_half_noise_of_mean: noise of a replicate mean, estimated from two half means
                              (lower bound for forecasting the mean over all replicates)
    """
    data = load_dataset(args.dataset_file)
    indices = np.asarray(data["split_indices"][args.split])
    target = to_counts(torch.as_tensor(
        data[args.target_key][indices]).double())
    base = to_counts(torch.as_tensor(
        data["residual_base_log"][indices]).double())
    result = {"persistence": point_metrics(
        base[:, None].expand_as(target), target)}
    scenario = np.asarray([data["sample_metadata"][i]["scenario_id"]
                          for i in indices])
    replicate = np.asarray(
        [data["sample_metadata"][i].get("replicate_id", -1) for i in indices])
    groups = [np.flatnonzero(scenario == s) for s in np.unique(scenario)]
    if min(len(group) for group in groups) > 1:
        loo, first, second = torch.empty_like(target), [], []
        for group in groups:
            loo[group] = (target[group].sum(0) -
                          target[group]) / (len(group) - 1)
            group = group[np.argsort(replicate[group])]
            first.append(target[group[:len(group) // 2]].mean(0))
            second.append(target[group[len(group) // 2:]].mean(0))
        first, second = torch.stack(first), torch.stack(second)
        result["replicate_mean_loo"] = point_metrics(loo, target)
        result["split_half_noise_of_mean"] = point_metrics(
            first, (first + second) / 2)
    print(json.dumps(result, indent=2))


def calibrate(args):
    """Split-conformal quantile regression (CQR): widen or narrow the p10-p90 interval per state
    by the finite-sample (1 - alpha) quantile of the conformity scores on the calibration split."""
    def load(path):
        with np.load(path) as archive:
            values = [torch.as_tensor(archive[key]).double()
                      for key in ("prediction", "target")]
            transform = bool(archive["transform_counts"]
                             ) if "transform_counts" in archive else True
            labels = [str(label) for label in archive["label_names"]]
        return [to_counts(v) if transform else v for v in values] + [labels]

    prediction, target, labels = load(args.calibration_predictions)
    scores = torch.maximum(
        prediction[..., 0, :] - target, target - prediction[..., 2, :])
    scores = scores.reshape(-1, scores.shape[-1])
    rank = min(scores.shape[0], max(1, math.ceil(
        (scores.shape[0] + 1) * (1.0 - args.alpha))))
    corrections = scores.kthvalue(rank, dim=0).values
    prediction, target, _ = load(args.evaluation_predictions)
    calibrated = prediction.clone()
    calibrated[..., 0, :] = torch.minimum(prediction[..., 0, :] - corrections,
                                          prediction[..., 1, :]).clamp_min(0.0)
    calibrated[..., 2, :] = torch.maximum(prediction[..., 2, :] + corrections,
                                          prediction[..., 1, :])
    print(json.dumps({"alpha": args.alpha, "corrections": dict(zip(labels, corrections.tolist())),
                      "raw": quantile_metrics(prediction, target, args.alpha),
                      "calibrated": quantile_metrics(calibrated, target, args.alpha)}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    tr = commands.add_parser("train", help="Train a model.")
    tr.set_defaults(func=train)
    tr.add_argument("--dataset_file", required=True)
    tr.add_argument("--output_dir", required=True)
    tr.add_argument("--target_key", default="targets",
                    help="targets, or target_mean for replicate aggregates.")
    tr.add_argument("--task", choices=["point", "quantile"], default="point")
    tr.add_argument("--decoder", choices=["horizon_transformer", "mlp"],
                    default="horizon_transformer")
    tr.add_argument("--spatial_encoder",
                    choices=SPATIAL_ENCODERS, default="nnconv")
    tr.add_argument("--hidden_channels", type=int, default=128)
    tr.add_argument("--num_layers", type=int, default=2)
    tr.add_argument("--attention_heads", type=int, default=4)
    tr.add_argument("--dropout", type=float, default=0.05)
    tr.add_argument("--batch_size", type=int, default=1)
    tr.add_argument("--grad_accum_steps", type=int, default=8)
    tr.add_argument("--epochs", type=int, default=120)
    tr.add_argument("--early_stopping_patience", type=int, default=10)
    tr.add_argument("--learning_rate", type=float, default=1e-3)
    tr.add_argument("--weight_decay", type=float, default=1e-4)
    tr.add_argument("--grad_clip", type=float, default=1.0)
    tr.add_argument("--median_wape_weight", type=float, default=0.25)
    tr.add_argument("--active_loss_weight", type=float, default=0.0)
    tr.add_argument("--national_loss_weight", type=float, default=0.0)
    tr.add_argument("--seed", type=int, default=1)
    tr.add_argument("--device", default="auto")
    tr.add_argument("--evaluate_splits", default="validation",
                    help="Comma separated splits evaluated with the best model.")
    tr.add_argument("--save_predictions", action="store_true")
    ev = commands.add_parser("evaluate", help="Evaluate a trained run.")
    ev.set_defaults(func=evaluate)
    ev.add_argument("--run_dir", required=True)
    ev.add_argument("--dataset_file", default="",
                    help="Defaults to the training dataset.")
    ev.add_argument("--split", default="validation")
    ev.add_argument("--output_dir", default="",
                    help="Write <split>_predictions.npz here.")
    ev.add_argument("--device", default="auto")
    ref = commands.add_parser(
        "references", help="Reference levels without a model.")
    ref.set_defaults(func=references)
    ref.add_argument("--dataset_file", required=True)
    ref.add_argument("--target_key", default="targets")
    ref.add_argument("--split", default="validation")
    cal = commands.add_parser(
        "calibrate", help="CQR calibration of quantile predictions.")
    cal.set_defaults(func=calibrate)
    cal.add_argument("--calibration_predictions", required=True)
    cal.add_argument("--evaluation_predictions", required=True)
    cal.add_argument("--alpha", type=float, default=0.2)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
