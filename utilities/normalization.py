"""
Normalization of the log-transformed SECIR data (thesis, section 5.2).

The inputs X [N, T_in, N_D, n_C] and the labels Y [N, T_out, N_D, n_C] are stored
as log1p values in the dataset. Here they are standardized separately for each day
and compartment, with the mean and the standard deviation over the training samples
and all districts. Standard deviations below eps = 1e-8 are replaced by one, so that
constant features are only centered. The statistics are estimated exclusively from
the training samples and applied unchanged to the validation and test samples.
Save them together with the model weights.

This module neither loads nor splits the data. The indices come from
split_by_mobility() in utilities/data_split.py. The NPI parameters and the mobility
matrices are not normalized, so concatenate them with the inputs only after this step.

For a shorter prediction horizon, pass Y[:, :T_out] with T_out = 30 or 60.

Example (after the notebook cell that loads and splits the data):
    X = data["inputs"]   # [N, 5, 400, 48]
    Y = data["labels"]   # [N, 90, 400, 48]
    splits, stats = normalize_splits(X, Y, train_idx, val_idx, test_idx)
    X_train, Y_train = splits["X_train"], splits["Y_train"]

    # after training: predictions in the original scale (number of individuals)
    Y_pred_original = to_original_scale(Y_pred_norm, stats)
"""

import numpy as np


def _check(X, Y, indices):
    """Check the array shapes and the sample indices of the split."""
    if np.ndim(X) != 4 or np.ndim(Y) != 4:
        raise ValueError("X and Y must have the shape [N, T, N_D, n_C].")
    if len(X) != len(Y):
        raise ValueError("X and Y must contain the same number of samples.")
    for name, idx in indices.items():
        if idx.size == 0 or not np.issubdtype(idx.dtype, np.integer):
            raise ValueError(f"{name}_idx must be a non-empty array of integer indices.")
        if idx.min() < 0 or idx.max() >= len(X):
            raise ValueError(f"{name}_idx contains indices outside 0..{len(X) - 1}.")
    all_idx = np.concatenate([idx.ravel() for idx in indices.values()])
    if np.unique(all_idx).size != all_idx.size:
        raise ValueError("train_idx, val_idx and test_idx overlap.")


def _mean_std(A, train_idx, eps):
    """Mean and std per (day, compartment) over the training samples and all districts."""
    n_days, n_comp = A.shape[1], A.shape[3]
    mean = np.empty((1, n_days, 1, n_comp))
    std = np.empty((1, n_days, 1, n_comp))
    for t in range(n_days):  # day by day, so that no float64 copy of the whole array is needed
        a = np.asarray(A[train_idx, t], dtype=np.float64)  # [n_train, N_D, n_C]
        mean[0, t, 0] = a.mean(axis=(0, 1))
        std[0, t, 0] = a.std(axis=(0, 1), ddof=1)
    std[std < eps] = 1.0
    return mean.astype(np.float32), std.astype(np.float32)


def fit_normalizer(X, Y, train_idx, eps=1e-8):
    """Estimate the statistics of the inputs and the labels from the training samples only."""
    train_idx = np.asarray(train_idx)
    x_mean, x_std = _mean_std(X, train_idx, eps)
    y_mean, y_std = _mean_std(Y, train_idx, eps)
    return {"x_mean": x_mean, "x_std": x_std, "y_mean": y_mean, "y_std": y_std}


def normalize_inputs(X, stats):
    """Standardized float32 copy of inputs [n, T_in, N_D, n_C]."""
    out = np.array(X, dtype=np.float32)
    out -= stats["x_mean"]
    out /= stats["x_std"]
    return out


def normalize_labels(Y, stats):
    """Standardized float32 copy of labels [n, T_out, N_D, n_C]."""
    out = np.array(Y, dtype=np.float32)
    out -= stats["y_mean"]
    out /= stats["y_std"]
    return out


def _normalized_subset(A, idx, mean, std):
    """Select the samples idx and standardize them in place on that copy."""
    out = A[idx].astype(np.float32, copy=False)  # integer indexing already returns a copy
    out -= mean
    out /= std
    return out


def normalize_splits(X, Y, train_idx, val_idx, test_idx, eps=1e-8):
    """Fit the statistics on the training samples and normalize all three subsets.

    X: inputs [N, T_in, N_D, n_C], Y: labels [N, T_out, N_D, n_C], both log1p values.
    train_idx, val_idx, test_idx: sample indices from split_by_mobility().
    Returns (splits, stats). splits contains X_train, X_val, X_test, Y_train, Y_val
    and Y_test as float32 arrays. X and Y themselves are not changed.
    """
    indices = {"train": np.asarray(train_idx), "val": np.asarray(val_idx),
               "test": np.asarray(test_idx)}
    _check(X, Y, indices)
    stats = fit_normalizer(X, Y, indices["train"], eps)

    splits = {}
    for name, idx in indices.items():
        splits[f"X_{name}"] = _normalized_subset(X, idx, stats["x_mean"], stats["x_std"])
        splits[f"Y_{name}"] = _normalized_subset(Y, idx, stats["y_mean"], stats["y_std"])
    return splits, stats


def _stat_like(stat, ref):
    """Return a statistic as numpy array or as torch tensor on the device of ref."""
    if isinstance(ref, np.ndarray):
        return stat
    import torch  # only needed when predictions are passed as torch tensors
    return torch.as_tensor(stat, dtype=ref.dtype, device=ref.device)


def denormalize_labels(Y_norm, stats):
    """Undo the z-score and return values on the log1p scale of the dataset.

    Works for numpy arrays and torch tensors of shape [n, T_out, N_D, n_C].
    """
    return Y_norm * _stat_like(stats["y_std"], Y_norm) + _stat_like(stats["y_mean"], Y_norm)


def to_original_scale(Y_norm, stats):
    """Undo z-score and log1p and return numbers of individuals, e.g. for MAE and MAPE.

    Works for numpy arrays and torch tensors of shape [n, T_out, N_D, n_C].
    """
    Y_log = denormalize_labels(Y_norm, stats)
    return np.expm1(Y_log) if isinstance(Y_log, np.ndarray) else Y_log.expm1()
