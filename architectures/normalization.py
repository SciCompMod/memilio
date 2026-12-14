"""
Loading of the GNN data and component-wise z-score normalization.

Inputs  X: [N, 400, 354]
    Features 0..239   = 5 days x 48 (SECIR compartments x age groups)
                        -> normalized per feature, statistics over samples and 400 counties
    Features 240..353 = contact matrices (108), damping days (3), damping coefficients (3)
                        -> left unchanged
Labels  Y: [N, 30, 400, 48]
    -> normalized per component (day, channel) = 30*48, statistics over samples and 400 counties

The data in the pickle file is already log1p-transformed; only the z-score is applied
here (no additional log1p).
Mean and std are estimated exclusively from the training set.
"""

# import os
# import pickle

# import torch

# N_SECIR_FEATURES = 5 * 48  # 240


# # ----------------------------------------------------------------------------
# # Data loading (original loading code, wrapped in a function)
# # ----------------------------------------------------------------------------
# def load_data(path_dataset):
#     with open(path_dataset, "rb") as f:
#         counties = pickle.load(f)

#     # SECIR: [N, 5, 400, 48] -> [N, 400, 240]
#     inputs = torch.tensor(counties["inputs"], dtype=torch.float32)
#     n_samples, n_days_in, n_counties, n_ch = inputs.shape
#     inputs = inputs.permute(0, 2, 1, 3).reshape(n_samples, n_counties, n_days_in * n_ch)

#     # Contact matrices: [N, 3, 6, 6] -> [N, 400, 108]
#     contact = torch.tensor(counties["contact_matrix"], dtype=torch.float32)
#     contact = contact.reshape(n_samples, 1, -1).expand(-1, n_counties, -1)

#     # Damping days: [N, 3] -> [N, 400, 3]
#     days = torch.tensor(counties["damping_day"], dtype=torch.float32)
#     days = days.unsqueeze(1).expand(-1, n_counties, -1)

#     # Damping coefficients: [N, 3, 6, 6] -> [N, 3] -> [N, 400, 3]
#     coeff = torch.tensor(counties["damping_coeff"], dtype=torch.float32)
#     assert torch.all(coeff == coeff[:, :, :1, :1]), \
#         "Damping matrices contain different values!"
#     coeff = coeff[:, :, 0, 0].unsqueeze(1).expand(-1, n_counties, -1)

#     X = torch.cat([inputs, contact, days, coeff], dim=-1)          # [N, 400, 354]
#     Y = torch.tensor(counties["labels"], dtype=torch.float32)       # [N, 30, 400, 48]
#     return X, Y


# # ----------------------------------------------------------------------------
# # Normalization
# # ----------------------------------------------------------------------------
# def fit_normalizer(X_train, Y_train, n_norm_features=N_SECIR_FEATURES, eps=1e-8):
#     """Estimates mean/std from the training set.

#     X_train: [N, C, F]      -> statistics per feature (first n_norm_features), over dims (0, 1)
#     Y_train: [N, T, C, K]   -> statistics per (day, channel), over dims (0, 2)
#     The data is already log1p-transformed; no additional log1p is applied.
#     """
#     x = X_train[..., :n_norm_features].double()
#     y = Y_train.double()

#     x_mean = x.mean(dim=(0, 1), keepdim=True)          # [1, 1, 240]
#     x_std = x.std(dim=(0, 1), keepdim=True)            # [1, 1, 240]
#     y_mean = y.mean(dim=(0, 2), keepdim=True)          # [1, 30, 1, 48]
#     y_std = y.std(dim=(0, 2), keepdim=True)            # [1, 30, 1, 48]

#     # Avoid dividing by ~0 for constant components (e.g. Dead = 0 everywhere)
#     x_std = torch.where(x_std < eps, torch.ones_like(x_std), x_std)
#     y_std = torch.where(y_std < eps, torch.ones_like(y_std), y_std)

#     return {
#         "n_norm_features": n_norm_features,
#         "x_mean": x_mean.float(), "x_std": x_std.float(),
#         "y_mean": y_mean.float(), "y_std": y_std.float(),
#     }


# def normalize_inputs(X, stats):
#     n = stats["n_norm_features"]
#     X_norm = X.clone()
#     x = X[..., :n]
#     X_norm[..., :n] = (x - stats["x_mean"].to(X.device)) / stats["x_std"].to(X.device)
#     return X_norm


# def normalize_labels(Y, stats):
#     y = Y
#     return (y - stats["y_mean"].to(Y.device)) / stats["y_std"].to(Y.device)


# def denormalize_labels(Y_norm, stats):
#     """Only reverts the z-score -> back to the log1p space of the dataset."""
#     return Y_norm * stats["y_std"].to(Y_norm.device) + stats["y_mean"].to(Y_norm.device)


# def to_original_scale(Y_norm, stats):
#     """Reverts the z-score + expm1 -> original scale (number of individuals), e.g. for the MAPE."""
#     return torch.expm1(denormalize_labels(Y_norm, stats))


# def split_and_normalize(X, Y, train_frac=0.8, val_frac=0.1, seed=42):
#     """Random split on sample level, fit on train, apply to all splits."""
#     n = X.shape[0]
#     g = torch.Generator().manual_seed(seed)
#     idx = torch.randperm(n, generator=g)
#     n_train, n_val = int(train_frac * n), int(val_frac * n)
#     idx_train = idx[:n_train]
#     idx_val = idx[n_train:n_train + n_val]
#     idx_test = idx[n_train + n_val:]

#     stats = fit_normalizer(X[idx_train], Y[idx_train])

#     data = {}
#     for name, ids in (("train", idx_train), ("val", idx_val), ("test", idx_test)):
#         data[f"X_{name}"] = normalize_inputs(X[ids], stats)
#         data[f"Y_{name}"] = normalize_labels(Y[ids], stats)
#         data[f"idx_{name}"] = ids
#     return data, stats


"""
Loading of GNN data and component-wise z-score normalization.

Inputs X: [N, 400, 354]
    Features 0..239   = 5 days x 48 (SECIR compartments x age groups)
                        -> normalized per feature, using statistics over samples
                           and 400 counties
    Features 240..353 = contact matrices (108), damping days (3), damping coefficients (3)
                        -> left unchanged

Labels Y: [N, T, 400, 48], T in {30, 60, 90}
    -> normalized per (day, channel) = T x 48 combinations, using statistics
       over samples and 400 counties

The dataset contains labels for 90 days. To evaluate a shorter prediction
horizon, truncate Y to the first 30 or 60 days before splitting/normalizing.
No separate dataset paths are required.

The data in the pickle file is assumed to be already log1p-transformed;
only the z-score is applied here (no additional log1p).
Mean and std are estimated exclusively from the training set.
"""

import pickle

import torch

N_SECIR_FEATURES = 5 * 48  # 240

def load_data(path_dataset):
    with open(path_dataset, "rb") as f:
        counties = pickle.load(f)

    # SECIR: [N, 5, 400, 48] -> [N, 400, 240]
    inputs = torch.tensor(counties["inputs"], dtype=torch.float32)
    n_samples, n_days_in, n_counties, n_ch = inputs.shape
    inputs = inputs.permute(0, 2, 1, 3).reshape(n_samples, n_counties, n_days_in * n_ch)

    # Contact matrices: [N, 3, 6, 6] -> [N, 400, 108]
    contact = torch.tensor(counties["contact_matrix"], dtype=torch.float32)
    contact = contact.reshape(n_samples, 1, -1).expand(-1, n_counties, -1)

    # Damping days: [N, 3] -> [N, 400, 3]
    days = torch.tensor(counties["damping_day"], dtype=torch.float32)
    days = days.unsqueeze(1).expand(-1, n_counties, -1)

    # Damping coefficients: [N, 3, 6, 6] -> [N, 3] -> [N, 400, 3]
    coeff = torch.tensor(counties["damping_coeff"], dtype=torch.float32)
    assert torch.all(coeff == coeff[:, :, :1, :1]), \
        "Damping matrices contain different values!"
    coeff = coeff[:, :, 0, 0].unsqueeze(1).expand(-1, n_counties, -1)

    X = torch.cat([inputs, contact, days, coeff], dim=-1)         # [N, 400, 354]
    Y = torch.tensor(counties["labels"], dtype=torch.float32)   # [N, 90, 400, 48] in the source dataset
    return X, Y


# ----------------------------------------------------------------------------
# Normalization (works for any label horizon T)
# ----------------------------------------------------------------------------
def fit_normalizer(X_train, Y_train, n_norm_features=N_SECIR_FEATURES, eps=1e-8):
    """Estimate mean/std from training samples only.

    X_train: [N, C, F]      -> statistics per input feature over dims (0, 1)
    Y_train: [N, T, C, K]   -> statistics per (day, channel) over dims (0, 2)
    T is determined by Y_train (e.g. 30, 60, or 90).
    The data is assumed to be log1p-transformed; no additional log1p is applied.
    """
    x = X_train[..., :n_norm_features].double()
    y = Y_train.double()

    x_mean = x.mean(dim=(0, 1), keepdim=True)   # [1, 1, 240]
    x_std = x.std(dim=(0, 1), keepdim=True)     # [1, 1, 240]
    y_mean = y.mean(dim=(0, 2), keepdim=True)   # [1, T, 1, 48]
    y_std = y.std(dim=(0, 2), keepdim=True)     # [1, T, 1, 48]

    # Avoid division by nearly zero for constant features (e.g. Dead = 0 everywhere)
    x_std = torch.where(x_std < eps, torch.ones_like(x_std), x_std)
    y_std = torch.where(y_std < eps, torch.ones_like(y_std), y_std)

    return {
        "n_norm_features": n_norm_features,
        "x_mean": x_mean.float(), "x_std": x_std.float(),
        "y_mean": y_mean.float(), "y_std": y_std.float(),
    }


def normalize_inputs(X, stats):
    n = stats["n_norm_features"]
    X_norm = X.clone()
    x = X[..., :n]
    X_norm[..., :n] = (x - stats["x_mean"].to(X.device)) / stats["x_std"].to(X.device)
    return X_norm


def normalize_labels(Y, stats):
    return (Y - stats["y_mean"].to(Y.device)) / stats["y_std"].to(Y.device)


def denormalize_labels(Y_norm, stats):
    """Undo the z-score, returning labels to the dataset's log1p scale."""
    return Y_norm * stats["y_std"].to(Y_norm.device) + stats["y_mean"].to(Y_norm.device)


def to_original_scale(Y_norm, stats):
    """Undo z-score and log1p to return individual counts (e.g. for MAPE)."""
    return torch.expm1(denormalize_labels(Y_norm, stats))


def split_and_normalize(X, Y, train_frac=0.8, val_frac=0.1, seed=42):
    """Split by sample; fit on train and apply to all splits, for any horizon T."""
    n = X.shape[0]
    g = torch.Generator().manual_seed(seed)
    idx = torch.randperm(n, generator=g)
    n_train, n_val = int(train_frac * n), int(val_frac * n)
    idx_train = idx[:n_train]
    idx_val = idx[n_train:n_train + n_val]
    idx_test = idx[n_train + n_val:]

    stats = fit_normalizer(X[idx_train], Y[idx_train])

    data = {}
    for name, ids in (("train", idx_train), ("val", idx_val), ("test", idx_test)):
        data[f"X_{name}"] = normalize_inputs(X[ids], stats)
        data[f"Y_{name}"] = normalize_labels(Y[ids], stats)
        data[f"idx_{name}"] = ids
    return data, stats