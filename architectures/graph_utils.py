"""Common graph utilities.

IMPORTANT: W[i, j] is the commuter flow FROM county i TO county j.
All node orders in X, Y, and W must be identical.
"""

import torch


def random_walk_supports(W):
    """Return row-stochastic W and W.T (directions kept distinct).

    In an operation A @ X, row i gathers information from columns j.
    Thus A_out @ X aggregates OUT-neighbours of i, whereas
    A_in @ X aggregates IN-neighbours of i. Both are used by the models.

    Isolated rows remain zero rather than generating NaNs.
    """
    w = torch.as_tensor(W, dtype=torch.float32).detach().clone()
    if w.ndim != 2 or w.shape[0] != w.shape[1]:
        raise ValueError("W must be a square (num_nodes, num_nodes) matrix")
    if not torch.isfinite(w).all() or (w < 0).any():
        raise ValueError("W must contain only finite, nonnegative flows")

    def row_normalize(a):
        return a / a.sum(dim=1, keepdim=True).clamp_min(1e-12)

    return row_normalize(w), row_normalize(w.T.contiguous())
