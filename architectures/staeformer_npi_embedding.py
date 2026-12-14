"""Modified STAEformer from section 4.1.3 with a shared embedding for (day, rate).

The change is local to the feature embedding, equations (4.53)-(4.54).
The external interface is unchanged.
    x [B,5,N,54] = 48 SECIR states followed by d1,d2,d3,r1,r2,r3
    W [B,N,N] or [N,N] = mobility input, log1p-transformed by the notebook

Supply raw NPI parameters repeated over all five days and counties.
Call fit_npi_normalizer once with the training days and rates before training.
The six means and standard deviations are included in the model state_dict.

    Standardized pairs -> shared MLP (2 -> 16 -> 8) -> three ordered vectors
    SECIR + three vectors -> Linear(48 + 3*8, 54)
    Feature + adaptive + mobility -> 54 + 32 + 48 = 134

All Transformer blocks and the direct regression layer are unchanged.
The full planned schedule is available at forecast time.
"""

import torch
from torch import nn


class AttentionBlock(nn.Module):
    """Post-norm Transformer block with an optional attention mask."""

    def __init__(self, d_model, num_heads, feedforward_dim, dropout):
        super().__init__()
        self.attention = nn.MultiheadAttention(
            embed_dim=d_model,
            num_heads=num_heads,
            dropout=dropout,
            batch_first=True,
        )
        self.dropout_attn = nn.Dropout(dropout)
        self.norm1 = nn.LayerNorm(d_model)
        self.ff = nn.Sequential(
            nn.Linear(d_model, feedforward_dim),
            nn.ReLU(),
            nn.Linear(feedforward_dim, d_model),
        )
        self.dropout_ff = nn.Dropout(dropout)
        self.norm2 = nn.LayerNorm(d_model)

    def forward(self, x, attn_mask=None):
        z, _ = self.attention(
            x, x, x,
            attn_mask=attn_mask,
            need_weights=False,
        )
        x = self.norm1(x + self.dropout_attn(z))
        return self.norm2(x + self.dropout_ff(self.ff(x)))


class STAEformer(nn.Module):
    """Causal STAEformer with three concatenated embedding branches.

    Forecasting is direct (all future steps in one model call).
    Each row W[i, :] represents the outgoing mobility of county i.
    """

    def __init__(
        self,
        num_nodes=400,
        input_dim=54,
        output_dim=48,
        input_steps=5,
        horizon=30,
        input_embedding_dim=54,
        adaptive_embedding_dim=32,
        mobility_embedding_dim=48,
        mobility_hidden_dim=128,
        num_heads=2,
        num_layers=2,
        feedforward_dim=256,
        dropout=0.1,
        npi_hidden_dim=16,
        npi_embedding_dim=8,
    ):
        super().__init__()
        d_model = (
            input_embedding_dim + adaptive_embedding_dim + mobility_embedding_dim
        )
        if d_model % num_heads != 0:
            raise ValueError("Total embedding dimension must be divisible by num_heads")
        if mobility_hidden_dim <= 0 or mobility_embedding_dim <= 0:
            raise ValueError("Mobility dimensions must be positive")

        self.num_nodes = num_nodes
        self.input_steps = input_steps
        self.horizon = horizon
        self.input_dim = input_dim
        self.output_dim = output_dim
        self.d_model = d_model

        # Keep the original feature width. Only the six raw NPI channels change.
        if input_dim != output_dim + 6:
            raise ValueError("Expected the SECIR channels followed by three days and three rates")
        if npi_hidden_dim < 1 or npi_embedding_dim < 2:
            raise ValueError("Use a positive hidden width and at least two embedding channels")
        self.register_buffer("npi_mean", torch.zeros(6))
        self.register_buffer("npi_std", torch.ones(6))
        self.npi_mlp = nn.Sequential(
            nn.Linear(2, npi_hidden_dim),
            nn.ReLU(),
            nn.Linear(npi_hidden_dim, npi_embedding_dim),
            nn.LayerNorm(npi_embedding_dim),
        )
        self.input_proj = nn.Linear(output_dim + 3 * npi_embedding_dim, input_embedding_dim)

        # Spatio-temporal embedding: [5,N,32], shared across samples.
        self.adaptive_embedding = nn.Parameter(
            torch.empty(input_steps, num_nodes, adaptive_embedding_dim)
        )
        nn.init.xavier_uniform_(self.adaptive_embedding)

        # Mobility embedding: one log1p-transformed outgoing-flow row [400] -> [128] -> [48].
        # No log1p(W), no mobility bias inside spatial attention.
        self.mobility_mlp = nn.Sequential(
            nn.Linear(num_nodes, mobility_hidden_dim),
            nn.ReLU(),
            nn.Linear(mobility_hidden_dim, mobility_embedding_dim),
            nn.LayerNorm(mobility_embedding_dim),
        )

        # Temporal and spatial attention consume the concatenation (d_model=134).
        self.st_blocks = nn.ModuleList([
            nn.ModuleDict({
                "temporal": AttentionBlock(
                    d_model, num_heads, feedforward_dim, dropout
                ),
                "spatial": AttentionBlock(
                    d_model, num_heads, feedforward_dim, dropout
                ),
            })
            for _ in range(num_layers)
        ])

        # The original direct mixed-horizon readout is retained.
        self.output_proj = nn.Linear(input_steps * d_model, horizon * output_dim)

    @torch.no_grad()
    def fit_npi_normalizer(self, train_days, train_rates):
        """Fit six per-coordinate z-scores from one row per training simulation."""
        days = torch.as_tensor(train_days, dtype=torch.float64, device=self.npi_mean.device)
        rates = torch.as_tensor(train_rates, dtype=torch.float64, device=self.npi_mean.device)
        if days.ndim != 2 or days.shape[1] != 3 or days.shape != rates.shape or len(days) < 2:
            raise ValueError("Expected training days and rates with shape [n_train,3], n_train >= 2")
        p = torch.cat((days, rates), dim=-1)
        if not torch.isfinite(p).all():
            raise ValueError("Training schedules must be finite")
        std = p.std(dim=0, unbiased=True)
        self.npi_mean.copy_(p.mean(dim=0))
        self.npi_std.copy_(torch.where(std < 1e-8, torch.ones_like(std), std))

    def embed_npi(self, p):
        """[B,6] in the order d1,d2,d3,r1,r2,r3 -> [B,3,8] in event order."""
        p = (p - self.npi_mean) / self.npi_std
        pairs = torch.stack((p[:, :3], p[:, 3:]), dim=-1)
        return self.npi_mlp(pairs)

    def forward(self, x, W):
        expected = (self.input_steps, self.num_nodes, self.input_dim)
        if x.ndim != 4 or tuple(x.shape[1:]) != expected:
            raise ValueError(
                f"x must have shape (B,{self.input_steps},"
                f"{self.num_nodes},{self.input_dim}); got {tuple(x.shape)}"
            )
        B, T, N, _ = x.shape
        W = torch.as_tensor(W, device=x.device, dtype=x.dtype)
        if W.ndim == 2 and tuple(W.shape) == (N, N):
            W = W.unsqueeze(0).expand(B, -1, -1)
        elif W.ndim != 3 or tuple(W.shape) != (B, N, N):
            raise ValueError(
                f"W must have shape ({N},{N}) or ({B},{N},{N}); "
                f"got {tuple(W.shape)}"
            )
        if not torch.isfinite(W).all() or (W < 0).any():
            raise ValueError("W must contain finite, nonnegative commuter counts")

        # 1. Embed the global schedule once per sample. Keep the three slots distinct.
        secir, schedule = x[..., :self.output_dim], x[..., self.output_dim:]
        p = schedule[:, 0, 0, :]  # repeated by append_npi_features in the notebook
        E_npi = self.embed_npi(p).flatten(1)  # [B,3*8]
        E_npi = E_npi[:, None, None, :].expand(-1, T, N, -1)
        E_feat = self.input_proj(torch.cat((secir, E_npi), dim=-1))  # 72 -> 54
        E_st = self.adaptive_embedding.unsqueeze(0).expand(B, -1, -1, -1)
        E_mob = self.mobility_mlp(W)  # [B,N,48]
        E_mob = E_mob.unsqueeze(1).expand(-1, T, -1, -1)  # [B,5,N,48]
        z = torch.cat((E_feat, E_st, E_mob), dim=-1)  # [B,5,N,134]
        d = z.size(-1)

        # Causal self-attention on the five input days.
        temporal_mask = torch.triu(
            torch.ones(T, T, dtype=torch.bool, device=x.device), diagonal=1
        )

        # 2. Alternate causal temporal and unconstrained spatial attention.
        for block in self.st_blocks:
            z = z.transpose(1, 2).reshape(B * N, T, d)
            z = block["temporal"](z, attn_mask=temporal_mask)
            z = z.reshape(B, N, T, d).transpose(1, 2).contiguous()

            z = z.reshape(B * T, N, d)
            z = block["spatial"](z)  # NO mobility attention bias
            z = z.reshape(B, T, N, d)

        # 3. Forecast all horizon steps at once.
        z = z.transpose(1, 2).contiguous().reshape(B, N, T * d)
        out = self.output_proj(z).reshape(B, N, self.horizon, self.output_dim)
        return out.transpose(1, 2).contiguous()


if __name__ == "__main__":
    torch.manual_seed(42)
    for horizon in (30, 60, 90):
        # Small graph: test gradient flow and the 54-in / 48-out interface.
        B, N, T, NC, NNPI = 2, 12, 5, 48, 6
        model = STAEformer(num_nodes=N, horizon=horizon)
        x = torch.randn(B, T, N, NC + NNPI)
        days = torch.tensor([[10., 25., 45.], [8., 16., 32.]])
        rates = torch.tensor([[.20, .30, .40], [.15, .25, .35]])
        npi = torch.cat((days, rates), dim=-1)
        x[..., NC:] = npi[:, None, None, :]
        W = torch.rand(B, N, N) * 100.0
        W.diagonal(dim1=-2, dim2=-1).zero_()

        model.fit_npi_normalizer(days, rates)
        output = model(x, W)
        assert model.d_model == 134
        assert output.shape == (B, horizon, N, NC)
        output.square().mean().backward()
        assert model.input_proj.weight.grad is not None
        assert model.npi_mlp[0].weight.grad.abs().sum() > 0
        assert model.adaptive_embedding.grad is not None
        assert model.mobility_mlp[0].weight.grad is not None
        assert model.mobility_mlp[2].weight.grad is not None
        assert model.st_blocks[0]["spatial"].attention.in_proj_weight.grad is not None
        print(f"horizon={horizon}: output={tuple(output.shape)}; gradients OK")

    # Full 400-county shape check, with a shared mobility matrix.
    full_model = STAEformer(num_nodes=400, horizon=90).eval()
    with torch.no_grad():
        full_model.fit_npi_normalizer(days, rates)
        x_full = torch.randn(1, 5, 400, 54)
        x_full[..., 48:] = npi[0]
        output = full_model(x_full, torch.rand(400, 400))
    assert output.shape == (1, 90, 400, 48)
    print("N=400 and shared W: output shape OK")
