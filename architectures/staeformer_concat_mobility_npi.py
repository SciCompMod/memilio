"""STAEformer for SECIR forecasting with concatenated mobility embeddings.

Architecture (default dimensions):
    x: [B, 5, 400, 54]               48 SECIR states + 3 damping days + 3 factors
    W: [B, 400, 400] or [400, 400]   directed *raw* commuter counts

    E_feat = Linear(54 -> 54)(x)                 [B, 5, 400, 54]
    E_st   = learned (time, county) embedding    [B, 5, 400, 32]
    E_mob  = MLP(400 -> 128 -> 48)(W)            [B, 400, 48]
             broadcast over the 5 input days    [B, 5, 400, 48]
    z      = concat(E_feat, E_st, E_mob)         [B, 5, 400, 134]

    z -> [causal temporal attention -> spatial attention] x num_layers
      -> direct mixed-horizon projection
    yhat: [B, horizon, 400, 48]

No logarithmic transformation of W, edge attention bias, or spatial mask.
The mobility MLP is applied independently to each county's *outgoing* row.
The feature scale of large raw mobility counts can be high, so the *learned
mobility embedding* is LayerNorm-normalized after the MLP; W is unchanged.

NPI information is supplied as six additional input channels and can encode
known future interventions. Each sample's three onset days and three factors
are normally repeated over the five observed days and all counties.
This retains attention over five *input* steps; there is no explicit
forecast-day NPI token or per-output-day NPI embedding.

The model predicts only the 48 SECIR compartments, not the six NPI inputs.
The three embedding sizes sum to 134, so the default is 2 attention heads
(134 is not divisible by 4).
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
    Each row W[i, :] represents county i's outgoing mobility.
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

        # Feature embedding: 48 SECIR + 6 NPI features -> 54 channels.
        self.input_proj = nn.Linear(input_dim, input_embedding_dim)

        # Spatio-temporal embedding: [5,N,32], shared across samples.
        self.adaptive_embedding = nn.Parameter(
            torch.empty(input_steps, num_nodes, adaptive_embedding_dim)
        )
        nn.init.xavier_uniform_(self.adaptive_embedding)

        # Mobility embedding: one outgoing-flow row [400] -> [128] -> [48].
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

        # 1. Three separate embeddings, concatenated along feature dimension.
        E_feat = self.input_proj(x)  # [B,5,N,54]
        E_st = self.adaptive_embedding.unsqueeze(0).expand(B, -1, -1, -1)
        E_mob = self.mobility_mlp(W)  # [B,N,54]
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

        output = model(x, W)
        assert model.d_model == 134
        assert output.shape == (B, horizon, N, NC)
        output.square().mean().backward()
        assert model.input_proj.weight.grad is not None
        assert model.adaptive_embedding.grad is not None
        assert model.mobility_mlp[0].weight.grad is not None
        assert model.mobility_mlp[2].weight.grad is not None
        assert model.st_blocks[0]["spatial"].attention.in_proj_weight.grad is not None
        print(f"horizon={horizon}: output={tuple(output.shape)}; gradients OK")

    # Full 400-county shape check, with a shared mobility matrix.
    full_model = STAEformer(num_nodes=400, horizon=90).eval()
    with torch.no_grad():
        output = full_model(torch.randn(1, 5, 400, 54), torch.rand(400, 400))
    assert output.shape == (1, 90, 400, 48)
    print("N=400 and shared W: output shape OK")
