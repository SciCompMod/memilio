"""STAEformer-style daily SECIR forecasting model (Liu et al., 2023).

Keeps sequential temporal attention -> spatial attention, learnable
spatio-temporal adaptive embeddings, and the original mixed projection.
Time-of-day and weekday embeddings are removed because the SECIR input
contains daily epidemiological features only (no calendar covariates).
No mobility matrix is used by this original-style attention baseline.
"""

import torch
from torch import nn


class AttentionBlock(nn.Module):
    """One post-norm Transformer block using multi-head self-attention."""

    def __init__(self, d_model, num_heads, feedforward_dim, dropout):
        super().__init__()
        self.attention = nn.MultiheadAttention(d_model, num_heads, dropout=dropout, batch_first=True)
        self.dropout_attn = nn.Dropout(dropout)
        self.norm1 = nn.LayerNorm(d_model)
        self.ff = nn.Sequential(
            nn.Linear(d_model, feedforward_dim),
            nn.ReLU(),
            nn.Linear(feedforward_dim, d_model),
        )
        self.dropout_ff = nn.Dropout(dropout)
        self.norm2 = nn.LayerNorm(d_model)

    def forward(self, x):
        z, _ = self.attention(x, x, x, need_weights=False)
        x = self.norm1(x + self.dropout_attn(z))
        return self.norm2(x + self.dropout_ff(self.ff(x)))


class STAEformer(nn.Module):
    """x: (B,5,N,48) -> (B,horizon,N,48), without explicit W.

    This version is suitable as a no-graph-prior comparison model.
    """

    def __init__(
        self,
        num_nodes=400,
        input_dim=48,
        input_steps=5,
        horizon=30,
        input_embedding_dim=32,
        adaptive_embedding_dim=32,
        num_heads=4,
        num_layers=2,
        feedforward_dim=256,
        dropout=0.1,
    ):
        super().__init__()
        d_model = input_embedding_dim + adaptive_embedding_dim
        if d_model % num_heads != 0:
            raise ValueError("Total model embedding dimension must be divisible by num_heads")
        self.num_nodes, self.input_steps, self.horizon = num_nodes, input_steps, horizon
        self.input_dim = input_dim
        self.input_proj = nn.Linear(input_dim, input_embedding_dim)
        self.adaptive_embedding = nn.Parameter(torch.empty(input_steps, num_nodes, adaptive_embedding_dim))
        nn.init.xavier_uniform_(self.adaptive_embedding)

        self.temporal_blocks = nn.ModuleList([
            AttentionBlock(d_model, num_heads, feedforward_dim, dropout)
            for _ in range(num_layers)
        ])
        self.spatial_blocks = nn.ModuleList([
            AttentionBlock(d_model, num_heads, feedforward_dim, dropout)
            for _ in range(num_layers)
        ])
        self.output_proj = nn.Linear(input_steps * d_model, horizon * input_dim)

    def forward(self, x):
        if x.ndim != 4 or x.shape[1:] != (self.input_steps, self.num_nodes, self.input_dim):
            raise ValueError(f"x must have shape (B,{self.input_steps},{self.num_nodes},{self.input_dim})")
        B, T, N, _ = x.shape
        emb = self.adaptive_embedding.unsqueeze(0).expand(B, -1, -1, -1)
        z = torch.cat((self.input_proj(x), emb), dim=-1)
        d = z.size(-1)

        # Temporal attention: separately for each county.
        z = z.transpose(1, 2).reshape(B * N, T, d)
        for layer in self.temporal_blocks:
            z = layer(z)
        z = z.reshape(B, N, T, d).transpose(1, 2).contiguous()

        # Spatial attention: all 400 counties can attend to each other.
        z = z.reshape(B * T, N, d)
        for layer in self.spatial_blocks:
            z = layer(z)
        z = z.reshape(B, T, N, d)

        # Direct multi-horizon projection, identical in principle to the
        # STAEformer "use_mixed_proj" output head.
        z = z.transpose(1, 2).contiguous().reshape(B, N, T * d)
        out = self.output_proj(z).reshape(B, N, self.horizon, self.input_dim)
        return out.transpose(1, 2).contiguous()
