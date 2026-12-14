"""Seven-layer PyG ARMAConv forecasting model for a directed mobility graph.

Dependencies: torch, torch_geometric, numpy

W[i, j] denotes commuter flow from county i to county j.
"""

import numpy as np
import torch
from torch import nn
from torch_geometric.nn import ARMAConv
from torch_geometric.utils import dense_to_sparse


class ARMAMobilityNet(nn.Module):
    def __init__(
        self,
        W,
        in_channels=352,
        hidden_channels=512,
        num_conv_layers=7,
        horizon=30,
        out_features=48,
    ):
        super().__init__()

        W = torch.as_tensor(W, dtype=torch.float32).clone()
        if W.shape != (400, 400):
            raise ValueError(f"W must have shape (400, 400), got {tuple(W.shape)}")
        if not torch.isfinite(W).all() or (W < 0).any():
            raise ValueError("Mobility matrix must contain finite nonnegative weights")
        if num_conv_layers < 1:
            raise ValueError("num_conv_layers must be at least 1")

        # A[i, j] > 0 means a directed edge i -> j.
        # Retain edge weights; remove within-county self-loops if desired.
        A = W.clone()
        A.fill_diagonal_(0)
        A_binary = (A > 0).to(A.dtype)

        # Directed weighted combinatorial Laplacian L = D_out - A.
        out_degree = A.sum(dim=1)
        D_out = torch.diag(out_degree)
        L = D_out - A

        # Normalized operator corresponding to PyG ARMAConv's gcn_norm
        # for edge_index (source -> target), with no added self-loops:
        # P = D_in^{-1/2} A.T D_in^{-1/2}, L_norm = I - P.
        in_degree = A.sum(dim=0)
        inv_sqrt_d_in = in_degree.clamp_min(1).pow(-0.5)
        inv_sqrt_d_in[in_degree == 0] = 0
        P = (inv_sqrt_d_in[:, None] * A.T) * inv_sqrt_d_in[None, :]
        L_norm = torch.eye(A.size(0), dtype=A.dtype) - P

        # PyG's ARMAConv takes edge_index and edge_weight, not L directly.
        edge_index, edge_weight = dense_to_sparse(A)
        self.register_buffer("adjacency", A)
        self.register_buffer("adjacency_binary", A_binary)
        self.register_buffer("laplacian", L)
        self.register_buffer("normalized_laplacian", L_norm)
        self.register_buffer("edge_index", edge_index)
        self.register_buffer("edge_weight", edge_weight)

        layers = [
            ARMAConv(
                in_channels,
                hidden_channels,
                num_stacks=1,
                num_layers=1,
            )
        ]
        layers.extend(
            ARMAConv(
                hidden_channels,
                hidden_channels,
                num_stacks=1,
                num_layers=1,
            )
            for _ in range(num_conv_layers - 1)
        )
        self.convs = nn.ModuleList(layers)
        self.head = nn.Linear(hidden_channels, horizon * out_features)

        self.in_channels = in_channels
        self.horizon = horizon
        self.out_features = out_features
        self.num_nodes = A.size(0)

    def forward(self, x):
        """Accepts [400, F] or [B, 400, F].

        Returns [400, 30, 48] or [B, 30, 400, 48], respectively.
        """
        single_graph = x.ndim == 2
        if single_graph:
            x = x.unsqueeze(0)
        if x.ndim != 3:
            raise ValueError("x must have shape [400, F] or [B, 400, F]")

        B, N, F = x.shape
        if (N, F) != (self.num_nodes, self.in_channels):
            raise ValueError(
                f"Expected [B, {self.num_nodes}, {self.in_channels}], "
                f"got {tuple(x.shape)}"
            )

        # Represent each batch member as a disjoint copy of the same graph.
        offsets = torch.arange(B, device=x.device).view(B, 1, 1) * N
        edges = (self.edge_index.unsqueeze(0) + offsets)
        edge_index = edges.permute(1, 0, 2).reshape(2, -1)
        edge_weight = self.edge_weight.repeat(B)

        h = x.reshape(B * N, F)
        for conv in self.convs:
            h = conv(h, edge_index, edge_weight=edge_weight)

        y = self.head(h).reshape(B, N, self.horizon, self.out_features)
        if single_graph:
            return y[0]  # [400, 30, 48]
        return y.permute(0, 2, 1, 3).contiguous()  # [B, 30, 400, 48]