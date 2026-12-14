"""Graph WaveNet-style SECIR forecaster (Wu et al., 2019).

Five input days -> thirty forecast days in ONE forward pass.
Uses the physical W and W.T, an adaptive adjacency, or both.
"""

import torch
import torch.nn.functional as F
from torch import nn
from .graph_utils import random_walk_supports


class SpatialDiffusion(nn.Module):
    """Mix node representations over graph supports, at each time point."""

    def __init__(self, channels, output_channels, order, num_supports, dropout):
        super().__init__()
        self.order = order
        self.proj = nn.Conv2d(channels * (1 + num_supports * order), output_channels, 1)
        self.dropout = dropout

    def forward(self, x, supports):
        features = [x]
        for a in supports:
            z = x
            for _ in range(self.order):
                # A[i,j] tells how county i aggregates the signal of j.
                z = torch.einsum("ij,bcjt->bcit", a, z)
                features.append(z)
        y = self.proj(torch.cat(features, dim=1))
        return F.dropout(y, p=self.dropout, training=self.training)


class GraphWaveNet(nn.Module):
    """x: (B,5,N,48) -> y_hat: (B,30,N,48).

    graph_mode = 'fixed': supports = [normalized W, normalized W.T]
               'adaptive': supports = [learned adjacency]
               'both': supports = [normalized W, normalized W.T, learned adjacency]
    """

    def __init__(
        self,
        W,
        input_dim=48,
        input_steps=5,
        horizon=30,
        residual_channels=32,
        dilation_channels=32,
        skip_channels=128,
        end_channels=256,
        blocks=2,
        layers_per_block=2,
        kernel_size=2,
        gcn_order=2,
        graph_mode="both",
        adaptive_embedding_dim=16,
        dropout=0.1,
    ):
        super().__init__()
        if graph_mode not in {"fixed", "adaptive", "both"}:
            raise ValueError("graph_mode must be 'fixed', 'adaptive', or 'both'")
        if min(blocks, layers_per_block, kernel_size, gcn_order) < 1:
            raise ValueError("blocks, layers, kernel_size and gcn_order must be >= 1")
        self.num_nodes = int(torch.as_tensor(W).shape[0])
        self.input_steps, self.horizon, self.input_dim = input_steps, horizon, input_dim
        self.graph_mode = graph_mode
        self.use_adaptive = graph_mode in {"adaptive", "both"}

        p_out, p_in = random_walk_supports(W)
        self.register_buffer("p_out", p_out)
        self.register_buffer("p_in", p_in)
        num_supports = (2 if graph_mode != "adaptive" else 0) + int(self.use_adaptive)

        if self.use_adaptive:
            self.nodevec1 = nn.Parameter(torch.randn(self.num_nodes, adaptive_embedding_dim) * 0.1)
            self.nodevec2 = nn.Parameter(torch.randn(adaptive_embedding_dim, self.num_nodes) * 0.1)

        self.input_projection = nn.Conv2d(input_dim, residual_channels, kernel_size=1)
        self.filter_convs = nn.ModuleList()
        self.gate_convs = nn.ModuleList()
        self.spatial_convs = nn.ModuleList()
        self.skip_convs = nn.ModuleList()
        self.norms = nn.ModuleList()
        self.dilations = []
        receptive_field = 1

        for _ in range(blocks):
            for level in range(layers_per_block):
                dilation = 2 ** level
                receptive_field += (kernel_size - 1) * dilation
                self.dilations.append(dilation)
                self.filter_convs.append(nn.Conv2d(
                    residual_channels, dilation_channels, (1, kernel_size), dilation=(1, dilation)))
                self.gate_convs.append(nn.Conv2d(
                    residual_channels, dilation_channels, (1, kernel_size), dilation=(1, dilation)))
                self.spatial_convs.append(SpatialDiffusion(
                    dilation_channels, residual_channels, gcn_order, num_supports, dropout))
                self.skip_convs.append(nn.Conv2d(dilation_channels, skip_channels, 1))
                self.norms.append(nn.BatchNorm2d(residual_channels))

        self.receptive_field = receptive_field
        self.end_conv1 = nn.Conv2d(skip_channels, end_channels, 1)
        self.end_conv2 = nn.Conv2d(end_channels, horizon * input_dim, 1)

    def forward(self, x):
        if x.ndim != 4 or x.shape[1:] != (self.input_steps, self.num_nodes, self.input_dim):
            raise ValueError(f"x must have shape (B,{self.input_steps},{self.num_nodes},{self.input_dim})")
        # (B,T,N,F) -> (B,F,N,T)
        z = x.permute(0, 3, 2, 1).contiguous()
        if z.size(-1) < self.receptive_field:
            z = F.pad(z, (self.receptive_field - z.size(-1), 0))  # causal padding
        z = self.input_projection(z)

        supports = []
        if self.graph_mode != "adaptive":
            supports.extend([self.p_out, self.p_in])
        if self.use_adaptive:
            supports.append(torch.softmax(F.relu(self.nodevec1 @ self.nodevec2), dim=-1))

        skip = None
        for filt, gate, gcn, skip_conv, norm in zip(
            self.filter_convs, self.gate_convs, self.spatial_convs, self.skip_convs, self.norms
        ):
            residual = z
            gated = torch.tanh(filt(z)) * torch.sigmoid(gate(z))
            s = skip_conv(gated)
            skip = s if skip is None else skip[..., -s.size(-1):] + s
            z = gcn(gated, supports)
            z = norm(z + residual[..., -z.size(-1):])

        out = self.end_conv2(F.relu(self.end_conv1(F.relu(skip))))
        out = out[..., -1]  # (B,H*F,N) => direct multi-horizon forecast
        return out.transpose(1, 2).contiguous().reshape(
            x.size(0), self.num_nodes, self.horizon, self.input_dim
        ).permute(0, 2, 1, 3).contiguous()
