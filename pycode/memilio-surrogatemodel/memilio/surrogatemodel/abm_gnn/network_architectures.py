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
Spatio-temporal graph neural network surrogate for the mobility-based ABM.

Nodes are regions, edges are origin-destination flows of assigned persons.
The network predicts log1p counts of all infection states for every region
and forecast day as a residual to the last observed day (persistence).
"""

import torch
import torch.nn.functional as F
from torch import nn
from torch_geometric.nn import GINEConv, GPSConv, NNConv, TransformerConv

SPATIAL_ENCODERS = ("nnconv", "transformer", "gps", "none")


def _embedding(input_dim, hidden_channels):
    return nn.Sequential(nn.Linear(input_dim, hidden_channels), nn.GELU(),
                         nn.LayerNorm(hidden_channels))


def _spatial_layer(encoder, hidden, edge_dim, heads, dropout):
    """One message passing layer of type ``encoder`` (see ``SPATIAL_ENCODERS``)."""
    if encoder == "nnconv":
        edge_network = nn.Sequential(nn.Linear(edge_dim, hidden), nn.GELU(),
                                     nn.Linear(hidden, hidden * hidden))
        return NNConv(hidden, hidden, edge_network, aggr="mean")
    if encoder == "transformer":
        return TransformerConv(hidden, hidden // heads, heads=heads, concat=True, beta=True,
                               dropout=dropout, edge_dim=edge_dim)
    if encoder == "gps":
        local = GINEConv(nn.Sequential(nn.Linear(hidden, 2 * hidden), nn.GELU(),
                                       nn.Linear(2 * hidden, hidden)), edge_dim=edge_dim)
        return GPSConv(hidden, local, heads=heads, dropout=dropout, act="gelu",
                       norm="layer_norm")
    return nn.Linear(hidden, hidden)


class FlatHistoryEncoder(nn.Module):
    """Embed the flattened history of all observed days of one node."""

    def __init__(self, input_dim, hidden_channels):
        super().__init__()
        self.encoder = _embedding(input_dim, hidden_channels)

    def forward(self, history):
        return self.encoder(history.reshape(history.shape[0], -1))


class AbmGNN(nn.Module):
    """Encoder, edge-conditioned message passing and horizon decoder.

    1. Node embedding = history + static region features + scenario parameters.
    2. ``num_layers`` message passing layers (residual, LayerNorm, GELU):
       ``nnconv`` (weights depend on the edge features, reference),
       ``transformer`` (edge-aware graph attention, ``TransformerConv``) or
       ``gps`` (GraphGPS: local GINE layer plus global attention over all
       regions). ``none`` uses node-wise linear layers (ablation without graph).
    3. Decoder per forecast day from node embedding, scenario, intervention of
       that day and a learned day embedding: either a transformer over the
       horizon (``horizon_transformer``) or a per-day MLP (``mlp``).

    The output has shape [nodes, horizon * output_dim] and is a residual to the
    log1p counts of the last observed day (``data.base_log``).
    """

    def __init__(self, history_dim, static_dim, input_days, edge_dim, scenario_dim,
                 intervention_dim, horizon, output_dim, hidden_channels=128, num_layers=2,
                 decoder="horizon_transformer", spatial_encoder="nnconv", dropout=0.05,
                 attention_heads=4):
        super().__init__()
        if decoder not in ("horizon_transformer", "mlp") or spatial_encoder not in SPATIAL_ENCODERS:
            raise ValueError(
                "Unknown decoder or spatial_encoder.")
        if hidden_channels % attention_heads:
            raise ValueError(
                "hidden_channels must be divisible by attention_heads.")
        self.horizon, self.decoder_type = int(horizon), decoder
        self.spatial_encoder, self.dropout = spatial_encoder, float(dropout)
        hidden = int(hidden_channels)

        self.history_encoder = FlatHistoryEncoder(
            history_dim * input_days, hidden)
        self.static_encoder = _embedding(static_dim, hidden)
        self.scenario_encoder = _embedding(scenario_dim, hidden)
        self.intervention_encoder = _embedding(intervention_dim, hidden)
        self.time_embedding = nn.Embedding(horizon, hidden)
        self.input_norm = nn.LayerNorm(hidden)
        self.convs = nn.ModuleList()
        self.norms = nn.ModuleList()
        for _ in range(num_layers):
            self.convs.append(_spatial_layer(spatial_encoder, hidden, edge_dim,
                                             attention_heads, dropout))
            # Unused for gps, but kept so that all variants share one checkpoint layout.
            self.norms.append(nn.LayerNorm(hidden))

        if decoder == "mlp":
            self.decoder = nn.Sequential(
                nn.Linear(4 * hidden, 2 *
                          hidden), nn.GELU(), nn.Dropout(dropout),
                nn.Linear(2 * hidden, hidden), nn.GELU(), nn.Dropout(dropout),
                nn.Linear(hidden, output_dim))
        else:
            layer = nn.TransformerEncoderLayer(hidden, attention_heads, 2 * hidden, dropout,
                                               activation="gelu", batch_first=True,
                                               norm_first=True)
            self.horizon_decoder = nn.TransformerEncoder(
                layer, num_layers=2, enable_nested_tensor=False)
            self.horizon_norm = nn.LayerNorm(hidden)
            self.decoder = nn.Linear(hidden, output_dim)

    def forward(self, data):
        num_nodes = data.node_history.shape[0]
        batch = getattr(data, "batch", None)
        if batch is None:
            batch = torch.zeros(num_nodes, dtype=torch.long,
                                device=data.node_history.device)
        num_graphs = int(batch.max()) + 1
        scenario = self.scenario_encoder(
            data.scenario_features.reshape(num_graphs, -1))
        values = self.history_encoder(
            data.node_history) + self.static_encoder(data.node_static)
        values = self.input_norm(values + scenario[batch])
        for conv, norm in zip(self.convs, self.norms):
            if self.spatial_encoder == "gps":
                # GPSConv contains its own residual connections and normalization.
                values = conv(values, data.edge_index, batch=batch,
                              edge_attr=data.edge_attr)
                continue
            update = conv(values) if self.spatial_encoder == "none" else \
                conv(values, data.edge_index, data.edge_attr)
            values = values + F.dropout(norm(F.gelu(update)), p=self.dropout,
                                        training=self.training)

        interventions = self.intervention_encoder(
            data.intervention.reshape(num_graphs, self.horizon, -1))[batch]
        time = self.time_embedding.weight[None].expand(num_nodes, -1, -1)
        if self.decoder_type == "horizon_transformer":
            tokens = values[:, None] + \
                scenario[batch, None] + interventions + time
            output = self.decoder(self.horizon_norm(
                self.horizon_decoder(tokens)))
        else:
            def repeat(x): return x[:, None].expand(-1, self.horizon, -1)
            output = self.decoder(torch.cat(
                [repeat(values), repeat(scenario[batch]), interventions, time], dim=-1))
        return output.reshape(num_nodes, -1)


def monotone_quantiles(raw, base_log, horizon, num_outputs):
    """Map raw outputs to ordered p10/p50/p90 log1p values of shape [nodes, horizon, 3, states].

    The first output channel is the median residual to ``base_log``; the other
    two are softplus widths below and above the median.
    """
    values = raw.reshape(-1, horizon, 3, num_outputs)
    median = base_log.reshape(-1, horizon, num_outputs) + values[:, :, 0]
    return torch.stack([median - F.softplus(values[:, :, 1]), median,
                        median + F.softplus(values[:, :, 2])], dim=2)
