# """Two-layer PyTorch Geometric GCN baseline for SECIR forecasting.

# Input:  x (B, 5, 400, 48)
# Output: y (B, 30, 400, 48)

# A fixed commuter matrix W supplies graph topology only:
#     A[i,j] = 1 if W[i,j] > 0 or W[j,i] > 0, otherwise 0.

# PyG computes the Kipf-Welling operator once (including self-loops):
#     S = D_tilde^(-1/2) (A + I) D_tilde^(-1/2) = I - L_sym.

# No directional or commuter-count information is used in this baseline.
# Each sample has the same graph; during the forward pass, edge indices are
# shifted to create B disconnected copies WITHOUT storing W per sample.
# """

import torch
import torch.nn.functional as F
from torch import nn
from torch_geometric.nn import GCNConv
from torch_geometric.nn.conv.gcn_conv import gcn_norm


# def commuter_to_gcn_edges(W):
#     """Return PyG edge_index and normalized edge_weight for one shared graph.

#     edge_index contains BOTH directions and exactly one self-loop per node.
#     The normalization is computed once using PyG's gcn_norm.
#     """
#     w = torch.as_tensor(W, dtype=torch.float32).cpu()
#     if w.ndim != 2 or w.shape[0] != w.shape[1]:
#         raise ValueError(f"W must be square, got {tuple(w.shape)}")
#     if not torch.isfinite(w).all() or (w < 0).any():
#         raise ValueError("W must contain finite nonnegative commuter flows")

#     # Symmetric, binary adjacency WITHOUT self-loops at this stage.
#     adjacency = (w > 0) | (w.T > 0)
#     adjacency.fill_diagonal_(False)
#     edge_index = adjacency.nonzero(as_tuple=False).T.contiguous().long()
#     num_edges_undirected = int(edge_index.size(1) // 2)

#     # PyG adds self-loops and calculates 1/sqrt(deg_i*deg_j) once.
#     # PyG's GCNConv will use these coefficients, not normalize them again.
#     edge_index, edge_weight = gcn_norm(
#         edge_index,
#         edge_weight=None,
#         num_nodes=w.size(0),
#         add_self_loops=True,
#         dtype=torch.float32,
#     )
#     return edge_index.contiguous(), edge_weight.contiguous(), num_edges_undirected


# class GCNBaseline(nn.Module):
#     """PyG GCNConv with two graph layers and a direct 30-day output head."""

#     def __init__(
#         self,
#         W,
#         input_dim=48,
#         input_steps=5,
#         horizon=30,
#         hidden_dim=128,
#         dropout=0.1,
#     ):
#         super().__init__()
#         edge_index, edge_weight, n_edges = commuter_to_gcn_edges(W)
#         self.register_buffer("edge_index", edge_index)
#         self.register_buffer("edge_weight", edge_weight)
#         self.num_undirected_edges = n_edges
#         self.num_nodes = int(torch.as_tensor(W).shape[0])
#         self.input_dim = int(input_dim)
#         self.input_steps = int(input_steps)
#         self.horizon = int(horizon)
#         self.dropout = float(dropout)

#         # Graph has already been normalized. No repeated normalization inside GCNConv.
#         self.conv1 = GCNConv(
#             self.input_steps * self.input_dim,
#             hidden_dim,
#             normalize=False,
#             add_self_loops=False,
#         )
#         self.conv2 = GCNConv(
#             hidden_dim,
#             hidden_dim,
#             normalize=False,
#             add_self_loops=False,
#         )
#         self.output_proj = nn.Linear(hidden_dim, self.horizon * self.input_dim)

#     def _batch_graph(self, batch_size):
#         """Build disconnected batch edges on the fly; no stored graph copies."""
#         if batch_size == 1:
#             return self.edge_index, self.edge_weight

#         e = self.edge_index.size(1)
#         offsets = (
#             torch.arange(batch_size, device=self.edge_index.device)
#             .view(batch_size, 1, 1) * self.num_nodes
#         )
#         batched_edges = (
#             self.edge_index.unsqueeze(0) + offsets
#         ).permute(1, 0, 2).reshape(2, batch_size * e).contiguous()
#         batched_weights = self.edge_weight.repeat(batch_size)
#         return batched_edges, batched_weights

#     def forward(self, x):
#         expected = (self.input_steps, self.num_nodes, self.input_dim)
#         if x.ndim != 4 or tuple(x.shape[1:]) != expected:
#             raise ValueError(f"x must have shape (B,{expected}), got {tuple(x.shape)}")

#         b = x.size(0)
#         # (B,T,N,F) -> (B*N,T*F); county indices of each sample stay grouped.
#         z = x.permute(0, 2, 1, 3).reshape(
#             b * self.num_nodes, self.input_steps * self.input_dim
#         )
#         edges, weights = self._batch_graph(b)

#         z = F.relu(self.conv1(z, edges, edge_weight=weights))
#         z = F.dropout(z, p=self.dropout, training=self.training)
#         z = F.relu(self.conv2(z, edges, edge_weight=weights))
#         z = F.dropout(z, p=self.dropout, training=self.training)

#         out = self.output_proj(z)
#         return out.reshape(
#             b, self.num_nodes, self.horizon, self.input_dim
#         ).permute(0, 2, 1, 3).contiguous()




# import torch
# import torch.nn.functional as F
# from torch import nn
# from torch_geometric.nn import GCNConv
# from torch_geometric.nn.conv.gcn_conv import gcn_norm


# def commuter_to_gcn_edges(W):
#     """Convert commuter matrix into normalized PyG edges with self loops."""
#     w = torch.as_tensor(W, dtype=torch.float32).cpu()
#     if w.ndim != 2 or w.shape[0] != w.shape[1]:
#         raise ValueError(f"W must be square, got {tuple(w.shape)}")
#     if not torch.isfinite(w).all() or (w < 0).any():
#         raise ValueError("W must contain finite nonnegative commuter flows")

#     adjacency = (w > 0) | (w.T > 0)
#     adjacency.fill_diagonal_(False)
#     edge_index = adjacency.nonzero(as_tuple=False).T.contiguous().long()
#     num_undirected_edges = edge_index.size(1) // 2

#     edge_index, edge_weight = gcn_norm(
#         edge_index,
#         edge_weight=None,
#         num_nodes=w.size(0),
#         add_self_loops=True,
#         dtype=torch.float32,
#     )
#     return edge_index.contiguous(), edge_weight.contiguous(), int(num_undirected_edges)


class GCNBaseline(nn.Module):
    """PyG GCN with ARMA-style 354-node-feature inputs and direct forecasting."""

    def __init__(
        self,
        W,
        in_channels=354,
        hidden_dim=128,
        horizon=30,
        out_features=48,
        dropout=0.1,
    ):
        super().__init__()
        edge_index, edge_weight, n_edges = commuter_to_gcn_edges(W)
        self.register_buffer("edge_index", edge_index)
        self.register_buffer("edge_weight", edge_weight)
        self.num_undirected_edges = n_edges
        self.num_nodes = int(torch.as_tensor(W).shape[0])
        self.in_channels = int(in_channels)
        self.horizon = int(horizon)
        self.out_features = int(out_features)
        self.dropout = float(dropout)

        # The adjacency weights are already normalized by gcn_norm above.
        self.conv1 = GCNConv(
            self.in_channels, hidden_dim, normalize=False, add_self_loops=False
        )
        self.conv2 = GCNConv(
            hidden_dim, hidden_dim, normalize=False, add_self_loops=False
        )
        self.output_proj = nn.Linear(hidden_dim, horizon * out_features)

    def _batch_graph(self, batch_size):
        """Batch one static graph into B disconnected graphs without saving copies."""
        if batch_size == 1:
            return self.edge_index, self.edge_weight

        offsets = (
            torch.arange(batch_size, device=self.edge_index.device)
            .view(batch_size, 1, 1) * self.num_nodes
        )
        edges = (
            (self.edge_index.unsqueeze(0) + offsets)
            .permute(1, 0, 2)
            .reshape(2, -1)
            .contiguous()
        )
        weights = self.edge_weight.repeat(batch_size)
        return edges, weights

    def forward(self, x):
        if x.ndim != 3 or tuple(x.shape[1:]) != (self.num_nodes, self.in_channels):
            raise ValueError(
                f"x must have shape (B,{self.num_nodes},{self.in_channels}), "
                f"got {tuple(x.shape)}"
            )

        batch_size = x.size(0)
        edges, weights = self._batch_graph(batch_size)
        z = x.reshape(batch_size * self.num_nodes, self.in_channels)

        z = F.relu(self.conv1(z, edges, edge_weight=weights))
        z = F.dropout(z, p=self.dropout, training=self.training)
        z = F.relu(self.conv2(z, edges, edge_weight=weights))
        z = F.dropout(z, p=self.dropout, training=self.training)

        out = self.output_proj(z)
        return out.reshape(
            batch_size, self.num_nodes, self.horizon, self.out_features
        ).permute(0, 2, 1, 3).contiguous()
    import torch
from torch_geometric.nn.conv.gcn_conv import gcn_norm


def commuter_to_gcn_edges(W):
    """
    Convert directed commuter mobility into an
    undirected binary adjacency matrix.

    Apply symmetric GCN normalization:
    D^(-1/2) (A + I) D^(-1/2)
    """

    W = torch.as_tensor(W, dtype=torch.float32).cpu()

    if W.shape != (400, 400):
        raise ValueError(f"Invalid W shape: {W.shape}")

    # Binary undirected adjacency
    A = (W > 0) | (W.T > 0)

    # Remove diagonal (self-loops added by gcn_norm)
    A.fill_diagonal_(False)

    # PyTorch Geometric edge representation
    edge_index = A.nonzero(
        as_tuple=False
    ).T.contiguous().long()

    n_edges = edge_index.shape[1] // 2

    # Symmetric normalization including self-loops
    edge_index, edge_weight = gcn_norm(
        edge_index,
        edge_weight=None,
        num_nodes=400,
        add_self_loops=True,
        dtype=torch.float32,
    )

    return edge_index, edge_weight, n_edges