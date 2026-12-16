# GNN Surrogate for the Mobility-Based ABM

This code provides a graph neural network (GNN) surrogates for the
[mobility-based agent-based model](https://memilio.readthedocs.io/en/latest/cpp/mobility_based_abm.html)
(ABM) of MEmilio. It transfers the [GNN surrogate for the ODE-SECIR model](../GNN/README.md)
to the ABM. Here, the regions of one ABM simulation are the nodes of a graph, and persons
assigned to activities (work, school, shopping, recreation) in other regions define the
edges. For every region, the surrogate predicts the number of persons in each of the
8 infection states (S, E, I_NS, I_Sy, I_Sev, I_Crit, R, D) over 60 days.

Three tasks are supported:

| Task | Observed | Predicted | Target |
|---|---|---|---|
| warm start | days 0–4 of a run | days 5–64 | this run |
| cold start, individual | day 0 | days 1–60 | one run |
| cold start, mean | day 0 | days 1–60 | mean over 20 replicates |

Each task can be trained as a point model or as a quantile model (p10/p50/p90) with
split-conformal calibration (CQR).

## Module Structure

- **`cpp/examples/abm_surrogate_data_generation.cpp`**: C++ generator. Simulates one ABM
  run with logical regions and writes five CSV files (global, region, edge and location
  features, and daily counts per region, age group and infection state).
- **`data_generation.py`**: `simulate` runs the generator in parallel for many scenarios
  and replicates. `build` converts the CSV files into a graph dataset, optionally with
  replicate means and quantiles.
- **`network_architectures.py`**: `AbmGNN` (encoders for history, static, scenario and
  intervention features, message passing with `NNConv`, `TransformerConv` or GraphGPS,
  transformer or MLP decoder over the forecast horizon) and `monotone_quantiles`.
- **`evaluate_and_train.py`**: `train`, `evaluate`, `references` (persistence,
  leave-one-out replicate mean, split-half noise) and `calibrate` (CQR).

The module requires `torch` and `torch_geometric` (tested with torch 2.5.1,
torch_geometric 2.7.0 and Python 3.12). The tests are in
`tests/test_surrogatemodel_abm_gnn.py`. The training test is skipped if torch is missing.

## Data

- 64 regions with on average 40 households (log-normal sizes, heterogeneity 0.8), about
  6,400 persons in 4 age groups (0–4, 5–14, 15–34, 35–59), 90 simulated days.
- Disease parameters as for the ODE GNN surrogate (Kühn et al. 2021). The aerosol
  transmission rate is 0.12 × `transmission_scale`.
- Per scenario, the generator samples from the scenario id: `transmission_scale`
  (log-uniform 0.35–3), contact rates for work, school, recreation and shopping, the
  initially infected (0.2–3 %) and recovered (0–20 %) fractions, the commuter fraction
  (5–40 %, gravity model), and the lockdown day (0–40) and strength (0–0.95, reduces
  recreational activities).
- Replicates of a scenario share the population and the observable states at day 0
  (`initial_seed = 500000 + s`). The hidden disease courses and the simulation depend on
  the replicate (`simulation_seed = 100000 s + r`).
- Node features: log1p counts per age group and infection state for each observed day,
  population, households, age shares, number and capacity of locations. In addition,
  5 scenario features and 7 intervention features per forecast day.
- Edge features (14): direction, log flow, flow relative to the population, age and
  purpose mix, self loop.
- Target: log1p counts `[days, regions, states]`. The network predicts the residual to the
  last observed day.

Splits are defined by scenario id. By default, scenarios 800–899 are used for validation,
900–999 for calibration and all other scenarios for training. Keep a separate test set
(e.g. scenarios 1000–1199) and evaluate it only once at the end.

## Model and Training

`AbmGNN` embeds the history, the static features and the scenario in 128 dimensions each
and adds them. Two `NNConv` layers follow, whose weights depend on the edge features
(mean aggregation, residual connection, LayerNorm). Alternatives are selected with
`--spatial_encoder`: `transformer` (edge-aware graph attention, `TransformerConv`), `gps`
(GraphGPS: local GINE layer plus global attention over all regions) and `none` (no
message passing). The decoder is a transformer over the 60 forecast days (warm start) or
an MLP per day (cold start). The model has about 4.5 million parameters.

- Point models: the loss is the WAPE of the counts. `--active_loss_weight` and
  `--national_loss_weight` add the WAPE of the active states and of the sum over all
  regions. AdamW (learning rate 1e-3), batch size 1 with 8 accumulation steps, early
  stopping on the validation WAPE.
- Quantile models: p50 as residual, p10 and p90 via softplus offsets (always monotone).
  The loss is the pinball loss, normalized by the mean training counts per state, plus
  `median_wape_weight` × median WAPE. Afterwards, CQR (α = 0.2) on the calibration split.

## Usage

Build the generator in a regular MEmilio build:

```bash
cmake --build <build_dir> --target abm_surrogate_data_generation_example
```

Generate data. One run takes about 4.5 s and 5 MB. With 14 parallel jobs, 20,000 runs
take about 4 h and 100 GB. Arguments after `--` are passed to the generator.

```bash
python -m memilio.surrogatemodel.abm_gnn.data_generation simulate \
    --binary <build_dir>/bin/abm_surrogate_data_generation_example \
    --output_dir raw --scenarios 0-999 --replicates 1-20 --jobs 14
```

Build the datasets (warm start, cold start individual and cold start mean):

```bash
python -m memilio.surrogatemodel.abm_gnn.data_generation build --data_dir raw \
    --output_file warm.pkl --input_days 5 --target_start_day 5 --target_horizon 60
python -m memilio.surrogatemodel.abm_gnn.data_generation build --data_dir raw \
    --output_file cold.pkl --input_days 1 --target_start_day 1 --target_horizon 60 \
    --aggregate_output_file cold_mean.pkl --min_replicates 20
```

Train. The defaults correspond to the warm start reference model.

```bash
T="python -m memilio.surrogatemodel.abm_gnn.evaluate_and_train"
$T train --dataset_file warm.pkl --output_dir runs/warm --save_predictions
$T train --dataset_file cold_mean.pkl --target_key target_mean --decoder mlp \
    --epochs 200 --early_stopping_patience 20 --output_dir runs/cold_mean
$T train --dataset_file cold.pkl --decoder mlp --output_dir runs/cold_individual
$T train --dataset_file warm.pkl --task quantile --median_wape_weight 0.5 \
    --early_stopping_patience 12 --evaluate_splits validation,calibration \
    --save_predictions --output_dir runs/warm_quantile
```

For the individual cold start quantile model, use `--decoder mlp --median_wape_weight 0`.
On an 8 GB GPU (Quadro RTX 4000), training takes about 2.5 h (warm start), 9.5 h
(cold start individual) and 45 min (cold start mean). The warm start dataset needs about
9 GB RAM.

Evaluate, compute the stochastic reference levels and calibrate:

```bash
$T evaluate --run_dir runs/warm --split validation
$T references --dataset_file cold.pkl
$T calibrate --calibration_predictions runs/warm_quantile/calibration_predictions.npz \
    --evaluation_predictions runs/warm_quantile/validation_predictions.npz
```

## Results of Previous Experiments

Validation results (100 scenarios × 20 replicates), WAPE in % of the counts. "Active" are
E and all I states, "national" is the sum over the 64 regions, "total" are all states.
The total WAPE is dominated by S and R (96 % of the person-days), so "active" and
"national" are more informative.

| Task / model | active | national | total |
|---|---:|---:|---:|
| warm start: persistence | 104.6 | 27.3 | 28.6 |
| warm start: GNN without graph layers | 59.3 | 3.93 | 10.3 |
| warm start: GNN (`NNConv`, reference) | 56.3 | 3.12 | 8.85 |
| warm start: mean of the other 19 replicates (LOO) | 63.4 | 2.41 | 9.49 |
| cold start mean: GNN | 30.7 | 1.64 | 5.37 |
| cold start mean: noise of a 20-replicate mean (split-half) | 14.2 | 0.50 | 2.00 |
| cold start individual: GNN | 61.0 | 3.24 | 9.92 |
| cold start individual: LOO | 61.3 | 2.20 | 8.76 |

These results were obtained with an earlier version of the ABM. The generator has been
ported to the current ABM: scenario parameters, populations, edges and the states at day 0
are unchanged, while the trajectories differ within the stochastic spread of the
replicates. Retrain the models before comparing with these numbers.

- Regional forecasts of single runs are at the stochastic limit: the warm start model is
  better than the LOO mean for active and total, the individual cold start model is on
  par with LOO.
- The national sums and the expected trajectory (cold start mean 30.7 vs. 14.2 noise)
  leave room for improvement. In a learning curve with 100/200/400/800 training scenarios,
  the active WAPE of the cold start mean model was 37.5/34.3/32.1/30.7, so more scenarios
  help.
- The graph helps: without graph layers, the warm start model is 3 points (active) and
  0.8 points (national) worse. Attention-based message passing (`TransformerConv`,
  GraphGPS) was not consistently better than `NNConv` over three seeds.
- Cold start mean: R^2 of 0.991 for the peak number of active infections and for R+D at
  day 60, mean error of the peak day 2.75 days.
- Quantile models: the p10–p90 coverage is 91.8 % (warm start) and 91.1 % (cold start
  individual) before and 91.4 % and 91.2 % after CQR, for a nominal 80 %. The CQR
  corrections are non-zero only for S and R. The rare states I_Sev, I_Crit and D are
  mostly zero and reach a coverage of 97–99 %.
- Known weakness: decaying epidemics decline too fast, and in some scenarios the forecast
  lies outside all 20 realizations.

## Possible Next Steps

- Generate data with the current ABM and retrain the reference models.
- Improve the expected trajectory and the national sums, e.g. with more scenarios.
- Assess the coverage of rare, integer-valued states with a randomized PIT.
- Add `torch` and `torch_geometric` to `autodoc_mock_imports` in `docs/source/conf.py` and
  as optional dependencies of the package.
