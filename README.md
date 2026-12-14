# Graph neural network surrogate models for spatially resolved models in computational epidemiology

Code of the master thesis by Timur Gareev, University of Cologne, in cooperation with the
German Aerospace Center (DLR), 2026.

The surrogate models predict the age-resolved SECIR states of an ODE metapopulation model
([MEmilio](https://arxiv.org/abs/2602.11381)) for the 400 German districts. From five input days,
they forecast the following 90 days. The simulations contain three non-pharmaceutical interventions
(NPIs) and a stochastically perturbed commuter mobility matrix. Five architectures are trained and
evaluated with the same data split, normalization, training procedure and evaluation:

| Model | Code | Notebook |
| --- | --- | --- |
| GCN baseline | `architectures/gcn_baseline.py` | `architectures_Baseline.ipynb` |
| ARMAConv model of Schmidt et al. | `architectures/ARMAConv.py` | `architectures_ARMA.ipynb` |
| Graph WaveNet | `architectures/graph_wavenet.py`, `architectures/graph_utils.py` | `architectures_WaveNet.ipynb` |
| STAEformer | `architectures/staeformer.py` | `architectures_STAEformer.ipynb` |
| Modified STAEformer | `architectures/staeformer_concat_mobility_npi.py` | `architectures_modified_STAEformer.ipynb` |

The notebook `mem_sim_final.ipynb` contains the analysis of the dataset and the dummy estimator
(mean of the training trajectories), which is evaluated with the same functions as the five models.


## Project structure

All paths are relative to the `memilio` folder. The notebooks are run from there.

```
memilio/
├── architectures/
│   ├── __init__.py
│   ├── gcn_baseline.py                       # GCN baseline
│   ├── ARMAConv.py                           # ARMAConv model of Schmidt et al.
│   ├── graph_wavenet.py                      # Graph WaveNet
│   ├── graph_utils.py                        # random-walk supports P_f and P_b of W
│   ├── staeformer.py                         # STAEformer
│   └── staeformer_concat_mobility_npi.py     # modified STAEformer
├── utilities/
│   ├── __init__.py
│   ├── data_split.py                         # split by mobility matrices
│   ├── normalization.py                      # z-score normalization
│   └── evaluation.py                         # evaluation of the dummy estimator and all models
├── architectures_Baseline.ipynb              # GCN
├── architectures_ARMA.ipynb                  # ARMAConv
├── architectures_WaveNet.ipynb               # Graph WaveNet
├── architectures_STAEformer.ipynb            # STAEformer
├── architectures_modified_STAEformer.ipynb   # modified STAEformer
├── mem_sim_final.ipynb                       # dataset analysis and dummy estimator
├── run_notebooks.sh                          # runs the five model notebooks one after another
├── architectures_trained_weights/            # created by the notebooks: weights and normalization statistics
└── results/                                  # created by the notebooks: metrics, tables and figures
```


## Data

| File | Content |
| --- | --- |
| `generated_data_mobility_3/GNN_data_90days_3dampings_classic1k.pickle` | dataset with 1000 simulations (see below) |
| `data/Germany/mobility/commuter_mobility.txt` | commuter matrix `W` (400 x 400) |
| `data/Germany/gen_mobility_new_dataset_3/mobility_nr_<k>.txt` | perturbed mobility matrix of the samples `k, ..., k + 4` (`k = 0, 5, ..., 995`) |
| `data/Germany/pydata/county_current_population.json` | district IDs in the order of the district axis (evaluation) |
| `landkreis_ags_namen.csv` | district names by AGS (evaluation) |

The pickle file contains a dictionary:

| Key | Shape | Content |
| --- | --- | --- |
| `inputs` | `[1000, 5, 400, 48]` | SECIR states of the 5 input days, stored as `log(1 + x)` |
| `labels` | `[1000, 90, 400, 48]` | SECIR states of the 90 prediction days, stored as `log(1 + x)` |
| `contact_matrix` | `[1000, 3, 6, 6]` | contact matrices `Phi(d_i)` of the three NPIs |
| `damping_day` | `[1000, 3]` | days `d_i` on which the NPIs start |
| `damping_coeff` | `[1000, 3, 6, 6]` | damping factors `r_i`, constant within each 6 x 6 matrix |

Conventions:
- Feature `c = 8 * age_group + compartment`, with the compartments S, E, I_NS, I_Sy, I_Sev, I_Cr, R, D
  and the age groups 0-4, 5-14, 15-34, 35-59, 60-79, 80+.
- `W[i, j]` is the number of commuters from district `i` to district `j`. The districts are in the
  same order in the inputs, the labels and all mobility matrices.
- Five consecutive samples share one mobility matrix, so the 1000 samples use 200 matrices. Each
  matrix is obtained from `W` by multiplying every entry with `1 + eps`, where `eps` is drawn from
  `N(0, 0.15^2)` and clipped to `[-0.3, 0.3]` (thesis, section 5.1.1).

The dataset is generated with `data_generation_2.py`, a modified version of the GNN data generation
of MEmilio that draws a new perturbed mobility matrix for every five simulations.


## Models

Configurations as in Table 5 of the thesis. The NPI parameters are not normalized.

| Model | Architecture | Additional inputs (Table 6) | Parameters |
| --- | --- | --- | --- |
| GCN | two GCN layers with 512 channels, ReLU, dropout 0.1, linear output layer | `d_i`, `Phi(d_i)`, `r_i`, fixed symmetric binary adjacency of `W` with self-loops | 2,660,576 |
| ARMAConv | seven ARMAConv layers with 512 channels, one stack and one iteration each, ReLU, no dropout, linear output layer | as for the GCN, fixed directed binary adjacency of `W` | 5,727,968 * |
| Graph WaveNet | two blocks of two gated temporal convolutions (kernel size 2, dilation 1 and 2), K = 2 diffusion steps on `P_f`, `P_b` and the adaptive adjacency matrix (c = 10), 32 residual and 128 skip channels, output layers with 256 and 90 * 48 channels, dropout 0.1 | `W` through `P_f` and `P_b` | 1,208,160 * |
| STAEformer | d_f = 32, d_a = 32, d_model = 64, two temporal and two spatial Transformer layers with 4 heads, feed-forward dimension 256, dropout 0.1 | none (adaptive embedding only) | 1,652,224 |
| Modified STAEformer | d_f = 54, d_a = 32, mobility embedding d_mob = 48 (MLP 400 -> 128 -> 48 with LayerNorm on each row of `log(1 + W)`), d_model = 134, two blocks of a causal temporal and a spatial Transformer layer with 2 heads, feed-forward dimension 256, dropout 0.1 | `p = (d_1, d_2, d_3, r_1, r_2, r_3)`, sample-specific unfiltered mobility matrix as `log(1 + W)` | 3,590,882 |

\* Parameters that receive a gradient. PyTorch additionally counts 1,835,008 parameters of the
ARMAConv layers that are only used for more than one iteration, and 7,264 parameters of the last
Graph WaveNet layer whose residual output is not used.

Each notebook prints the structure of its model and a parameter table, and checks the number of
parameters against Table 5 for a horizon of 90 days.


## Pipeline

The five notebooks consist of the same 34 cells. Only the title, the model name, the model inputs
and the model itself differ.

1. **Settings.** Hyperparameters, output folders and the switches `HORIZON`, `TRAIN` and `SMOKE_TEST`.
2. **Data.** The data cell contains all input paths and loads the dataset with `load_dataset`.
3. **Split.** `split_by_mobility` (`utilities/data_split.py`) splits the 200 mobility matrices
   80 / 10 / 10 with seed 42. This gives 160 / 20 / 20 matrices and 800 / 100 / 100 samples. No
   mobility matrix of the validation or test set occurs in the training set. The split is the same
   for all models and the dummy estimator.
4. **Normalization.** `normalize_splits` (`utilities/normalization.py`) standardizes the inputs and
   labels for each day and compartment, with the mean and standard deviation over the training
   samples and all districts. Standard deviations below `1e-8` are replaced by one. The statistics
   are saved together with the model weights.
5. **Model.** Model inputs, model, structure and parameter table.
6. **Training.** MAE of the normalized targets as loss, AdamW (learning rate `1e-3`, betas
   `(0.9, 0.999)`, weight decay `1e-3`, eps `1e-8`), mini-batches of 10 samples, ReduceLROnPlateau
   (factor 0.5, patience 8, relative threshold `1e-4`, minimum `1e-5`), at most 300 epochs, early
   stopping after 20 epochs without improvement. The parameters of the best epoch are restored.
   Initialization and shuffling use seed 42.
7. **Evaluation.** The same functions as for the dummy estimator (`utilities/evaluation.py`). The
   predictions are transformed back with the inverse z-score and `expm1`. Reported are the MAE, the
   MSE, the MAPE (targets greater than zero) and the relative L2 error on the original scale, tables
   per age group and compartment, per district and per forecast day, and figures. In addition, the
   MAE of the normalized targets is reported.
8. **Runtime and memory** (thesis, section 5.3.4). Training time and peak GPU memory during training.
   Evaluation time for one test sample (all districts and prediction days) after 5 warm-up runs, over
   30 repetitions, with the input already on the GPU, without the inverse normalization and with the
   GPU synchronized before the clock is read. Peak GPU memory during the evaluation and speed-up
   relative to one simulation of the mechanistic model (`MECHANISTIC_TIME_S`).
9. **Results.** All metrics, tables, predictions and figures are saved.

The split indices can also be saved with the command line of `data_split.py`:

```bash
python utilities/data_split.py generated_data_mobility_3/GNN_data_90days_3dampings_classic1k.pickle \
    --q 5 --mobility-dir data/Germany/gen_mobility_new_dataset_3 --output split_indices.npz
```


## Running

Open a notebook in the `memilio` folder and select **Run All**. Switches in the cell with the
shared settings:

| Switch | Effect |
| --- | --- |
| `HORIZON = 90` | prediction horizon (30, 60 or 90 days) |
| `TRAIN = False` | load the saved weights and training log instead of training |
| `SMOKE_TEST = True` | train for one epoch only to test the pipeline (output files with the suffix `_smoke`) |

To run the five model notebooks one after another in the background:

```bash
cd memilio
nohup bash run_notebooks.sh > run_notebooks.log 2>&1 &
tail -f run_notebooks.log
```

`run_notebooks.sh` executes each notebook with
`jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1`, so that the
outputs are stored in the notebooks. The log only shows when a notebook starts, ends or fails. On an
NVIDIA RTX A6000, the training takes between about 20 minutes (Graph WaveNet) and 2.5 hours (ARMAConv).


## Outputs

`<run>` stands for `<model>_<horizon>days`, for example `gcn_90days`, with the model names `gcn`,
`arma`, `graph_wavenet`, `staeformer` and `staeformer_m`.

| File | Content |
| --- | --- |
| `architectures_trained_weights/best_<run>.pth` | model weights of the best epoch |
| `architectures_trained_weights/normalization_stats_<run>.npz` | `x_mean`, `x_std`, `y_mean`, `y_std` |
| `results/training_<run>.json` | best epoch, training time, peak memory and loss history |
| `results/history_<run>.csv` | losses and learning rate per epoch |
| `results/training_<run>.png` | training process |
| `results/metrics_<run>.json` | configuration, parameters, test errors, runtime and memory |
| `results/errors_overall_<run>.csv` | MAE, MSE and MAPE over the whole test set |
| `results/errors_group_<run>.csv` | errors per age group and compartment |
| `results/errors_district_<run>.csv` | errors per district |
| `results/errors_day_<run>.csv` | errors per forecast day |
| `results/test_predictions_<run>.npz` | test predictions (log1p scale) and test indices |


## Using a trained model

```python
import numpy as np
import torch

from architectures.staeformer import STAEformer
from utilities.normalization import normalize_inputs, to_original_scale

stats = dict(np.load("architectures_trained_weights/normalization_stats_staeformer_90days.npz"))
model = STAEformer(num_nodes=400, input_dim=48, input_steps=5, horizon=90, input_embedding_dim=32,
                   adaptive_embedding_dim=32, num_heads=4, num_layers=2, feedforward_dim=256, dropout=0.1)
model.load_state_dict(torch.load("architectures_trained_weights/best_staeformer_90days.pth",
                                 map_location="cpu", weights_only=True))
model.eval()

x_log = ...   # [B, 5, 400, 48], SECIR states of the input days as log(1 + x)
x = torch.from_numpy(normalize_inputs(x_log, stats))
with torch.inference_mode():
    y = to_original_scale(model(x), stats)   # [B, 90, 400, 48], number of individuals
```

The configurations of the other models are in the model cell (`MODEL_CONFIG`) of their notebooks.
The GCN and the ARMAConv model expect the 354 node features of the cell "Model inputs", and the
modified STAEformer expects the NPI vector and the mobility matrix in addition.

The models predict the 48 features independently and do not enforce the conservation of the population.


## Requirements

- Python 3.12
- PyTorch 2.14.1 with CUDA 13.0
- PyTorch Geometric 2.8.0.post1 (GCN and ARMAConv)
- NumPy, pandas, Matplotlib, Jupyter (IPython, ipykernel)
- nbconvert for `run_notebooks.sh`, torchinfo (optional) for the model summary

The results in the thesis were computed on one NVIDIA RTX A6000 with 47.39 GiB of memory.


## References

- T. N. Kipf and M. Welling. Semi-Supervised Classification with Graph Convolutional Networks. ICLR, 2017.
- F. M. Bianchi et al. Graph Neural Networks With Convolutional ARMA Filters. IEEE Transactions on
  Pattern Analysis and Machine Intelligence 44.7 (2022), pp. 3496-3507. doi: 10.1109/TPAMI.2021.3054830
- Z. Wu et al. Graph WaveNet for Deep Spatial-Temporal Graph Modeling. IJCAI, 2019, pp. 1907-1913.
  doi: 10.24963/ijcai.2019/264
- H. Liu et al. Spatio-Temporal Adaptive Embedding Makes Vanilla Transformer SOTA for Traffic
  Forecasting. CIKM, 2023, pp. 4125-4129. doi: 10.1145/3583780.3615160
- A. Schmidt et al. Graph Neural Network Surrogates to Leverage Mechanistic Expert Knowledge towards
  Reliable and Immediate Pandemic Response. Scientific Reports 16, 6361 (2026).
  doi: 10.1038/s41598-026-39431-5
- M. J. Kühn et al. Assessment of Effective Mitigation and Prediction of the Spread of SARS-CoV-2 in
  Germany Using Demographic Information and Spatial Resolution. Mathematical Biosciences 339, 108648
  (2021). doi: 10.1016/j.mbs.2021.108648
- MEmilio: A High Performance Modular EpideMIcs simuLatIOn Software for Multi-Scale and Comparative
  Simulations of Infectious Disease Dynamics. 2026. arXiv: 2602.11381
