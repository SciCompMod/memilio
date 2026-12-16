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
import argparse
import contextlib
import importlib.util
import io
import json
import pickle
import tempfile
import unittest
from pathlib import Path

import numpy as np

from memilio.surrogatemodel.abm_gnn import data_generation as dg

HAS_TORCH = all(importlib.util.find_spec(name) is not None
                for name in ("torch", "torch_geometric"))


def write_run(directory, scenario, replicate, num_regions=3, num_days=8):
    """Write a small synthetic run in the format of the C++ generator."""
    run = Path(directory) / f"scenario_{scenario}_seed_{replicate}"
    run.mkdir(parents=True)
    rng = np.random.default_rng(scenario * 100 + replicate)
    (run / "global_features.csv").write_text(
        "run_id,scenario_id,replicate_id,num_regions,num_days,transmission_scale,contact_rate_work,"
        "contact_rate_school,contact_rate_social,contact_rate_shop,lockdown_day,lockdown_strength\n"
        f"{scenario * 100000 + replicate},{scenario},{replicate},{num_regions},{num_days},"
        f"1.5,15,15,10,15,4,0.5\n")
    rows = ["run_id,day,aggregation,region,age_group,infection_state,count"]
    for day in range(num_days + 1):
        for region in range(num_regions):
            for age in range(dg.NUM_AGE_GROUPS):
                for state in dg.STATES:
                    rows.append(
                        f"0,{day},home,{region},{age},{state},{rng.integers(0, 20)}")
    (run / "node_state.csv").write_text("\n".join(rows) + "\n")
    (run / "region_features.csv").write_text(
        "run_id,scenario_id,region,households,population,age_group_0,age_group_1,age_group_2,age_group_3\n"
        + "".join(f"0,{scenario},{r},10,{20 + r},5,5,5,{5 + r}\n" for r in range(num_regions)))
    (run / "location_features.csv").write_text(
        "run_id,day,region,location_type,num_locations,capacity\n"
        + "".join(f"0,0,{r},{t},1,100\n" for r in range(num_regions)
                  for t in ("Home", "SocialEvent", "Work", "Office")))
    (run / "edge_features.csv").write_text(
        "run_id,src_region,dst_region,purpose,age_group,count\n"
        "0,0,0,shop,2,4\n0,0,1,work,2,3\n0,1,2,work,3,2\n0,2,2,social,1,5\n")


class TestDataGeneration(unittest.TestCase):

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.root = Path(self.directory.name)
        for scenario in (0, 1, 2):
            for replicate in (1, 2):
                write_run(self.root, scenario, replicate)
        self.data = dg.build_dataset([self.root], input_days=2, target_start_day=2,
                                     target_horizon=4, validation=[1], calibration=[2],
                                     workers=1)

    def tearDown(self):
        self.directory.cleanup()

    def test_parse_ids(self):
        self.assertEqual(dg.parse_ids("0-2,5"), [0, 1, 2, 5])

    def test_shapes_and_splits(self):
        self.assertEqual(self.data["node_history"].shape, (6, 3, 2, 32))
        self.assertEqual(self.data["node_static"].shape, (6, 3, 7 + 2 * 7))
        self.assertEqual(self.data["targets"].shape, (6, 4, 3, 8))
        self.assertEqual(self.data["interventions"].shape, (6, 4, 7))
        self.assertEqual(self.data["split_indices"],
                         {"train": [0, 1], "validation": [2, 3], "calibration": [4, 5], "test": []})
        # Pairs (0,0), (0,1), (1,2), (2,2): two self loops and two edges in both directions.
        self.assertEqual(self.data["edge_index"][0].tolist(),
                         [[0, 0, 1, 1, 2, 2], [0, 1, 0, 2, 1, 2]])
        self.assertEqual(self.data["edge_attr"][0].shape, (6, 14))

    def test_values(self):
        run = dg.read_run(self.root / "scenario_0_seed_1", 2, 2, 4)
        np.testing.assert_allclose(np.expm1(run["residual_base_log"]),
                                   np.expm1(run["node_history"][:, -1]
                                            ).reshape(3, 4, 8).sum(1),
                                   rtol=1e-5)
        # SocialEvent of old data is mapped to Recreation, Office is ignored.
        recreation = 3 + dg.NUM_AGE_GROUPS + 2 * \
            dg.LOCATION_TYPES.index("Recreation")
        self.assertAlmostEqual(
            run["node_static"][0, recreation], np.log1p(1.0), places=6)
        np.testing.assert_allclose(run["interventions"][:, 1], [0, 0, 1, 1])
        np.testing.assert_allclose(run["scenario_features"], [
                                   1.5, 0.5, 0.5, 0.5, 0.5])

    def test_aggregate(self):
        aggregate = dg.aggregate_replicates(self.data, min_replicates=2)
        self.assertEqual(aggregate["target_mean"].shape, (3, 4, 3, 8))
        self.assertEqual(aggregate["target_quantiles"].shape, (3, 3, 4, 3, 8))
        mean = np.expm1(self.data["targets"][:2].astype(np.float64)).mean(0)
        np.testing.assert_allclose(
            np.expm1(aggregate["target_mean"][0]), mean, rtol=1e-5)
        self.assertEqual(aggregate["split_indices"]["validation"], [1])


@unittest.skipUnless(HAS_TORCH, "requires torch and torch_geometric")
class TestTraining(unittest.TestCase):

    def test_train_evaluate_calibrate(self):
        from memilio.surrogatemodel.abm_gnn import evaluate_and_train as et
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for scenario in (0, 1, 2):
                for replicate in (1, 2):
                    write_run(root / "raw", scenario, replicate)
            data = dg.build_dataset([root / "raw"], 2, 2, 4, validation=[1], calibration=[2],
                                    workers=1)
            with open(root / "data.pkl", "wb") as file:
                pickle.dump(data, file)
            for task, decoder, spatial in (("point", "horizon_transformer", "nnconv"),
                                           ("point", "mlp", "transformer"),
                                           ("quantile", "mlp", "gps")):
                run = root / f"{task}_{spatial}"
                args = argparse.Namespace(
                    dataset_file=str(root / "data.pkl"), output_dir=str(run),
                    target_key="targets", task=task, decoder=decoder, spatial_encoder=spatial,
                    hidden_channels=8, num_layers=1, attention_heads=2, dropout=0.0,
                    batch_size=2, grad_accum_steps=1, epochs=2, early_stopping_patience=5,
                    learning_rate=1e-3, weight_decay=0.0, grad_clip=1.0, median_wape_weight=0.25,
                    active_loss_weight=0.5, national_loss_weight=0.5, seed=1, device="cpu",
                    evaluate_splits="validation,calibration", save_predictions=True)
                with contextlib.redirect_stdout(io.StringIO()):
                    et.train(args)
                summary = json.loads((run / "summary.json").read_text())
                key = "wape" if task == "point" else "median_wape"
                self.assertTrue(np.isfinite(
                    summary["split_metrics"]["validation"][key]))
            run = root / "quantile_gps"
            prediction = np.load(
                run / "validation_predictions.npz")["prediction"]
            self.assertEqual(prediction.shape, (2, 4, 3, 3, 8))
            self.assertTrue(np.all(np.diff(prediction, axis=-2) >= 0))
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                et.calibrate(argparse.Namespace(
                    calibration_predictions=str(
                        run / "calibration_predictions.npz"),
                    evaluation_predictions=str(
                        run / "validation_predictions.npz"),
                    alpha=0.2))
            calibration = json.loads(output.getvalue())
            self.assertEqual(len(calibration["corrections"]), 8)
            self.assertIn("coverage_p10_p90", calibration["calibrated"])
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                et.references(argparse.Namespace(dataset_file=str(root / "data.pkl"),
                                                 target_key="targets", split="validation"))
            self.assertEqual(set(json.loads(output.getvalue())),
                             {"persistence", "replicate_mean_loo", "split_half_noise_of_mean"})


if __name__ == '__main__':
    unittest.main()
