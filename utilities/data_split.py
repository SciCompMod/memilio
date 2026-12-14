"""Create reproducible sample indices with disjoint mobility matrix groups.

Example:
    python split_mobilitaetsgruppen.py /path/to/dataset.pickle \
        --q 5 --mobility-dir /path/to/data/Germany/gen_mobility_new_dataset_3 \
        --output split_indices.npz

The pickle file contains a dictionary with at least `inputs` and `labels`.
The mobility matrices are stored separately as mobility_nr_0.txt,
mobility_nr_5.txt, mobility_nr_10.txt, and so on. The code assumes that every
q consecutive samples share the same matrix. Sample and matrix group indices
are zero-based.
"""

import argparse
import os
import pickle

import numpy as np


def split_by_mobility(n_samples, q=5, train_ratio=0.8, val_ratio=0.1, seed=42):
    """Split matrix groups and return the corresponding original sample indices."""
    if not isinstance(n_samples, (int, np.integer)) or n_samples < 0:
        raise ValueError("n_samples muss eine nichtnegative ganze Zahl sein.")
    if not isinstance(q, (int, np.integer)) or q <= 0:
        raise ValueError("q muss eine positive ganze Zahl sein.")
    if not (0 < train_ratio < 1 and 0 < val_ratio < 1):
        raise ValueError("train_ratio und val_ratio muessen zwischen 0 und 1 liegen.")
    if train_ratio + val_ratio >= 1:
        raise ValueError("Fuer den Testdatensatz muss ein positiver Anteil bleiben.")

    # The Python index i corresponds to the mathematical index k = i + 1.
    # Accordingly, i // q corresponds to the matrix index ceil(k / q) - 1.
    matrix_id_per_sample = np.arange(n_samples, dtype=np.int64) // q
    matrix_ids = np.unique(matrix_id_per_sample)
    n_matrices = len(matrix_ids)

    if n_matrices < 3:
        raise ValueError("Mindestens drei Matrixgruppen sind fuer drei Splits noetig.")

    shuffled = np.random.default_rng(seed).permutation(matrix_ids)

    # Ensure each split contains at least one matrix group, even for small datasets.
    n_train = min(max(int(train_ratio * n_matrices), 1), n_matrices - 2)
    n_val = min(max(int(val_ratio * n_matrices), 1), n_matrices - n_train - 1)

    train_matrix_ids = shuffled[:n_train]
    val_matrix_ids = shuffled[n_train:n_train + n_val]
    test_matrix_ids = shuffled[n_train + n_val:]

    def samples_for(ids):
        return np.flatnonzero(np.isin(matrix_id_per_sample, ids))

    return {
        "train_idx": samples_for(train_matrix_ids),
        "val_idx": samples_for(val_matrix_ids),
        "test_idx": samples_for(test_matrix_ids),
        "matrix_id_per_sample": matrix_id_per_sample,
        # The file number is the group's first sample index, not its group ID.
        "matrix_file_nr_per_sample": matrix_id_per_sample * q,
        "train_matrix_ids": train_matrix_ids,
        "val_matrix_ids": val_matrix_ids,
        "test_matrix_ids": test_matrix_ids,
        "train_matrix_file_nrs": train_matrix_ids * q,
        "val_matrix_file_nrs": val_matrix_ids * q,
        "test_matrix_file_nrs": test_matrix_ids * q,
        "q": np.array(q, dtype=np.int64),
        "seed": np.array(seed, dtype=np.int64),
        "n_samples": np.array(n_samples, dtype=np.int64),
    }


def mobility_path(mobility_dir, sample_index, q=5):
    """Return the matrix path for an original zero-based sample index."""
    if not isinstance(sample_index, (int, np.integer)) or sample_index < 0:
        raise ValueError("sample_index muss eine nichtnegative ganze Zahl sein.")
    if not isinstance(q, (int, np.integer)) or q <= 0:
        raise ValueError("q muss eine positive ganze Zahl sein.")
    file_nr = (int(sample_index) // int(q)) * int(q)
    return os.path.join(mobility_dir, f"mobility_nr_{file_nr}.txt")


def load_mobility_matrix(mobility_dir, sample_index, q=5, expected_nodes=None):
    """Load the text matrix associated with the original sample index."""
    path = mobility_path(mobility_dir, sample_index, q)
    matrix = np.loadtxt(path)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError(f"{path} enthaelt keine quadratische Matrix: {matrix.shape}")
    if expected_nodes is not None and matrix.shape != (expected_nodes, expected_nodes):
        raise ValueError(
            f"{path}: Form {matrix.shape}, erwartet ({expected_nodes}, {expected_nodes})."
        )
    return matrix


def missing_mobility_files(mobility_dir, split):
    """List the matrix files required by the split that do not exist."""
    q = int(split["q"])
    matrix_ids = np.unique(split["matrix_id_per_sample"])
    paths = (mobility_path(mobility_dir, int(matrix_id) * q, q) for matrix_id in matrix_ids)
    return [path for path in paths if not os.path.isfile(path)]


def load_dataset(path):
    """Load the dataset and check the lengths of its known sample fields."""
    with open(path, "rb") as file:
        data = pickle.load(file)

    if not isinstance(data, dict):
        raise ValueError("Die Pickle-Datei muss ein Dictionary enthalten.")
    if "inputs" not in data or "labels" not in data:
        raise ValueError("Das Dictionary muss 'inputs' und 'labels' enthalten.")

    n_samples = len(data["inputs"])
    for key in ("labels", "damping_day", "damping_coeff", "contact_matrix"):
        if key in data and len(data[key]) != n_samples:
            raise ValueError(f"'{key}' enthaelt nicht genau {n_samples} Samples.")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", help="Pfad zur Pickle-Datei")
    parser.add_argument("--q", type=int, default=5, help="Samples je Matrix")
    parser.add_argument("--train-ratio", type=float, default=0.8)
    parser.add_argument("--val-ratio", type=float, default=0.1)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--mobility-dir",
        help="Optional: Ordner mit mobility_nr_*.txt auf Vollstaendigkeit pruefen",
    )
    parser.add_argument("--output", default="split_indices.npz")
    args = parser.parse_args()

    if args.mobility_dir is not None and not os.path.isdir(args.mobility_dir):
        raise NotADirectoryError(f"Mobilitaetsordner nicht gefunden: {args.mobility_dir}")

    data = load_dataset(args.dataset)
    split = split_by_mobility(
        len(data["inputs"]), args.q, args.train_ratio, args.val_ratio, args.seed
    )

    if args.mobility_dir is not None:
        missing = missing_mobility_files(args.mobility_dir, split)
        if missing:
            preview = "\n".join(str(path) for path in missing[:5])
            raise FileNotFoundError(
                f"{len(missing)} Matrixdatei(en) fehlen; Beispiele:\n{preview}"
            )
        print("Alle benoetigten Matrixdateien sind vorhanden.")

    print(f"Samples: {len(data['inputs'])}")
    for name in ("train", "val", "test"):
        print(
            f"{name:5s}: {len(split[name + '_idx']):5d} Samples, "
            f"{len(split[name + '_matrix_ids']):4d} Matrizen"
        )

    # Use exclusive creation mode to prevent accidental overwriting.
    with open(args.output, "xb") as output:
        np.savez(output, **split)
    print(f"Indizes gespeichert: {args.output}")


if __name__ == "__main__":
    main()
