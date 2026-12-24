"""Train a tiny synthetic CellTypist model with celltypist.train() and write it as a .pkl.

Usage: python -B make_celltypist_model.py OUTPUT_PKL

Runs in an image that has celltypist (see make_celltypist_model.sh). The genes and labels
are those of the synthetic SingleR reference (make_singler_reference.R): the features are the
gene IDs of the placeholder reference (PHG0001 to PHG0008, PHTG0001) and the synthetic marker
genes PHS0001 to PHS0024; the model's labels are the three label.main values. The cells are
drawn as six groups, one per label.fine value, each marked by one of GENE1 to GENE6, three
synthetic genes of its own and two of its main label, so that a main label covers two
distinct profiles as it does in the reference. 30 synthetic cells per group, counts drawn from
one seeded stream (seed 42), normalised to 10,000 counts per cell and log1p-transformed, as
celltypist.train() expects.

The model's "date" field is a fixed text: celltypist.train() otherwise writes the time of
training into the pickle, and two runs would differ in that field only.
"""

import sys

import anndata
import celltypist
import numpy as np
import pandas as pd

SEED = 42
CELLS_PER_GROUP = 30

FINE_TO_MAIN = {
    "Naive B cells": "B cells",
    "Memory B cells": "B cells",
    "Classical monocytes": "Monocytes",
    "Non-classical monocytes": "Monocytes",
    "CD4+ T cells": "T cells",
    "CD8+ T cells": "T cells",
}
FINE = list(FINE_TO_MAIN)
MAIN = list(dict.fromkeys(FINE_TO_MAIN.values()))
PLACEHOLDER_GENES = [f"PHG{i:04d}" for i in range(1, 9)] + ["PHTG0001"]
SYNTHETIC_GENES = [f"PHS{i:04d}" for i in range(1, 25)]
GENES = PLACEHOLDER_GENES + SYNTHETIC_GENES


def means(fine_label):
    """Mean count of every gene for cells of one fine group."""
    m = np.full(len(GENES), 2.0)
    i = FINE.index(fine_label)
    m[GENES.index(f"PHG{i + 1:04d}")] = 20.0
    for g in SYNTHETIC_GENES[3 * i:3 * i + 3]:
        m[GENES.index(g)] = 30.0
    j = MAIN.index(FINE_TO_MAIN[fine_label])
    for g in SYNTHETIC_GENES[18 + 2 * j:18 + 2 * j + 2]:
        m[GENES.index(g)] = 15.0
    return m


def main():
    out = sys.argv[1]
    np.random.seed(SEED)  # celltypist draws from the global stream on its sampling paths
    rng = np.random.default_rng(SEED)
    groups = [f for f in FINE for _ in range(CELLS_PER_GROUP)]
    counts = np.vstack([rng.poisson(means(f)) for f in groups]).astype(np.float64)
    counts[counts.sum(axis=1) == 0, 0] = 1.0
    norm = np.log1p(counts / counts.sum(axis=1, keepdims=True) * 1e4)
    adata = anndata.AnnData(
        X=norm.astype(np.float32),
        obs=pd.DataFrame({"label": [FINE_TO_MAIN[f] for f in groups]},
                         index=[f"cell{n:03d}" for n in range(len(groups))]),
        var=pd.DataFrame(index=GENES),
    )
    model = celltypist.train(adata, labels="label", feature_selection=False, n_jobs=1,
                             solver="lbfgs", max_iter=200, use_SGD=False, use_GPU=False,
                             check_expression=True, random_state=SEED,
                             date="undated (synthetic)", details="synthetic test model",
                             url="", source="", version="")
    model.write(out)
    print(out)


if __name__ == "__main__":
    main()
