"""Write the synthetic bundle PRJ042.mock_py_gpu (manifest schema 1.1).

Usage: python -I make_py_bundle.py <bundles directory>

Runs in the Python tier image (anndata, numpy, pandas, scipy). Writes
<bundles directory>/PRJ042.mock_py_gpu/ with:
  data/PRJ042.h5ad                 60 cells x 12 genes, fixed seed: CSR float32 counts in X,
                                   obs cluster (categorical c1..c3) and n_counts (int64),
                                   var gene_symbol, obsm X_umap (60 x 2)
  tables/PRJ042.cluster_sizes.tsv  cells per cluster
  manifest.json                    module mock_py_gpu, two artifacts, status ok
Every value is synthetic. Repeated runs give the same files.
"""

import json
import sys
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

out = Path(sys.argv[1]) / "PRJ042.mock_py_gpu"
(out / "data").mkdir(parents=True, exist_ok=True)
(out / "tables").mkdir(parents=True, exist_ok=True)

rng = np.random.default_rng(42)
n_obs, n_var, clusters = 60, 12, ["c1", "c2", "c3"]
cluster = np.array(clusters)[np.arange(n_obs) % 3]
# each cluster expresses its own block of four genes more strongly
rate = np.ones((n_obs, n_var))
for k, name in enumerate(clusters):
    rate[np.ix_(cluster == name, range(4 * k, 4 * k + 4))] = 4.0
dense = rng.poisson(rate).astype(np.float32)
centres = {"c1": (-2.0, 0.0), "c2": (2.0, 0.0), "c3": (0.0, 2.5)}
umap = np.array([centres[c] for c in cluster]) + rng.normal(scale=0.5, size=(n_obs, 2))

obs = pd.DataFrame(
    {
        "cluster": pd.Categorical(cluster, categories=clusters),
        "n_counts": dense.sum(axis=1).astype(np.int64),
    },
    index=pd.Index([f"PRJ042_S01_C{i:02d}" for i in range(1, n_obs + 1)]),
)
var = pd.DataFrame(
    {"gene_symbol": [f"Sym{j}" for j in range(1, n_var + 1)]},
    index=pd.Index([f"GENE{j:02d}" for j in range(1, n_var + 1)]),
)
adata = anndata.AnnData(X=sp.csr_matrix(dense), obs=obs, var=var, obsm={"X_umap": umap})
adata.write_h5ad(out / "data" / "PRJ042.h5ad")

sizes = obs["cluster"].value_counts().reindex(clusters)
with open(out / "tables" / "PRJ042.cluster_sizes.tsv", "w", encoding="utf-8") as fh:
    fh.write("cluster\tn_cells\n")
    for name, n in sizes.items():
        fh.write(f"{name}\t{int(n)}\n")


def artifact(aid, atype, fmt, path, kind, title, caption):
    return {"id": aid, "type": atype, "format": fmt, "path": path, "section": "single_cell",
            "kind": kind, "contrast_id": None, "title": title, "caption": caption}


manifest = {
    "schema_version": "1.1",
    "module": "mock_py_gpu",
    "analysis_id": "PRJ042",
    "status": "ok",
    "status_reason": None,
    "params": {"seed": 42},
    "artifacts": [
        artifact("mock_py_gpu.checkpoint", "data", "h5ad", "data/PRJ042.h5ad", "checkpoint",
                 "AnnData checkpoint", "Synthetic counts, clusters and a two-dimensional embedding."),
        artifact("mock_py_gpu.cluster_sizes", "table", "tsv", "tables/PRJ042.cluster_sizes.tsv",
                 "cluster_sizes", "Cells per cluster", "Number of cells in each cluster."),
    ],
    "metrics": {"n_cells": n_obs, "n_genes": n_var},
    "warnings": [],
}
(out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
