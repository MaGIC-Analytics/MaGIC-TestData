"""Write the HDF5 targets of scrnaseq/pipeline/matrices/ (h5py, numpy, scipy, anndata).

Usage: python -B make_hdf5_fixtures.py OUTPUT_ROOT

Runs in the Python tier image (see make_hdf5_fixtures.sh). The counts come from
fixture_data.py, the same module the text generator uses. Writes:

  matrices/PRJ042_S01.filtered_feature_bc_matrix.h5   10x HDF5 (feature-barcode matrix layout)
  matrices/PRJ042_S01.raw_feature_bc_matrix.h5        the same cells plus background barcodes
  matrices/PRJ042_P01.filtered_feature_bc_matrix.h5   the hashed pool: genes, surface proteins, hashtags
  matrices/PRJ042_S04.h5ad                            per-sample AnnData, counts in X

Datasets and groups are written without creation times, so repeated runs give identical
bytes.
"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fixture_data as fd  # noqa: E402

import anndata  # noqa: E402
import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

ROOT = Path(sys.argv[1])


def fixed(values, width):
    """Fixed-length byte strings, as the 10x layout stores them (|S34 barcodes, |S256 rest)."""
    return np.array([v.encode("ascii") for v in values], dtype=f"S{width}")


FEATURE_REF = {f[0]: f for f in fd.FEATURE_REFERENCE}
HASHTAGS = set(fd.HTO_IDS)


def write_10x_h5(rel, library_id, barcodes, features, counts):
    """10x feature-barcode HDF5 in the layout Cell Ranger 11 writes: root attributes,
    /matrix holding a features x barcodes matrix in CSC form, and /matrix/features with one
    dataset per tag key. With feature-barcode features (surface proteins, hashtags) the tag
    keys are genome, read, pattern, sequence and hashtag; for genes only, genome alone. The
    metrics_json dataset is not written."""
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    cells_by_features = sp.csr_matrix(np.array(counts, dtype=np.int32))
    cells_by_features.sort_indices()
    kw = {"track_times": False}
    gex = [x[2] == "Gene Expression" for x in features]
    tags = {"genome": [fd.REFERENCE_NAME if g else "" for g in gex]}
    if not all(gex):
        ref = [FEATURE_REF.get(x[0]) for x in features]
        tags["read"] = [r[2] if r else "" for r in ref]
        tags["pattern"] = [r[3] if r else "" for r in ref]
        tags["sequence"] = [r[4] if r else "" for r in ref]
        tags["hashtag"] = ["True" if x[0] in HASHTAGS else "" for x in features]
    with h5py.File(path, "w", track_order=False) as f:
        f.attrs["chemistry_description"] = "Single Cell 3' v3 (polyA)"
        f.attrs["filetype"] = "matrix"
        f.attrs["library_ids"] = fixed([library_id], 256)
        f.attrs["original_gem_groups"] = np.array([1], dtype=np.int64)
        f.attrs["software_version"] = "11.0.0"
        f.attrs["version"] = np.int64(2)
        m = f.create_group("matrix", track_order=False)
        m.create_dataset("barcodes", data=fixed(barcodes, 34), **kw)
        # CSR of cells x features is CSC of features x cells
        m.create_dataset("data", data=cells_by_features.data.astype(np.int32), **kw)
        m.create_dataset("indices", data=cells_by_features.indices.astype(np.int64), **kw)
        m.create_dataset("indptr", data=cells_by_features.indptr.astype(np.int64), **kw)
        m.create_dataset("shape", data=np.array([len(features), len(barcodes)], dtype=np.int32), **kw)
        g = m.create_group("features", track_order=False)
        g.create_dataset("_all_tag_keys", data=fixed(list(tags), 256), **kw)
        g.create_dataset("feature_type", data=fixed([x[2] for x in features], 256), **kw)
        g.create_dataset("id", data=fixed([x[0] for x in features], 256), **kw)
        g.create_dataset("name", data=fixed([x[1] for x in features], 256), **kw)
        for key, values in tags.items():
            g.create_dataset(key, data=fixed(values, 256), **kw)
    print(rel)


def write_h5ad(rel, barcodes, features, counts):
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    x = sp.csr_matrix(np.array(counts, dtype=np.float32))
    obs = pd.DataFrame(index=pd.Index(barcodes, name="barcode"))
    var = pd.DataFrame(
        {"gene_symbol": [f[1] for f in features], "feature_type": [f[2] for f in features]},
        index=pd.Index([f[0] for f in features], name="gene_id"),
    )
    anndata.AnnData(X=x, obs=obs, var=var).write_h5ad(path)
    print(rel)


def main():
    write_10x_h5("matrices/PRJ042_S01.filtered_feature_bc_matrix.h5", "PRJ042_S01",
                 *fd.tenx_sample("PRJ042_S01", 12))
    write_10x_h5("matrices/PRJ042_S01.raw_feature_bc_matrix.h5", "PRJ042_S01",
                 *fd.tenx_raw("PRJ042_S01", 12, 12))
    write_10x_h5("matrices/PRJ042_P01.filtered_feature_bc_matrix.h5", "PRJ042_P01",
                 *fd.hashed_pool("PRJ042_P01", 18))
    write_h5ad("matrices/PRJ042_S04.h5ad", *fd.tenx_sample("PRJ042_S04", 12))


if __name__ == "__main__":
    main()
