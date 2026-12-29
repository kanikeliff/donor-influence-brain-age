"""Step 2: sum counts per (donor, cell type) so each donor becomes a few rows."""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

CELL_TYPES = ["OPC", "astrocyte", "oligodendrocyte", "microglia"]  # glia: present in every region
CHUNK = 50_000      # nuclei read at a time, so a laptop never loads the whole matrix


def is_flagged(obs, col):
    if col not in obs:
        return pd.Series(False, index=obs.index)
    return obs[col].astype(str).isin(["True", "1", "1.0"])


def pseudobulk(path):
    adata = ad.read_h5ad(path, backed="r")
    obs = adata.obs

    keep = obs["annotation_class"].astype(str).isin(CELL_TYPES)
    keep &= ~is_flagged(obs, "ctp_outlier_donor")
    keep &= ~is_flagged(obs, "gex_outlier_donor")
    if "metadata_exclusion_donor" in obs:
        keep &= obs["metadata_exclusion_donor"].isna()
    keep = keep.to_numpy()

    group = (obs["donor_internal_id"].astype(str) + "|" + obs["annotation_class"].astype(str)).to_numpy()
    labels = sorted(set(group[keep]))
    index_of = {g: i for i, g in enumerate(labels)}

    # sum counts into one row per group
    sums = np.zeros((len(labels), adata.n_vars), dtype=np.float64)
    n_cells = np.zeros(len(labels), dtype=np.int64)
    start = 0
    for X, _, _ in adata.chunked_X(CHUNK):
        stop = start + X.shape[0]
        rows = np.arange(start, stop)
        sel = keep[start:stop]
        if sel.any():
            cols = np.array([index_of[g] for g in group[rows[sel]]])
            # indicator matrix (groups x cells) times counts (cells x genes)
            ind = sp.csr_matrix(
                (np.ones(sel.sum()), (cols, np.arange(sel.sum()))),
                shape=(len(labels), int(sel.sum())),
            )
            sums += np.asarray((ind @ sp.csr_matrix(X)[sel]).todense())
            np.add.at(n_cells, cols, 1)
        start = stop
        print(f"  {stop:,} / {adata.n_obs:,} nuclei", end="\r")
    print()

    meta_cols = [c for c in ["age", "sex", "village", "brain_region_abbreviation",
                             "pmi_hr", "ph", "rqs"] if c in obs]
    per_donor = obs.drop_duplicates("donor_internal_id").set_index(
        obs.drop_duplicates("donor_internal_id")["donor_internal_id"].astype(str))[meta_cols]

    meta = pd.DataFrame({
        "donor": [g.split("|")[0] for g in labels],
        "cell_type": [g.split("|")[1] for g in labels],
        "n_cells": n_cells,
    })
    meta = meta.join(per_donor, on="donor")
    return ad.AnnData(sums.astype("float32"), obs=meta, var=adata.var.copy())


if __name__ == "__main__":
    parts = []
    for path in sys.argv[1:]:
        print(path)
        parts.append(pseudobulk(path))

    pb = ad.concat(parts, join="outer", fill_value=0.0, index_unique=None)
    pb.obs_names = pb.obs["donor"].astype(str) + "|" + pb.obs["cell_type"].astype(str)
    pb.write_h5ad("pseudobulk.h5ad")

    meta = pb.obs
    print(f"\nrows (donor x cell type): {pb.n_obs}   genes: {pb.n_vars:,}")
    print(f"donors: {meta['donor'].nunique()}   ages {meta['age'].min():.0f}-{meta['age'].max():.0f}")
    print(meta.groupby("cell_type")["n_cells"].describe()[["count", "min", "50%", "max"]].round(0).to_string())
    print("\nsaved: pseudobulk.h5ad")
