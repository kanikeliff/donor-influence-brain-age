"""
Build donor x cell-type pseudobulk from the village files.

Usage:
    python 02_pseudobulk.py data\\*.h5ad

Two passes:
  1. Read metadata only, decide which donors to keep and -- when a
     donor appears in more than one village file -- which file to
     take it from (the one where it has the most nuclei).
  2. Read the count matrix in chunks and sum raw counts per
     (donor, cell type).

Writes pseudobulk.h5ad: one row per donor x cell type, raw summed
counts in X, donor metadata in obs. Normalisation happens in the
model script, not here, so the counts stay auditable.
"""

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

# ---------------------------------------------------------------- config

# Three glial types plus one neuronal type. The neurons are a control:
# if a shared donor-level residual shows up in neurons too, that points
# away from a glia-specific process and towards something systemic or
# technical.
CELL_TYPES = [
    "OPC",
    "astrocyte",
    "oligodendrocyte",
    "DFC_glut",
]

# Ages at or above this are censored in the published metadata (the
# exact age is withheld), so they cannot be used as a regression target.
AGE_CAP = 90

# A pseudobulk profile built from a handful of nuclei is mostly noise.
MIN_NUCLEI = 20

# Nuclei read per chunk. Lower this if memory is tight.
CHUNK = 50_000

FLAG_COLS = [
    "ctp_outlier_donor",
    "gex_outlier_donor",
    "metadata_exclusion_donor",
]

# Donor-level metadata to carry through. Anything missing is skipped.
# Split by type: the village files store some of these as mixed-type
# object columns (numbers alongside strings for missing values), which
# h5ad cannot write, so each column is coerced before saving.
NUMERIC_META = ["age", "pmi_hr", "ph", "rqs", "bmi", "apoe_score"]
STRING_META = [
    "sex",
    "smoking_status",
    "apoe_status",
    "village",
    "brain_region_abbreviation",
]
DONOR_META = NUMERIC_META + STRING_META


def sanitise_obs(obs):
    """Give every column a dtype h5ad can store.

    Numeric fields become float with NaN for anything unparseable (the
    files use strings such as 'NA' or 'unknown' for missing values);
    everything else becomes a string. Reports what it could not parse so
    silent data loss is visible.
    """
    obs = obs.copy()
    for c in obs.columns:
        if c in NUMERIC_META:
            before = obs[c].notna().sum()
            obs[c] = pd.to_numeric(obs[c], errors="coerce")
            lost = before - obs[c].notna().sum()
            if lost:
                print(f"  {c}: {lost} values could not be read as numbers -> NaN")
        elif obs[c].dtype == object or str(obs[c].dtype) == "category":
            obs[c] = obs[c].astype(str)
    return obs


def as_flag(series):
    """Flag columns arrive as booleans, 0/1, or the strings True/False."""
    s = series.astype(str).str.strip().str.lower()
    return s.isin({"true", "1", "yes", "t"})


# ------------------------------------------------------------ first pass


def scan(paths):
    """Return (keep, assignment): donors to use, and the file for each."""
    rows = []
    for p in paths:
        print(f"  scanning {Path(p).name}", file=sys.stderr)
        a = ad.read_h5ad(p, backed="r")
        obs = a.obs

        cols = ["donor_internal_id"] + [c for c in DONOR_META if c in obs.columns]
        cols += [c for c in FLAG_COLS if c in obs.columns]
        per_donor = obs[cols].drop_duplicates(subset="donor_internal_id").copy()

        # nuclei in this file, overall and in the cell types we want
        per_donor["nuclei"] = (
            obs.groupby("donor_internal_id", observed=True)
            .size()
            .reindex(per_donor["donor_internal_id"])
            .to_numpy()
        )
        per_donor["file"] = p
        rows.append(per_donor)
        a.file.close()

    allrows = pd.concat(rows, ignore_index=True)

    # drop flagged donors
    flagged = pd.Series(False, index=allrows.index)
    for c in FLAG_COLS:
        if c in allrows.columns:
            flagged |= as_flag(allrows[c])
    n_flagged = allrows.loc[flagged, "donor_internal_id"].nunique()
    allrows = allrows[~flagged]

    # drop censored ages
    censored = allrows["age"] >= AGE_CAP
    n_censored = allrows.loc[censored, "donor_internal_id"].nunique()
    allrows = allrows[~censored]

    # one file per donor: the one where the donor has the most nuclei
    allrows = allrows.sort_values("nuclei", ascending=False)
    keep = allrows.drop_duplicates(subset="donor_internal_id", keep="first")
    n_dup = len(allrows) - len(keep)

    print(f"\ndropped, flagged:          {n_flagged} donors")
    print(f"dropped, age >= {AGE_CAP}:       {n_censored} donors")
    print(f"dropped, duplicate rows:   {n_dup}")
    print(f"donors kept:               {len(keep)}")
    print(f"age range:                 {keep['age'].min():.0f} to {keep['age'].max():.0f}")
    print(f"median age:                {keep['age'].median():.0f}")

    assignment = dict(zip(keep["donor_internal_id"], keep["file"]))
    return keep.set_index("donor_internal_id"), assignment


# ----------------------------------------------------------- second pass


def common_genes(paths):
    """Genes present in every file, in the first file's order."""
    sets, first = [], None
    for p in paths:
        a = ad.read_h5ad(p, backed="r")
        names = a.var_names.to_numpy()
        a.file.close()
        if first is None:
            first = names
        sets.append(set(names))
        print(f"  {Path(p).name}: {len(names):,} genes", file=sys.stderr)

    shared = set.intersection(*sets)
    canonical = np.array([g for g in first if g in shared])
    print(f"  shared by all files: {len(canonical):,} genes", file=sys.stderr)
    if len(canonical) < 10_000:
        sys.exit(
            f"only {len(canonical)} genes shared across the files -- "
            "check that they use the same gene annotation"
        )
    return canonical


def pseudobulk_file(path, donors_here, canonical):
    """Sum raw counts per (donor, cell type) for one file, in chunks.

    Returns the matrix with its columns reordered to `canonical`, so
    files with different gene orders or extra genes can be pooled.
    """
    a = ad.read_h5ad(path, backed="r")
    obs = a.obs

    # map this file's columns onto the canonical gene order
    col = pd.Index(a.var_names).get_indexer(canonical)
    if (col < 0).any():
        a.file.close()
        sys.exit(f"{Path(path).name} is missing genes it was expected to have")

    wanted = (
        obs["donor_internal_id"].isin(donors_here)
        & obs["annotation_class"].isin(CELL_TYPES)
    ).to_numpy()
    idx = np.flatnonzero(wanted)
    if idx.size == 0:
        a.file.close()
        return None, None

    labels = (
        obs["donor_internal_id"].astype(str)
        + "||"
        + obs["annotation_class"].astype(str)
    ).to_numpy()[idx]
    groups = pd.unique(labels)
    gpos = {g: i for i, g in enumerate(groups)}
    row_of = np.array([gpos[l] for l in labels], dtype=np.int64)

    total = np.zeros((len(groups), a.shape[1]), dtype=np.float64)
    counts = np.zeros(len(groups), dtype=np.int64)
    np.add.at(counts, row_of, 1)

    for start in range(0, idx.size, CHUNK):
        sl = idx[start : start + CHUNK]
        rows = row_of[start : start + CHUNK]
        X = a[sl].to_memory().X
        if not sp.issparse(X):
            X = sp.csr_matrix(X)
        # indicator matrix: (groups x cells in this chunk)
        ind = sp.csr_matrix(
            (
                np.ones(len(rows), dtype=np.float64),
                (rows, np.arange(len(rows))),
            ),
            shape=(len(groups), len(rows)),
        )
        total += np.asarray((ind @ X).todense())
        print(
            f"    {Path(path).name}: {min(start + CHUNK, idx.size):,}/{idx.size:,}",
            file=sys.stderr,
        )

    meta = pd.DataFrame(
        {
            "donor_internal_id": [g.split("||")[0] for g in groups],
            "cell_type": [g.split("||")[1] for g in groups],
            "n_nuclei": counts,
            "source_file": Path(path).name,
        }
    )
    a.file.close()
    return total[:, col], meta


def main(paths):
    print("pass 1: metadata\n", file=sys.stderr)
    donor_meta, assignment = scan(paths)

    print("\npass 1b: genes\n", file=sys.stderr)
    canonical = common_genes(paths)

    print("\npass 2: counts\n", file=sys.stderr)
    mats, metas = [], []
    for p in paths:
        donors_here = [d for d, f in assignment.items() if f == p]
        if not donors_here:
            print(f"  {Path(p).name}: no donors assigned, skipping", file=sys.stderr)
            continue

        M, meta = pseudobulk_file(p, donors_here, canonical)
        if M is not None:
            mats.append(M)
            metas.append(meta)

    X = np.vstack(mats)
    obs = pd.concat(metas, ignore_index=True)

    # attach donor metadata
    for c in DONOR_META:
        if c in donor_meta.columns:
            obs[c] = donor_meta[c].reindex(obs["donor_internal_id"]).to_numpy()

    # drop thin profiles
    thin = obs["n_nuclei"] < MIN_NUCLEI
    print(f"\ndropped, fewer than {MIN_NUCLEI} nuclei: {int(thin.sum())} profiles")
    X, obs = X[~thin.to_numpy()], obs[~thin].reset_index(drop=True)

    obs.index = (obs["donor_internal_id"] + "_" + obs["cell_type"]).to_numpy()
    print("\ncleaning metadata columns:")
    obs = sanitise_obs(obs)

    out = ad.AnnData(
        X=sp.csr_matrix(X),
        obs=obs,
        var=pd.DataFrame(index=canonical),
    )
    out.write_h5ad("pseudobulk.h5ad")

    print(f"\nwrote pseudobulk.h5ad   {out.shape[0]} profiles x {out.shape[1]} genes")
    print("\nprofiles per cell type:")
    print(obs["cell_type"].value_counts().to_string())
    print("\ndonors per cell type:")
    print(obs.groupby("cell_type", observed=True)["donor_internal_id"].nunique().to_string())
    print("\nmedian nuclei per profile:")
    print(obs.groupby("cell_type", observed=True)["n_nuclei"].median().to_string())

    complete = (
        obs.groupby("donor_internal_id", observed=True)["cell_type"].nunique()
        == len(CELL_TYPES)
    ).sum()
    print(f"\ndonors with all {len(CELL_TYPES)} cell types: {complete}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: python 02_pseudobulk.py <file.h5ad> [more.h5ad ...]")
    main(sys.argv[1:])
