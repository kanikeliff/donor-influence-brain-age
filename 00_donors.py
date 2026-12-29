"""
List the donors in one or more village files.

Usage:
    python 00_donors.py data\\*.h5ad

Prints one CSV row per donor per file, then a combined summary:
how many unique donors across all files, how many appear in more
than one file, and the age distribution of the unique set.

Reads metadata only (backed mode), so it does not load the
expression matrix.
"""

import sys
from pathlib import Path

import anndata as ad
import pandas as pd

META = [
    "donor_internal_id",
    "age",
    "sex",
    "village",
    "brain_region_abbreviation",
    "ctp_outlier_donor",
    "gex_outlier_donor",
    "metadata_exclusion_donor",
]


def donors_in(path):
    a = ad.read_h5ad(path, backed="r")
    obs = a.obs
    cols = [c for c in META if c in obs.columns]
    missing = [c for c in META if c not in obs.columns]
    if missing:
        print(f"  (missing columns: {', '.join(missing)})", file=sys.stderr)

    # one row per donor: metadata is constant within a donor
    per_donor = obs[cols].drop_duplicates(subset="donor_internal_id").copy()
    per_donor["nuclei"] = (
        obs.groupby("donor_internal_id", observed=True)
        .size()
        .reindex(per_donor["donor_internal_id"])
        .to_numpy()
    )
    per_donor["file"] = Path(path).name
    a.file.close()
    return per_donor


def main(paths):
    frames = []
    for p in paths:
        print(f"reading {p}", file=sys.stderr)
        frames.append(donors_in(p))

    allrows = pd.concat(frames, ignore_index=True)
    allrows.to_csv("donors.csv", index=False)
    print(f"\nwrote donors.csv  ({len(allrows)} rows)")

    # how many times does each donor appear across files?
    times = allrows.groupby("donor_internal_id", observed=True).size()
    uniq = allrows.drop_duplicates(subset="donor_internal_id")

    print(f"\nrows (donor x file):     {len(allrows)}")
    print(f"unique donors:           {len(uniq)}")
    print(f"in more than one file:   {(times > 1).sum()}")
    if (times > 1).any():
        print("\n  donors appearing in several files:")
        for did, n in times[times > 1].items():
            files = allrows.loc[
                allrows["donor_internal_id"] == did, "file"
            ].tolist()
            print(f"    {did}  x{n}  {files}")

    print("\nage distribution of the unique donors:")
    print(uniq["age"].describe().to_string())

    capped = (uniq["age"] >= 90).sum()
    print(f"\ndonors at the 90 cap:    {capped}   (exact age withheld)")
    print(f"donors under 90:         {(uniq['age'] < 90).sum()}")

    print("\nage histogram (10-year bins, unique donors):")
    bins = list(range(20, 101, 10))
    counts = pd.cut(uniq["age"], bins=bins, right=False).value_counts().sort_index()
    for interval, n in counts.items():
        print(f"  {int(interval.left):>3}-{int(interval.right) - 1:<3} {'#' * int(n)} {n}")

    # the flag columns may arrive as real booleans, as 0/1, or as the
    # strings "True"/"False" — a plain astype(bool) turns every
    # non-empty string into True, so normalise first
    def as_flag(series):
        s = series.astype(str).str.strip().str.lower()
        return s.isin({"true", "1", "yes", "t"})

    flag_cols = [
        c
        for c in ("ctp_outlier_donor", "gex_outlier_donor", "metadata_exclusion_donor")
        if c in uniq.columns
    ]
    print("\nflags (unique donors):")
    any_flag = pd.Series(False, index=uniq.index)
    for c in flag_cols:
        f = as_flag(uniq[c])
        any_flag |= f
        print(f"  {c:<26} {int(f.sum())}")
        if f.any():
            for _, row in uniq[f].iterrows():
                print(f"      {row['donor_internal_id']}  age {row['age']}  {row['file']}")

    keep = uniq[~any_flag]
    print(f"\ndonors to keep (no flag): {len(keep)} of {len(uniq)}")
    print(f"  of those, under 90:     {(keep['age'] < 90).sum()}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: python 00_donors.py <file.h5ad> [more.h5ad ...]")
    main(sys.argv[1:])
