"""
Two week-one checks, before any modelling.

  1. Metadata completeness. A column that parsed without error is not
     the same as a column that holds data, so count what is actually
     there. The tissue-quality test later depends on pmi_hr and rqs.

  2. Reproduce the published cell-abundance result. Burger et al. report
     that OPC proportions fall with donor age. If that does not come out
     of this pipeline, something upstream is wrong and there is no point
     fitting a model on top of it.

Cell-type proportions are computed from ALL annotated nuclei in the
village files, not only the four types carried into pseudobulk, so the
denominator matches the published one.

Usage:
    python 03_checks.py data\\*.h5ad
"""

import sys
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

PB = "pseudobulk.h5ad"
META_CHECK = ["age", "sex", "pmi_hr", "ph", "rqs", "bmi", "apoe_score"]

# Reported to decline with age; checked first and plotted.
FOCUS = ["OPC", "astrocyte", "oligodendrocyte", "DFC_glut", "microglia"]


def completeness(obs):
    print("=" * 62)
    print("1. METADATA COMPLETENESS")
    print("=" * 62)

    donors = obs.drop_duplicates(subset="donor_internal_id")
    print(f"\ndonors: {len(donors)}   profiles: {len(obs)}\n")
    print(f"{'column':<14}{'donors with a value':>21}{'  range':<22}")
    print("-" * 62)

    usable = []
    for c in META_CHECK:
        if c not in donors.columns:
            print(f"{c:<14}{'column absent':>21}")
            continue
        v = pd.to_numeric(donors[c], errors="coerce")
        n = int(v.notna().sum())
        if n:
            rng = f"  {v.min():.6g} to {v.max():.6g}"
        else:
            rng = "  (empty)"
        print(f"{c:<14}{f'{n} / {len(donors)}':>21}{rng:<22}")
        if n >= 0.8 * len(donors):
            usable.append(c)

    print(f"\nusable for covariate analysis (>=80% complete): {', '.join(usable)}")
    missing = [c for c in ("pmi_hr", "rqs") if c not in usable]
    if missing:
        print(
            f"\n  WARNING: {', '.join(missing)} is too sparse to use as a "
            "tissue-quality covariate.\n"
            "  The residuals-vs-quality test needs rethinking before week two."
        )
    else:
        print("\n  pmi_hr and rqs are both usable -- the tissue-quality test can run.")
    return usable


def proportions(paths, keep):
    """Nuclei per donor per annotation_class, over all annotated types."""
    rows = []
    for p in paths:
        a = ad.read_h5ad(p, backed="r")
        obs = a.obs
        sel = obs["donor_internal_id"].isin(keep)
        if sel.any():
            counts = (
                obs.loc[sel]
                .groupby(["donor_internal_id", "annotation_class"], observed=True)
                .size()
                .rename("n")
                .reset_index()
            )
            counts["file"] = Path(p).name
            rows.append(counts)
        a.file.close()
    return pd.concat(rows, ignore_index=True)


def replicate(paths, obs):
    print()
    print("=" * 62)
    print("2. CELL ABUNDANCE vs AGE  (replication check)")
    print("=" * 62)

    # one file per donor, as chosen during pseudobulk
    src = dict(zip(obs["donor_internal_id"], obs["source_file"]))
    ages = dict(zip(obs["donor_internal_id"], obs["age"]))

    counts = proportions(paths, set(src))
    counts = counts[
        [src[d] == f for d, f in zip(counts["donor_internal_id"], counts["file"])]
    ]

    wide = counts.pivot_table(
        index="donor_internal_id",
        columns="annotation_class",
        values="n",
        fill_value=0,
        observed=True,
    )
    total = wide.sum(axis=1)
    frac = wide.div(total, axis=0)
    frac["age"] = [ages[d] for d in frac.index]
    frac["total_nuclei"] = total

    print(f"\ndonors: {len(frac)}   median nuclei per donor: {total.median():.0f}\n")
    print(f"{'cell type':<22}{'mean %':>8}{'rho':>8}{'p':>11}{'':>4}")
    print("-" * 62)

    results = []
    types = [c for c in FOCUS if c in frac.columns]
    types += [c for c in frac.columns if c not in types + ["age", "total_nuclei"]]
    for t in types:
        if frac[t].gt(0).sum() < 20:
            continue
        rho, p = stats.spearmanr(frac["age"], frac[t])
        mark = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""
        print(f"{t:<22}{100 * frac[t].mean():>8.2f}{rho:>8.2f}{p:>11.2g}  {mark}")
        results.append((t, rho, p))

    # the headline claim
    if "OPC" in frac.columns:
        rho, p = stats.spearmanr(frac["age"], frac["OPC"])
        print()
        young = frac.loc[frac["age"] < 50, "OPC"].mean()
        old = frac.loc[frac["age"] >= 70, "OPC"].mean()
        if young > 0:
            print(
                f"OPC fraction: {100 * young:.2f}% under 50  ->  "
                f"{100 * old:.2f}% at 70+   "
                f"({100 * (old - young) / young:+.0f}%)"
            )
        print(f"Spearman rho = {rho:.2f}, p = {p:.2g}")
        if rho < 0 and p < 0.05:
            print("\n  The published direction reproduces: OPCs decline with age.")
        else:
            print(
                "\n  WARNING: the published decline does NOT reproduce here.\n"
                "  Check the pseudobulk filters before modelling anything."
            )

    # figure
    plot = [t for t in ("OPC", "astrocyte", "oligodendrocyte", "DFC_glut") if t in frac]
    fig, axes = plt.subplots(1, len(plot), figsize=(3.2 * len(plot), 3.2), sharex=True)
    for axis, t in zip(np.atleast_1d(axes), plot):
        axis.scatter(frac["age"], 100 * frac[t], s=18, alpha=0.75, edgecolor="none")
        b = np.polyfit(frac["age"], 100 * frac[t], 1)
        xs = np.linspace(frac["age"].min(), frac["age"].max(), 50)
        axis.plot(xs, np.polyval(b, xs), lw=1.2, color="black")
        rho, p = stats.spearmanr(frac["age"], frac[t])
        axis.set_title(f"{t}\nrho={rho:.2f}, p={p:.2g}", fontsize=9)
        axis.set_xlabel("donor age")
        axis.spines[["top", "right"]].set_visible(False)
    np.atleast_1d(axes)[0].set_ylabel("% of nuclei")
    fig.tight_layout()
    fig.savefig("abundance_vs_age.png", dpi=150)
    print("\nwrote abundance_vs_age.png")

    frac.to_csv("cell_fractions.csv")
    print("wrote cell_fractions.csv")


def main(paths):
    a = ad.read_h5ad(PB)
    obs = a.obs.copy()
    usable = completeness(obs)
    replicate(paths, obs)
    return usable


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: python 03_checks.py <file.h5ad> [more.h5ad ...]")
    main(sys.argv[1:])
