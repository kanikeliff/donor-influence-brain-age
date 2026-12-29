# donor-influence-brain-age
# Donor influence on brain age models

**Status: work in progress.**

A single-nucleus RNA-seq model can estimate how old a brain donor was. This project asks a
second question: how much does any one donor shape that model, and what happens to the model
when that donor is removed?

This is an independent student project. It is not affiliated with, or endorsed by, the groups
that produced the data.

## Question

1. Fit a donor-level model that predicts age from gene expression, per cell type.
2. Refit it with one donor held out at a time, and measure how far the model moves.
3. Compare removal by refitting against cheaper approximations.

## Data

Burger, S. C., Nemesh, J., Yoo, O., Muratoglu, E., et al. (2026). Common variation of cell
abundances and gene expression in the human striatum. *Cell*, 189(23), 7369-7385.e18.
https://doi.org/10.1016/j.cell.2026.10.026

Open data release: https://doi.org/10.5281/zenodo.24403272

The data are not redistributed here. Download the `.h5ad` village files yourself and keep them
out of version control. Donor ages above 90 are withheld in the release; this project does not
attempt to identify any donor.

## Running it

```bash
pip install -r requirements.txt

# 1. look at one village file first
python 01_look.py data/v10_10X-GEX-3P_DFC_merged.h5ad

# 2. sum counts per donor and cell type (accepts several files)
python 02_pseudobulk.py data/*_DFC*.h5ad
```

`02_pseudobulk.py` reads each file in chunks, so the full count matrix is never held in memory.
It writes `pseudobulk.h5ad`: one row per donor and cell type, with donor age, sex and village.

## Choices so far

- Glial cell types only (OPC, astrocyte, oligodendrocyte, microglia). They appear in every
  region, so the same model can be compared across regions later.
- Donors flagged in the release as cell-type-proportion or gene-expression outliers are dropped,
  as are donors excluded on clinical grounds.
- The unit is the donor, not the nucleus. A donor appears in training or in test, never both.
