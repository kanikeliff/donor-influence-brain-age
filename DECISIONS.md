# Decisions

Why this analysis is built the way it is. Written as the work proceeds,
so the reasoning is recoverable later and the choices can be argued
with rather than guessed at.

## The question

Burger et al. (*Cell*, 2026, "Common variation of cell abundances and
gene expression in the human striatum") predict donor age from gene
expression within each cell type separately. They report that the
prediction *errors* correlate across cell types within a donor: a donor
whose OPCs look old also has astrocytes that look old. They describe
this as a donor-level component of transcriptional variation shared
across cell types and brain regions, offer "coordinated biological
processes" as one possible explanation, and do not identify what it is.

This project asks what that shared component is. Three explanations
compete, and all three are testable:

1. **Systemic biology.** Something whole-body — inflammation, vascular
   health, metabolic state — shifts expression in every cell type at
   once.
2. **Tissue quality.** Post-mortem interval, RNA quality and pH act on
   all cell types from the same donor identically. A technical artefact
   would look exactly like a shared donor component.
3. **Model artefact.** Models sharing features produce correlated
   residuals by construction. Residuals from a bounded-range predictor
   are also anti-correlated with the target, so two cell types' residuals
   can correlate through age alone.

The third is the one least discussed and the most likely to be the
answer. If it is, the finding is not a finding.

## Data

**Source.** Zenodo `10.5281/zenodo.24403272`, the dataset released with
the paper. Village-level `.h5ad` files, one per sequencing batch per
brain region.

**Region: DFC only.** Dorsolateral prefrontal cortex. One region keeps
the first pass interpretable, and DFC is also the region covered by the
PsychAD lifespan atlas, which is the intended replication dataset.

**Chemistry: 10X GEX-3P only.** Four DFC files use it (v7, v10, v11,
v14). Ten more use GEMX-3P. The two are different 10x chemistries, and
v7/v10/v11/v14 appear in both lists, so the GEMX files are likely the
same villages re-run rather than new donors. Pooling chemistries would
introduce a batch effect into the very thing being measured — a shared
donor-level signal. Excluded until the GEX-only result exists.

**Genes.** 35,937 shared across the four files (each has 36.2k–37.1k).
Files are intersected and reordered to one canonical gene order before
pooling; the loss is under 4%, so the files use the same annotation.

## Donor filters

Applied in this order:

| Filter | Donors removed | Why |
|---|---|---|
| `ctp_outlier_donor`, `gex_outlier_donor`, `metadata_exclusion_donor` | 6 | The authors' own exclusions. Overriding them would need a reason. |
| `age >= 90` | 14 | **Not a filter on old donors.** Exact ages above 90 are withheld from the public metadata and censored to 90. A censored value cannot be a regression target: the model would be fit against a number that is known to be wrong, in one direction, for 1 in 5 donors. |
| duplicate donor across files | 1 | MD6366 appears in v7 and v11. Kept from the file where it has more nuclei. |

**69 donors remain, ages 27 to 89, median 58.** Every ten-year band from
the twenties to the eighties is populated.

The censoring deserves emphasis because it is invisible in the metadata:
the column simply reads `90`. Without the filter, a fifth of the cohort
would anchor the high end of the age axis at a value that is a floor,
not a measurement.

## Cell types

Four: **OPC, astrocyte, oligodendrocyte, DFC_glut**.

The first three are the glial types the paper's abundance and age results
centre on. `DFC_glut` (excitatory neurons) is included deliberately as a
**control**: if the shared donor-level residual appears in neurons as
well as glia, that argues against a glia-specific biological process and
for something systemic or technical. Running without a neuronal type
would make that distinction impossible.

**Microglia excluded.** About 31 nuclei per donor in the earlier
single-village look; a pseudobulk profile built from that many nuclei is
mostly sampling noise. Worth revisiting if more villages are added.

Median nuclei per profile in the pooled data: DFC_glut 864,
oligodendrocyte 490, astrocyte 203, OPC 77.

## Pseudobulk construction

**Unit of analysis: the donor, not the nucleus.** Nuclei from one person
are not independent observations. Every model is fit on donor-level
profiles and every cross-validation split keeps a donor wholly inside one
fold. The PsychAD consortium makes the same point about their lifespan
atlas: nuclei from the same person are related observations and should not
be treated as independent people.

**Raw counts are summed, not averaged**, per donor × cell type. Summing
preserves the count structure so library-size normalisation can be done
properly downstream. Averaging would discard the information that one
profile rests on 800 nuclei and another on 25.

**Minimum 20 nuclei per profile.** One profile dropped. 275 profiles
remain; 68 of the 69 donors have all four cell types.

**No normalisation at this stage.** `pseudobulk.h5ad` holds raw summed
counts. logCPM happens in the modelling script, so the intermediate stays
auditable and the normalisation choice can change without recomputing
anything.

## Covariates

Completeness across the 69 donors:

| Column | Present | Usable |
|---|---|---|
| `age` | 69/69 | yes |
| `sex` | 69/69 | yes |
| `pmi_hr` | 69/69 | yes |
| `rqs` | 68/69 | yes |
| `bmi` | 54/69 | borderline; max value 91.07 looks like a data-entry error |
| `apoe_score` | 69/69 | range starts at −1, which is probably a missing-value code rather than a score |
| `ph` | 4/69 | **no** |

The tissue-quality test therefore runs on **PMI and RQS**, not pH. This
happens to match the authors' own approach — their repository contains
`age_vs_pmi_rqs.R`, with no pH term.

## Replication check (passed)

Before fitting anything, the published cell-abundance result was
reproduced from this pipeline:

```
OPC fraction:  5.71% under 50  →  3.71% at 70+     (−35%)
               Spearman rho = −0.48,  p = 2.6e-05
```

The paper reports roughly a 40% decline across ages 30–80. The direction,
magnitude and significance all reproduce.

**This is not a compositional artefact.** Cell-type fractions sum to one,
so if OPCs fall, something must rise, and a naive reading would call that
rise a finding. Here astrocytes (rho −0.02) and oligodendrocytes (−0.05)
are flat; the counterweight falls on `DFC_glut` (+0.34), the largest
fraction. The OPC decline is therefore a real change in that population,
not an accounting consequence of another one.

Incidental: **microglia also decline** (rho −0.38, p = 0.0015). Not
something this project set out to look for; worth checking against the
paper before treating it as new.

## Before the residual analysis

Broad's own repository contains `age_prediction_covariate_residuals.R`
and `age_vs_pmi_rqs.R`. **Read both before claiming any part of the
residual question is untouched.** How far they took it is not knowable
from the paper text alone, and the claim would be wrong if they took it
further than the discussion says.

## Open

- How much of the residual correlation survives removing age itself?
- Does the shared component appear in neurons as well as glia?
- Does it replicate in the PsychAD DLPFC atlas (1,494 donors), an
  independent cohort covering the same region?
