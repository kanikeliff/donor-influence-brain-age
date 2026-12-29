Beyond Chronological Age
Linking cellular composition to neuronal synaptic programs in the aging human cortex

Independent student research project — Elif Kanık.

Status: Cohort construction and an initial abundance reproduction are complete. The primary association analysis is in development.
Research question
Does inter-individual variation in the relative abundance of oligodendrocyte precursor cells (OPCs) associate with synaptic gene-expression programs in cortical glutamatergic neurons beyond chronological age and measured technical covariates?

A secondary, exploratory question is whether OPC abundance and OPC transcriptional state provide complementary information about neuronal gene-expression variation.
Motivation
OPCs are precursors of myelinating oligodendrocytes and also receive synaptic input from neurons. Prior studies have identified age-associated changes in OPC representation and coordinated neuronal–astrocytic transcriptional programs. This project investigates a related but distinct association: whether the relative representation of OPCs covaries with a neuronal synaptic expression program across individual adult brain donors.

The goal is to quantify the association, its uncertainty, and its sensitivity to technical variation and influential donors, rather than to develop another age-prediction model. An association is not evidence of direct cell-to-cell communication, electrical activity, or a causal effect of OPCs on neurons.
Dataset and cohort
The study uses the single-nucleus RNA-seq data released with Burger et al., Cell (2026).
- Public data release on Zenodo
- Region: dorsolateral prefrontal cortex (DFC).
- Four 10X GEX-3P village files (v7, v10, v11 and v14); other sequencing chemistries are not pooled.
- Release-flagged outlier/exclusion records are filtered; ages censored at 90 are excluded and duplicate donor records are resolved by retaining the file with the most nuclei.
- Raw counts are summed by donor and cell type; pseudobulk profiles with fewer than 20 nuclei are excluded.
Cohort characteristic	Value
Donors	69
Age range	27–89 years
Shared genes before expression filtering	35,937
Donor × cell-type pseudobulk profiles	275
Donors with all four cell types	68
Cell type	Role in the proposed analysis	Median nuclei per profile
OPC	Primary abundance measurement; exploratory transcriptional state	77
DFC_glut (glutamatergic neurons)	Primary synaptic expression measurement	864
Astrocyte	Comparative glial population	203
Oligodendrocyte	Comparative oligodendroglial population	490
The donor is the independent unit of analysis. Age, sex and postmortem interval are available for all 69 donors; RNA quality score (RQS) is available for 68. Tissue pH is available for only four donors and is not planned as a primary covariate. Batch and sequencing-depth information will be evaluated before modeling.
Preliminary result: reproduction of the published OPC abundance trend
The existing pipeline reproduces the direction of the age-associated OPC proportion decline reported by Burger et al. in a subset of the original dataset.
Age group / statistic	Observed result
Mean OPC proportion, under 50	5.71%
Mean OPC proportion, 70+	3.71%
Relative difference between group means	−35%
Spearman correlation with age	−0.48
Unadjusted p-value	2.6 × 10⁻⁵

Cell-type proportions use all annotated nuclei, not only the four types retained for pseudobulk analysis. These are descriptive, unadjusted results from the source dataset; they are neither an independent replication nor evidence of absolute OPC loss. The primary OPC–neuron association has not yet been tested.
Proposed analysis
- [x] Audit donor metadata and resolve duplicate records.
- [x] Construct donor-level pseudobulk expression profiles.
- [x] Reproduce the published OPC abundance trend and check covariate completeness.
- [ ] Before testing, freeze the primary neuronal synaptic gene set (using SynGO or published signatures), age model, covariate set and missing-data policy.
- [ ] Calculate the neuronal synaptic score from normalized DFC_glut pseudobulk expression. Estimate its association with OPC counts relative to total annotated nuclei using a donor-level count/compositional model (e.g., beta-binomial regression). Report effect sizes and confidence intervals, with a two-sided primary test.
- [ ] Assess robustness to influential donors, alternative abundance denominators, batch, RNA quality, age-model specification and neuronal subtype composition where available.
- [ ] Explore OPC transcriptional state and comparator glial populations; adjust for multiple testing across exploratory analyses.
- [ ] Evaluate regularized predictive models only if warranted, using donor-level nested cross-validation and covariate-only baselines.
- [ ] Attempt external validation in a separate cohort, checking sample provenance and harmonizing expression and cell-type definitions.
Run the completed pipeline
Install the dependencies in a Python environment, download the four files from Zenodo and place them in data/. Run the commands from the repository root. Use the exact four GEX-3P files below to avoid inadvertently mixing chemistries.
pip install -r requirements.txt

python 00_donors.py data/v7_10X-GEX-3P_DFC.h5ad data/v10_10X-GEX-3P_DFC_merged.h5ad data/v11_10X-GEX-3P_DFC.h5ad data/v14_10X-GEX-3P_DFC.h5ad
python 01_look.py data/v10_10X-GEX-3P_DFC_merged.h5ad
python 02_pseudobulk.py data/v7_10X-GEX-3P_DFC.h5ad data/v10_10X-GEX-3P_DFC_merged.h5ad data/v11_10X-GEX-3P_DFC.h5ad data/v14_10X-GEX-3P_DFC.h5ad
python 03_checks.py data/v7_10X-GEX-3P_DFC.h5ad data/v10_10X-GEX-3P_DFC_merged.h5ad data/v11_10X-GEX-3P_DFC.h5ad data/v14_10X-GEX-3P_DFC.h5ad
File	Purpose
00_donors.py	Donor inventory and metadata audit
01_look.py	Initial inspection of a village file
02_pseudobulk.py	Chunked summation of expression counts and cohort construction
03_checks.py	Metadata completeness and abundance checks
abundance_vs_age.png	Initial descriptive result
DECISIONS.md	Earlier project rationale and cohort decisions; its original research question predates this README
Generated donor-level files (donors.csv, pseudobulk.h5ad, cell_fractions.csv) and the raw data remain local and are not redistributed. pseudobulk.h5ad contains unnormalized summed counts.
Limitations
- This is an observational, cross-sectional analysis of postmortem tissue. It cannot infer an individual's true aging rate, causality or physical synaptic connectivity.
- Nucleus proportions are compositional measurements and depend on tissue sampling and capture efficiency.
- The cohort size limits statistical power and complex multivariate modeling; large independent datasets are needed to confirm generalizability.
- The regional and neuronal subtype composition, technical quality and measured or unmeasured donor characteristics may confound associations.
- The literature review motivates the hypothesis but does not establish that it has never been tested.
Selected references
1. Bergles et al. (2000). Glutamatergic synapses on oligodendrocyte precursor cells in the hippocampus. Nature. DOI
2. Gibson et al. (2014). Neuronal activity promotes oligodendrogenesis and adaptive myelination in the mammalian brain. Science. DOI
3. Ling et al. (2024). A concerted neuron–astrocyte program declines in ageing and schizophrenia. Nature. DOI
4. Burger et al. (2026). Common variation of cell abundances and gene expression in the human striatum. Cell, 189(23), 7369–7385.e18. DOI
5. Yamanaka and Matsui (2026). Within-state transcriptional remodelling predominates in a 41-gene ageing programme of human prefrontal OPCs. Neurobiology of Disease. DOI
6. Catching et al. (2026). Single-nucleus multiome analysis in the human prefrontal cortex identifies gene expression and cis-regulatory elements associated with aging. Cell Reports. DOI
7. Squair et al. (2021). Confronting false discoveries in single-cell differential expression. Nature Communications. DOI
8. Büttner et al. (2021). scCODA is a Bayesian model for compositional single-cell data analysis. Nature Communications. DOI
This project is independent and is not affiliated with or endorsed by the original data producers.
