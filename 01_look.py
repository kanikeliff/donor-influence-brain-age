"""Step 1: look at one village file before doing anything else."""
import sys
import anndata as ad

path = sys.argv[1]
adata = ad.read_h5ad(path, backed="r")   # metadata only, matrix stays on disk
obs = adata.obs

print(f"nuclei: {adata.n_obs:,}   genes: {adata.n_vars:,}")

donors = obs.drop_duplicates("donor_internal_id")
print(f"\ndonors: {len(donors)}")
print(donors["age"].describe().round(1).to_string())

print("\nnuclei per donor:")
print(obs.groupby("donor_internal_id", observed=True).size().describe().round(1).to_string())

print("\ncell classes:")
print(obs["annotation_class"].value_counts().to_string())

for col in ["brain_region_abbreviation", "village", "sex"]:
    if col in obs:
        print(f"\n{col}: {sorted(obs[col].unique().tolist())}")

for col in ["ctp_outlier_donor", "gex_outlier_donor", "metadata_exclusion_donor"]:
    if col in obs:
        flagged = donors[donors[col].astype(str).isin(["True", "1", "1.0"])]
        print(f"{col}: {len(flagged)} donors flagged")
