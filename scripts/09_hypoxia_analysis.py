"""
Step 9: Hypoxia angle (follow-up analytical pass).

Motivation: a published paper (PD-L1 expression and association with
genetic background in PCPG) found PD-L1/PD-L2 upregulation concentrated
in the "pseudohypoxic" molecular subtype specifically. We don't have
that categorical subtype (it requires a supplementary table from a
separate paper we never pulled), but the clinical data we already have
includes three continuous hypoxia signature scores (BUFFA, RAGNUM,
WINTER) that proxy for the same biology.

Two parts:

Part A - correlation screen: does each checkpoint gene's expression
track any hypoxia score at all, in our own data? This uses all 178
patients (not limited by the 20 PFS events), so it's much better
powered than the survival tests. 7 genes x 3 hypoxia scores = 21
Spearman correlations, BH-corrected across all 21.

Part B - adjusted Cox models: for the genes with the strongest raw
survival signal (CD276, PDCD1, CD274), refit the Cox model from step
06 with BUFFA_HYPOXIA_SCORE added as a second covariate. If a gene's
hazard ratio/p-value barely changes once hypoxia is accounted for, its
association with survival is likely independent of hypoxia. If it
shrinks a lot, hypoxia may be a shared driver of both the gene's
expression and progression risk (confounding). With only 20 events,
two-covariate models are at the edge of the usual ~10-events-per-
predictor guideline - treated as exploratory, not confirmatory.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from lifelines import CoxPHFitter

df = pd.read_csv("../data/pcpg_checkpoint_data.csv")
df["event"] = df["PFS_STATUS"].str.startswith("1:").astype(int)
df["time"] = df["PFS_MONTHS"]

genes = ["CD274", "PDCD1", "TIGIT", "LAG3", "VSIR", "CD276", "HHLA2"]
hypoxia_scores = ["BUFFA_HYPOXIA_SCORE", "RAGNUM_HYPOXIA_SCORE", "WINTER_HYPOXIA_SCORE"]

# ============================================================
# Part A: correlation screen (full N=178, not event-limited)
# ============================================================
corr_results = []
for gene in genes:
    log_expr = np.log2(df[gene] + 1)
    for hscore in hypoxia_scores:
        rho, p = spearmanr(log_expr, df[hscore])
        corr_results.append({"gene": gene, "hypoxia_score": hscore, "spearman_rho": round(rho, 3), "p_value": round(p, 4)})

corr_df = pd.DataFrame(corr_results).sort_values("p_value").reset_index(drop=True)
m = len(corr_df)
corr_df["rank"] = range(1, m + 1)
raw_adjusted = corr_df["p_value"] * m / corr_df["rank"]
corr_df["bh_adjusted_p"] = raw_adjusted[::-1].cummin()[::-1].round(4)
corr_df["significant_after_correction"] = corr_df["bh_adjusted_p"] < 0.05

print("=== Part A: checkpoint gene expression vs. hypoxia score (Spearman, N=178) ===")
print(corr_df.to_string(index=False))
corr_df.to_csv("../output/hypoxia_correlation_results.csv", index=False)
print("\nSaved to ../output/hypoxia_correlation_results.csv")
print("Positive rho = higher expression in more hypoxic tumors (higher hypoxia score).")

# ============================================================
# Part B: Cox models adjusted for BUFFA hypoxia score
# ============================================================
top_genes = ["CD276", "PDCD1", "CD274"]
adj_results = []

for gene in top_genes:
    log_expr = np.log2(df[gene] + 1)
    z_expr = (log_expr - log_expr.mean()) / log_expr.std()
    z_hypoxia = (df["BUFFA_HYPOXIA_SCORE"] - df["BUFFA_HYPOXIA_SCORE"].mean()) / df["BUFFA_HYPOXIA_SCORE"].std()

    cox_df = pd.DataFrame({"time": df["time"], "event": df["event"], gene: z_expr, "hypoxia": z_hypoxia})
    cph = CoxPHFitter()
    cph.fit(cox_df, duration_col="time", event_col="event")
    s = cph.summary.loc[gene]

    adj_results.append({
        "gene": gene,
        "adjusted_hazard_ratio": round(s["exp(coef)"], 3),
        "adjusted_hr_lower_95": round(s["exp(coef) lower 95%"], 3),
        "adjusted_hr_upper_95": round(s["exp(coef) upper 95%"], 3),
        "adjusted_p_value": round(s["p"], 4),
    })

adj_df = pd.DataFrame(adj_results)
print("\n=== Part B: gene hazard ratio adjusted for BUFFA hypoxia score (N=178, 20 events) ===")
print(adj_df.to_string(index=False))
print("\nCompare to unadjusted (script 06) results:")
print("  CD276: HR=1.648, p=0.0156  |  PDCD1: HR=1.472, p=0.0798  |  CD274: HR=0.658, p=0.0876")
adj_df.to_csv("../output/hypoxia_adjusted_cox_results.csv", index=False)
print("\nSaved to ../output/hypoxia_adjusted_cox_results.csv")
print("If adjusted HR/p is close to unadjusted: gene's signal looks independent of hypoxia.")
print("If adjusted HR moves toward 1.0 / p gets much weaker: hypoxia may confound the raw association.")
