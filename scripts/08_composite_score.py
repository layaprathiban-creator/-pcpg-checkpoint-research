"""
Step 8: Composite checkpoint score (follow-up analytical pass).

Rationale: testing 7 genes separately means 7 chances for a false
positive, which is exactly what BH correction penalized us for. If the
7 checkpoint genes share even a weak common "immune checkpoint
program," combining them into a single score tests that shared signal
once instead of seven times - lower multiple-testing burden, and it
can pick up a pattern that no single gene is strong enough to show
alone.

Two composite scores are built:
  1. PC1 (first principal component) of the 7 standardized, log2
     expression values. This is UNSUPERVISED - it's built purely from
     how the 7 genes co-vary with each other, without looking at
     survival at all, so there's no risk of tuning the score to fit
     the outcome (double-dipping).
  2. Simple mean z-score across all 7 genes, as a transparent
     cross-check. Caveat printed below: since some genes trend
     protective (HR<1: CD274, HHLA2) and some trend risk (HR>1:
     CD276, PDCD1) in the per-gene results, a naive average can let
     opposite-direction signals cancel out. PC1 doesn't have this
     problem in the same way, since it finds the axis of shared
     variance rather than assuming all genes point the same direction.

Each composite score is tested exactly like a single gene was in
steps 04/06: median-split log-rank test + KM plot, and continuous Cox
regression.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

df = pd.read_csv("../data/pcpg_checkpoint_data.csv")
df["event"] = df["PFS_STATUS"].str.startswith("1:").astype(int)
df["time"] = df["PFS_MONTHS"]

genes = ["CD274", "PDCD1", "TIGIT", "LAG3", "VSIR", "CD276", "HHLA2"]

# --- build standardized log2 expression matrix (same transform as script 06) ---
Z = pd.DataFrame({g: np.log2(df[g] + 1) for g in genes})
Z = (Z - Z.mean()) / Z.std()

# --- composite 1: PC1 via SVD (unsupervised, doesn't look at survival) ---
X = Z.values
U, S, Vt = np.linalg.svd(X - X.mean(axis=0), full_matrices=False)
pc1_loadings = pd.Series(Vt[0], index=genes)
variance_explained = (S ** 2) / (S ** 2).sum()
df["pc1_score"] = X @ Vt[0]

print("=== PC1 loadings (how much each gene contributes to the composite) ===")
print(pc1_loadings.round(3).to_string())
print(f"\nPC1 explains {variance_explained[0]*100:.1f}% of the total variance across the 7 genes")
print("(if this is low, the genes don't share much of a common program - a weak composite is expected)")

# --- composite 2: simple mean z-score, as a transparent cross-check ---
df["mean_z_score"] = Z.mean(axis=1)

composites = {"PC1_composite": "pc1_score", "MeanZ_composite": "mean_z_score"}
results = []

for label, col in composites.items():
    median_val = df[col].median()
    high = df[df[col] >= median_val]
    low = df[df[col] < median_val]

    test = logrank_test(
        high["time"], low["time"],
        event_observed_A=high["event"], event_observed_B=low["event"],
    )

    cox_df = df[["time", "event", col]].copy()
    cph = CoxPHFitter()
    cph.fit(cox_df, duration_col="time", event_col="event")
    s = cph.summary.loc[col]

    results.append({
        "composite": label,
        "logrank_p_value": round(test.p_value, 4),
        "n_high": len(high), "events_high": int(high["event"].sum()),
        "n_low": len(low), "events_low": int(low["event"].sum()),
        "cox_hazard_ratio": round(s["exp(coef)"], 3),
        "cox_hr_lower_95": round(s["exp(coef) lower 95%"], 3),
        "cox_hr_upper_95": round(s["exp(coef) upper 95%"], 3),
        "cox_p_value": round(s["p"], 4),
    })

    fig, ax = plt.subplots(figsize=(5, 4))
    kmf = KaplanMeierFitter()
    kmf.fit(high["time"], high["event"], label=f"High {label}")
    kmf.plot_survival_function(ax=ax)
    kmf.fit(low["time"], low["event"], label=f"Low {label}")
    kmf.plot_survival_function(ax=ax)
    ax.set_title(f"{label} vs. progression-free survival\n(log-rank p={test.p_value:.4f})")
    ax.set_xlabel("Months")
    ax.set_ylabel("Progression-free probability")
    fig.tight_layout()
    fig.savefig(f"../output/km_{label}.png", dpi=150)
    plt.close(fig)

results_df = pd.DataFrame(results)

# only 2 composites tested here, but apply the same BH machinery for consistency
# (with m=2 this is a mild correction, not the 7-way one from steps 04/06)
for pcol, qcol in [("logrank_p_value", "logrank_bh_q"), ("cox_p_value", "cox_bh_q")]:
    tmp = results_df.sort_values(pcol).reset_index()
    m = len(tmp)
    tmp["rank"] = range(1, m + 1)
    raw_adjusted = tmp[pcol] * m / tmp["rank"]
    tmp[qcol] = raw_adjusted[::-1].cummin()[::-1].round(4)
    results_df[qcol] = results_df.index.map(tmp.set_index("index")[qcol])

print("\n=== Composite score results ===")
print(results_df.to_string(index=False))
results_df.to_csv("../output/composite_score_results.csv", index=False)
print("\nKM plots saved to ../output/km_PC1_composite.png and ../output/km_MeanZ_composite.png")
print("Table saved to ../output/composite_score_results.csv")
