"""
Step 5: Benjamini-Hochberg correction for multiple testing.

We ran 7 separate log-rank tests (one per gene). This checks which, if
any, survive correction for that — i.e. which findings are still
credible once we account for the fact that testing 7 genes gives more
chances for a false positive to appear by luck.
"""
import pandas as pd

df = pd.read_csv("../output/survival_results_summary.csv")
df = df.sort_values("p_value").reset_index(drop=True)
m = len(df)
df["rank"] = range(1, m + 1)

# classic BH critical value per rank: (rank / m) * desired FDR
FDR = 0.05
df["bh_critical_value"] = (df["rank"] / m) * FDR

# BH-adjusted p-value ("q-value"): p * m / rank, then enforce monotonicity
raw_adjusted = df["p_value"] * m / df["rank"]
df["bh_adjusted_p"] = raw_adjusted[::-1].cummin()[::-1].round(4)

df["significant_after_correction"] = df["bh_adjusted_p"] < FDR

cols = ["gene", "p_value", "rank", "bh_critical_value", "bh_adjusted_p", "significant_after_correction"]
print(df[cols].to_string(index=False))

df.to_csv("../output/survival_results_BH_corrected.csv", index=False)
print("\nSaved to ../output/survival_results_BH_corrected.csv")
