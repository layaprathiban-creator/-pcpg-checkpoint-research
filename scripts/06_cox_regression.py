"""
Step 6: Cox regression using continuous expression values.

Unlike the median-split log-rank test, this uses each patient's actual
expression level (not just "high" or "low"), which can pick up a signal
the split throws away.

Each gene gets its own separate one-variable model, not combined into a
single multi-gene model — with only 20 progression events total, adding
more variables risks overfitting (rule of thumb: ~10 events per
predictor).

Expression is log2-transformed (standard for skewed RNA-seq data) and
standardized, so each gene's hazard ratio means "risk change per 1
standard deviation increase in log-expression" and genes stay
comparable to each other despite very different raw scales.
"""
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

df = pd.read_csv("../data/pcpg_checkpoint_data.csv")
df["event"] = df["PFS_STATUS"].str.startswith("1:").astype(int)
df["time"] = df["PFS_MONTHS"]

genes = ["CD274", "PDCD1", "TIGIT", "LAG3", "VSIR", "CD276", "HHLA2"]
results = []

for gene in genes:
    log_expr = np.log2(df[gene] + 1)
    z_expr = (log_expr - log_expr.mean()) / log_expr.std()

    cox_df = pd.DataFrame({"time": df["time"], "event": df["event"], gene: z_expr})

    cph = CoxPHFitter()
    cph.fit(cox_df, duration_col="time", event_col="event")
    s = cph.summary.loc[gene]

    results.append({
        "gene": gene,
        "hazard_ratio": round(s["exp(coef)"], 3),
        "hr_lower_95": round(s["exp(coef) lower 95%"], 3),
        "hr_upper_95": round(s["exp(coef) upper 95%"], 3),
        "p_value": round(s["p"], 4),
    })

results_df = pd.DataFrame(results).sort_values("p_value").reset_index(drop=True)

# same BH correction as before, applied to these Cox p-values
m = len(results_df)
results_df["rank"] = range(1, m + 1)
raw_adjusted = results_df["p_value"] * m / results_df["rank"]
results_df["bh_adjusted_p"] = raw_adjusted[::-1].cummin()[::-1].round(4)
results_df["significant_after_correction"] = results_df["bh_adjusted_p"] < 0.05

print(results_df.to_string(index=False))
results_df.to_csv("../output/cox_regression_results.csv", index=False)
print("\nSaved to ../output/cox_regression_results.csv")
print("\nHow to read hazard_ratio: >1 means higher expression is linked to MORE")
print("progression risk; <1 means higher expression is linked to LESS risk.")
print("hr_lower_95/hr_upper_95 is the 95% confidence interval - if that range")
print("crosses 1.0, the direction of the effect isn't statistically certain.")
