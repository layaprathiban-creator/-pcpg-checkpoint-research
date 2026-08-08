"""
Step 7: Independent verification pass.

Re-derives the key numbers from scratch (not just re-running the same
code) to catch mistakes:
  1. Recompute N, event count, and per-gene medians directly from the
     raw CSV
  2. Confirm the "High" group actually has higher expression than the
     "Low" group (catches accidental label-swap bugs)
  3. Cross-check the CD276 log-rank result using a second, independent
     function (multivariate_logrank_test instead of logrank_test)
  4. Check whether CD276's Cox model actually satisfies the
     proportional hazards assumption the method depends on
"""
import pandas as pd
from lifelines.statistics import logrank_test, multivariate_logrank_test
from lifelines import CoxPHFitter
import numpy as np

df = pd.read_csv("../data/pcpg_checkpoint_data.csv")
df["event"] = df["PFS_STATUS"].str.startswith("1:").astype(int)
df["time"] = df["PFS_MONTHS"]

print(f"N = {len(df)}, total events = {df['event'].sum()}, censored = {(df['event']==0).sum()}")

genes = ["CD274", "PDCD1", "TIGIT", "LAG3", "VSIR", "CD276", "HHLA2"]
print("\nPer-gene median + group means (High mean should exceed Low mean):")
for gene in genes:
    med = df[gene].median()
    high = df[df[gene] >= med]
    low = df[df[gene] < med]
    print(f"  {gene:8s} median={med:>10.3f}  high_mean={high[gene].mean():>10.3f}  "
          f"low_mean={low[gene].mean():>10.3f}  n_high={len(high)} n_low={len(low)}")

# --- cross-check CD276's result with a second, independent lifelines function ---
gene = "CD276"
med = df[gene].median()
group_label = (df[gene] >= med).map({True: "High", False: "Low"})

test1 = logrank_test(
    df[df[gene] >= med]["time"], df[df[gene] < med]["time"],
    event_observed_A=df[df[gene] >= med]["event"], event_observed_B=df[df[gene] < med]["event"],
)
test2 = multivariate_logrank_test(df["time"], group_label, df["event"])

print(f"\nCD276 cross-check:")
print(f"  logrank_test p-value:              {test1.p_value:.6f}")
print(f"  multivariate_logrank_test p-value: {test2.p_value:.6f}  (should match)")

# --- check proportional hazards assumption for CD276's Cox model ---
log_expr = np.log2(df[gene] + 1)
z_expr = (log_expr - log_expr.mean()) / log_expr.std()
cox_df = pd.DataFrame({"time": df["time"], "event": df["event"], gene: z_expr})
cph = CoxPHFitter()
cph.fit(cox_df, duration_col="time", event_col="event")

print(f"\nCD276 proportional hazards assumption check:")
cph.check_assumptions(cox_df, p_value_threshold=0.05, show_plots=False)
