"""
Step 10: Export everything the web report needs into one JSON file.

Computes Kaplan-Meier step-function curves (high/low group per gene,
plus the PC1 composite) with censor-tick positions, and bundles them
with the already-computed stats tables (log-rank + BH, Cox + BH,
hypoxia correlations, composite results) and a compact per-patient
table (for the hypoxia scatter plots). Everything goes to
../docs/data.json, which the report page loads directly - no backend,
no build step, works the same on GitHub Pages as it does locally.
"""
import json
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter

df = pd.read_csv("../data/pcpg_checkpoint_data.csv")
df["event"] = df["PFS_STATUS"].str.startswith("1:").astype(int)
df["time"] = df["PFS_MONTHS"]

genes = ["CD274", "PDCD1", "TIGIT", "LAG3", "VSIR", "CD276", "HHLA2"]
hypoxia_scores = ["BUFFA_HYPOXIA_SCORE", "RAGNUM_HYPOXIA_SCORE", "WINTER_HYPOXIA_SCORE"]

# recompute the PC1 composite the same way script 08 did, so it can get its own KM tab
Z = pd.DataFrame({g: np.log2(df[g] + 1) for g in genes})
Z = (Z - Z.mean()) / Z.std()
X = Z.values
_, _, Vt = np.linalg.svd(X - X.mean(axis=0), full_matrices=False)
df["PC1_composite"] = X @ Vt[0]


def km_curve(sub):
    """Fit KM, return step points [[time, survival], ...] and censor tick times."""
    kmf = KaplanMeierFitter()
    kmf.fit(sub["time"], sub["event"])
    sf = kmf.survival_function_.reset_index()
    sf.columns = ["time", "survival"]
    points = [[0.0, 1.0]] + sf.values.tolist()
    censor_times = sub.loc[sub["event"] == 0, "time"].tolist()
    return points, censor_times


km_data = {}
for col in genes + ["PC1_composite"]:
    median_val = df[col].median()
    high = df[df[col] >= median_val]
    low = df[df[col] < median_val]
    high_pts, high_cens = km_curve(high)
    low_pts, low_cens = km_curve(low)
    km_data[col] = {
        "median": round(float(median_val), 3),
        "high": {"points": high_pts, "censors": high_cens, "n": len(high), "events": int(high["event"].sum())},
        "low": {"points": low_pts, "censors": low_cens, "n": len(low), "events": int(low["event"].sum())},
    }

# --- stats tables (read from the CSVs already produced by earlier scripts) ---
logrank = pd.read_csv("../output/survival_results_BH_corrected.csv")
cox = pd.read_csv("../output/cox_regression_results.csv")
hypoxia_corr = pd.read_csv("../output/hypoxia_correlation_results.csv")
composite = pd.read_csv("../output/composite_score_results.csv")
hypoxia_adj = pd.read_csv("../output/hypoxia_adjusted_cox_results.csv")

# --- compact per-patient table for scatter plots (log2 expression + hypoxia scores) ---
patients = pd.DataFrame({g: np.round(np.log2(df[g] + 1), 3) for g in genes})
for h in hypoxia_scores:
    patients[h] = df[h]
patients["event"] = df["event"]

payload = {
    "meta": {
        "n_patients": int(len(df)),
        "n_events": int(df["event"].sum()),
        "genes": genes,
        "generated": "2026-08-08",
    },
    "km": km_data,
    "logrank": logrank.to_dict(orient="records"),
    "cox": cox.to_dict(orient="records"),
    "composite": composite.to_dict(orient="records"),
    "hypoxia_correlation": hypoxia_corr.to_dict(orient="records"),
    "hypoxia_adjusted_cox": hypoxia_adj.to_dict(orient="records"),
    "patients": patients.to_dict(orient="records"),
}

import os
os.makedirs("../docs", exist_ok=True)
with open("../docs/data.json", "w") as f:
    json.dump(payload, f)

print(f"Wrote ../docs/data.json ({os.path.getsize('../docs/data.json')} bytes)")
print(f"KM curves for: {list(km_data.keys())}")
