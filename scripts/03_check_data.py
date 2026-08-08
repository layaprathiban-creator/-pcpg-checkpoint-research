"""
Step 3: Sanity-check the merged data before running any real analysis.
"""
import pandas as pd

df = pd.read_csv("../data/pcpg_checkpoint_data.csv")

print(f"Total patients/samples: {len(df)}\n")

print("PFS_STATUS breakdown (how many actually progressed vs. censored):")
print(df["PFS_STATUS"].value_counts(dropna=False))

print("\nMissing values per column:")
print(df.isna().sum())

genes = ["CD274", "PDCD1", "TIGIT", "LAG3", "VSIR", "CD276", "HHLA2"]
print("\nExpression value summary (min/median/max) per gene:")
print(df[genes].describe().loc[["min", "50%", "max"]])
