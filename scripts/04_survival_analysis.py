"""
Step 4: The real analysis.

For each checkpoint gene:
  1. Split patients into "High" / "Low" expression groups at the median
  2. Fit a Kaplan-Meier curve for each group
  3. Run a log-rank test to check if the two curves differ significantly
  4. Save the plot as a PNG

Prints and saves a summary table of results across all 7 genes.
"""
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

df = pd.read_csv("../data/pcpg_checkpoint_data.csv")

# event = 1 if the tumor progressed, 0 if censored
df["event"] = df["PFS_STATUS"].str.startswith("1:").astype(int)
df["time"] = df["PFS_MONTHS"]

genes = ["CD274", "PDCD1", "TIGIT", "LAG3", "VSIR", "CD276", "HHLA2"]
results = []

for gene in genes:
    median_val = df[gene].median()
    high = df[df[gene] >= median_val]
    low = df[df[gene] < median_val]

    # log-rank test: are the two survival curves significantly different?
    test = logrank_test(
        high["time"], low["time"],
        event_observed_A=high["event"], event_observed_B=low["event"],
    )

    results.append({
        "gene": gene,
        "median_expression": round(median_val, 3),
        "n_high": len(high), "events_high": high["event"].sum(),
        "n_low": len(low), "events_low": low["event"].sum(),
        "p_value": round(test.p_value, 4),
    })

    # plot
    fig, ax = plt.subplots(figsize=(5, 4))
    kmf = KaplanMeierFitter()
    kmf.fit(high["time"], high["event"], label=f"High {gene}")
    kmf.plot_survival_function(ax=ax)
    kmf.fit(low["time"], low["event"], label=f"Low {gene}")
    kmf.plot_survival_function(ax=ax)
    ax.set_title(f"{gene} expression vs. progression-free survival\n(log-rank p={test.p_value:.4f})")
    ax.set_xlabel("Months")
    ax.set_ylabel("Progression-free probability")
    fig.tight_layout()
    fig.savefig(f"../output/km_{gene}.png", dpi=150)
    plt.close(fig)

summary = pd.DataFrame(results).sort_values("p_value")
summary.to_csv("../output/survival_results_summary.csv", index=False)

print(summary.to_string(index=False))
print("\nPlots saved to ../output/km_<gene>.png")
print("Summary saved to ../output/survival_results_summary.csv")
