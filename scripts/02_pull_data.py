"""
Step 2: Pull the actual data and merge it into one table.

For every sample in the TCGA-PCPG study, this gets:
  - expression values for our 6 checkpoint genes
  - clinical data: progression-free survival (status + months),
    the three hypoxia scores, sex, and age

Everything gets merged into one row-per-patient table and saved to
../data/pcpg_checkpoint_data.csv
"""
import requests
import pandas as pd

STUDY_ID = "pcpg_tcga_pan_can_atlas_2018"
BASE = "https://www.cbioportal.org/api"
EXPRESSION_PROFILE = f"{STUDY_ID}_rna_seq_v2_mrna"

GENES = ["CD274", "PDCD1", "TIGIT", "LAG3", "VSIR", "CD276", "HHLA2"]
CLINICAL_FIELDS = [
    "PFS_STATUS", "PFS_MONTHS",
    "BUFFA_HYPOXIA_SCORE", "RAGNUM_HYPOXIA_SCORE", "WINTER_HYPOXIA_SCORE",
    "SEX", "AGE",
]

# --- 1. get every sample in the study (gives us sampleId <-> patientId) ---
samples = requests.get(f"{BASE}/studies/{STUDY_ID}/samples").json()
sample_to_patient = {s["sampleId"]: s["patientId"] for s in samples}
sample_ids = list(sample_to_patient.keys())
print(f"Found {len(sample_ids)} samples")

# --- 2. look up the Entrez ID for each gene symbol (API needs numeric IDs) ---
entrez_by_symbol = {}
for symbol in GENES:
    info = requests.get(f"{BASE}/genes/{symbol}").json()
    entrez_by_symbol[symbol] = info["entrezGeneId"]
symbol_by_entrez = {v: k for k, v in entrez_by_symbol.items()}
print("Gene -> Entrez ID:", entrez_by_symbol)

# --- 3. fetch expression values for all 6 genes, all samples, in one call ---
expr_resp = requests.post(
    f"{BASE}/molecular-profiles/{EXPRESSION_PROFILE}/molecular-data/fetch",
    params={"projection": "SUMMARY"},
    json={"entrezGeneIds": list(entrez_by_symbol.values()), "sampleIds": sample_ids},
).json()

expr_rows = [
    {
        "sampleId": r["sampleId"],
        "gene": symbol_by_entrez[r["entrezGeneId"]],
        "expression": r["value"],
    }
    for r in expr_resp
]
expr_long = pd.DataFrame(expr_rows)
expr_wide = expr_long.pivot(index="sampleId", columns="gene", values="expression")
print(f"\nExpression table shape: {expr_wide.shape}")

# --- 4. fetch clinical fields for every patient, in one call ---
patient_ids = sorted(set(sample_to_patient.values()))
clin_resp = requests.post(
    f"{BASE}/clinical-data/fetch",
    params={"clinicalDataType": "PATIENT"},
    json={
        "attributeIds": CLINICAL_FIELDS,
        "identifiers": [{"entityId": pid, "studyId": STUDY_ID} for pid in patient_ids],
    },
).json()

clin_rows = [
    {"patientId": r["patientId"], "field": r["clinicalAttributeId"], "value": r["value"]}
    for r in clin_resp
]
clin_long = pd.DataFrame(clin_rows)
clin_wide = clin_long.pivot(index="patientId", columns="field", values="value")
print(f"Clinical table shape: {clin_wide.shape}")

# --- 5. merge expression (per sample) with clinical (per patient) ---
expr_wide = expr_wide.reset_index()
expr_wide["patientId"] = expr_wide["sampleId"].map(sample_to_patient)
merged = expr_wide.merge(clin_wide, on="patientId", how="left")

out_path = "../data/pcpg_checkpoint_data.csv"
merged.to_csv(out_path, index=False)
print(f"\nSaved merged table to {out_path}")
print(f"Final shape: {merged.shape}")
print("\nFirst few rows:")
print(merged.head())
