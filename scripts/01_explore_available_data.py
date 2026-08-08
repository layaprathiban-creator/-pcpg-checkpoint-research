"""
Step 1: Confirm what data cBioPortal actually has for the TCGA-PCPG study,
before writing any analysis code.

This does not analyze anything yet. It just asks the cBioPortal API two
questions:
  1. What molecular data types (gene expression, mutations, etc.) exist,
     and what is each one's exact ID? (we need the RNA expression ID)
  2. What clinical attributes (columns) exist for each patient?
     (we're specifically checking: does a progression-free interval
     field already exist here, or do we need to get it elsewhere?)
"""
import requests

STUDY_ID = "pcpg_tcga_pan_can_atlas_2018"
BASE = "https://www.cbioportal.org/api"

# --- 1. Molecular profiles available for this study ---
profiles = requests.get(f"{BASE}/studies/{STUDY_ID}/molecular-profiles").json()
print(f"Found {len(profiles)} molecular profiles for {STUDY_ID}:\n")
for p in profiles:
    print(f"  {p['molecularProfileId']:60s} {p['name']}")

# --- 2. Clinical attributes (columns) available per patient ---
attrs = requests.get(f"{BASE}/studies/{STUDY_ID}/clinical-attributes").json()
print(f"\nFound {len(attrs)} clinical attributes:\n")
for a in attrs:
    print(f"  {a['clinicalAttributeId']:30s} {a['displayName']}")
