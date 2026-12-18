#!/usr/bin/env python3
"""
CD8+ T Cell Export Pipeline (Minimal)
====================================
1. Load H5AD and create output directory
2. Parse and clean metadata
3. Filter to CD8+ T cells from Tumor / tdLN / PBMC
4. Export matrices and metadata for Seurat
"""

import scanpy as sc
import numpy as np
import pandas as pd
import os
from pathlib import Path
import scipy.sparse as sp
from scipy.io import mmwrite
import warnings
warnings.filterwarnings("ignore")

# =============================================================================
# Configuration
# =============================================================================
DATA_DIR = os.path.expanduser("~/Resources/utility_TIL_atlas/01_data")
ANALYSIS_DIR = os.path.expanduser("~/Resources/utility_TIL_atlas/02_analysis")

H5AD_IN = os.path.join(DATA_DIR, "adata.h5ad")
EXPORT_NAME = "08_cd8_filtered_export"

OUTS_DIR = os.path.join(ANALYSIS_DIR, "outs", EXPORT_NAME)
EXPORT_DIR = os.path.join(DATA_DIR, EXPORT_NAME)

TISSUES_TO_KEEP = ["T", "L", "B"]  # Tumor, tdLN, PBMC

# Create directories
Path(OUTS_DIR).mkdir(parents=True, exist_ok=True)
Path(EXPORT_DIR).mkdir(parents=True, exist_ok=True)

# =============================================================================
# 1. Load Data
# =============================================================================
print("Loading AnnData...", flush=True)
adata = sc.read_h5ad(H5AD_IN)
print(f"Loaded {adata.n_obs:,} cells × {adata.n_vars:,} genes", flush=True)

# =============================================================================
# 2. Metadata Parsing
# =============================================================================
print("Parsing metadata...", flush=True)

if "orig.ident" in adata.obs.columns:
    parsed = adata.obs["orig.ident"].astype(str).str.split(".", expand=True)

    adata.obs["cancer_code"] = parsed[0]
    adata.obs["tissue_code"] = parsed[1] if parsed.shape[1] > 1 else np.nan
    adata.obs["patient_id"] = parsed[2] if parsed.shape[1] > 2 else np.nan
    adata.obs["sample_rep"] = parsed[3] if parsed.shape[1] > 3 else np.nan

    adata.obs["patient_unique"] = (
        adata.obs["cancer_code"] + "_" + adata.obs["patient_id"].fillna("")
    )

    cancer_map = {
        "L": "Lung", "O": "Ovarian", "M": "Melanoma", "R": "Renal",
        "H": "Head_Neck", "E": "Endometrial", "C": "Colorectal",
        "B": "Breast", "ES": "Esophageal", "SC": "Squamous_Cell",
        "BC": "Bladder", "BI": "Biliary", "MC": "Mucosal"
    }

    tissue_map = {
        "T": "Tumor",
        "B": "PBMC",
        "L": "tdLN",
        "N": "Normal_Adjacent",
        "M": "Metastatic"
    }

    adata.obs["cancer_type"] = adata.obs["cancer_code"].map(cancer_map)
    adata.obs["tissue_type"] = adata.obs["tissue_code"].map(tissue_map)

# =============================================================================
# 3. Filtering
# =============================================================================
print("Filtering CD8+ T cells...", flush=True)

if "gate_lineage" not in adata.obs.columns:
    raise ValueError("Missing required column: gate_lineage")

adata = adata[adata.obs["gate_lineage"] == "CD8_T"].copy()
print(f"After CD8 filter: {adata.n_obs:,} cells", flush=True)

print("Filtering tissues (Tumor / tdLN / PBMC)...", flush=True)

if "tissue_code" not in adata.obs.columns:
    raise ValueError("Missing required column: tissue_code")

adata = adata[adata.obs["tissue_code"].isin(TISSUES_TO_KEEP)].copy()
print(f"After tissue filter: {adata.n_obs:,} cells", flush=True)

# =============================================================================
# 4. Export for Seurat
# =============================================================================
print("Exporting for Seurat...", flush=True)

# Save filtered AnnData
h5ad_out = os.path.join(DATA_DIR, f"{EXPORT_NAME}.h5ad")
adata.write_h5ad(h5ad_out)

# Counts matrix (genes × cells)
counts = adata.X.T
if not sp.issparse(counts):
    counts = sp.csr_matrix(counts)
mmwrite(os.path.join(EXPORT_DIR, "counts.mtx"), counts.tocsc())

# Metadata
adata.obs.to_csv(os.path.join(EXPORT_DIR, "metadata.csv"))
adata.var.to_csv(os.path.join(EXPORT_DIR, "var.csv"))

# Barcodes and features
pd.DataFrame(adata.obs_names).to_csv(
    os.path.join(EXPORT_DIR, "barcodes.tsv"),
    sep="\t", header=False, index=False
)

pd.DataFrame(adata.var_names).to_csv(
    os.path.join(EXPORT_DIR, "features.tsv"),
    sep="\t", header=False, index=False
)

# Embeddings (if present)
for key, value in adata.obsm.items():
    arr = value.toarray() if sp.issparse(value) else np.asarray(value)
    df = pd.DataFrame(
        arr,
        index=adata.obs_names,
        columns=[f"{key}_{i+1}" for i in range(arr.shape[1])]
    )
    df.to_csv(os.path.join(EXPORT_DIR, f"obsm_{key}.csv"))

print("Done.", flush=True)
print(f"Final dataset: {adata.n_obs:,} cells × {adata.n_vars:,} genes", flush=True)

