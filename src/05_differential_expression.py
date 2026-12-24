from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import ttest_rel
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"

# Load discovery dataset
expression = pd.read_csv(
    DATA_DIR / "GSE44076_gene_expression.csv.gz",
    index_col=0
)

metadata = pd.read_csv(
    DATA_DIR / "GSE44076_metadata.csv"
)

common_genes = pd.read_csv(
    DATA_DIR / "common_genes.csv"
)["Gene_ID"].astype(str)

expression.index = expression.index.astype(str)
expression = expression.loc[common_genes.tolist()]

# Extract patient identifiers
metadata["Patient_ID"] = metadata[
    "characteristics_ch1"
].str.extract(
    r"(?i)individual id:\s*([^|]+)"
)[0].str.strip()

assert metadata["Patient_ID"].notna().all()

# Assign tissue groups
group_mapping = {
    "Primary colon adenocarcinoma cells": "Tumor",
    "Normal distant colon mucosa cells": "Adjacent",
    "Healthy colon mucosa cells": "Healthy"
}

metadata["Group"] = metadata["source_name_ch1"].map(
    group_mapping
)

assert metadata["Group"].notna().all()

metadata.to_csv(
    DATA_DIR / "discovery_sample_labels.csv",
    index=False
)

# Identify matched tumor-normal samples
tumor = metadata[
    metadata["Group"] == "Tumor"
].set_index("Patient_ID")

normal = metadata[
    metadata["Group"] == "Adjacent"
].set_index("Patient_ID")

assert tumor.index.is_unique
assert normal.index.is_unique

patients = sorted(
    set(tumor.index) & set(normal.index)
)

assert len(patients) == 98

healthy_ids = set(
    metadata.loc[
        metadata["Group"] == "Healthy",
        "Patient_ID"
    ]
)

assert len(healthy_ids) == 50
assert not healthy_ids.intersection(patients)

tumor_values = expression[
    tumor.loc[patients, "Sample_ID"].tolist()
].to_numpy()

normal_values = expression[
    normal.loc[patients, "Sample_ID"].tolist()
].to_numpy()

# Paired statistical test
statistics, pvalues = ttest_rel(
    tumor_values,
    normal_values,
    axis=1
)

pvalues = np.where(
    np.isfinite(pvalues),
    pvalues,
    1.0
)

# Benjamini-Hochberg correction
adjusted_pvalues = multipletests(
    pvalues,
    method="fdr_bh"
)[1]

# Difference in log2 RMA expression
log2fc = (
    tumor_values - normal_values
).mean(axis=1)

results = pd.DataFrame({
    "Gene_ID": expression.index,
    "Log2_Fold_Change": log2fc,
    "T_Statistic": statistics,
    "P_Value": pvalues,
    "Adjusted_P_Value": adjusted_pvalues
})

# Classify differential expression
results["Regulation"] = "Not Significant"

results.loc[
    (results["Adjusted_P_Value"] < 0.05) &
    (results["Log2_Fold_Change"] >= 1),
    "Regulation"
] = "Upregulated"

results.loc[
    (results["Adjusted_P_Value"] < 0.05) &
    (results["Log2_Fold_Change"] <= -1),
    "Regulation"
] = "Downregulated"

# Attach gene symbols
mapping = pd.read_csv(
    DATA_DIR / "GSE44076_probe_gene_mapping.csv",
    dtype=str
)

symbols = mapping.groupby("Gene_ID")[
    "Gene_Symbol"
].agg(
    lambda x: " | ".join(
        sorted(set(x.dropna()))
    )
)

results["Gene_Symbol"] = results[
    "Gene_ID"
].map(symbols)

results = results.sort_values(
    "Adjusted_P_Value"
)

significant = results[
    results["Regulation"] != "Not Significant"
]

# Save statistical results
results.to_csv(
    DATA_DIR / "differential_expression_all.csv",
    index=False
)

significant.to_csv(
    DATA_DIR / "significant_genes.csv",
    index=False
)

print("\n" + "=" * 60)
print("DIFFERENTIAL GENE EXPRESSION RESULTS")
print("=" * 60)

print("Matched patients:", len(patients))
print("Genes tested:", len(results))
print("Significant genes:", len(significant))

print("\nRegulation summary:")
print(results["Regulation"].value_counts())

print("\nTop 15 candidate genes:")

print(significant[
    [
        "Gene_ID",
        "Gene_Symbol",
        "Log2_Fold_Change",
        "Adjusted_P_Value",
        "Regulation"
    ]
].head(15).to_string(index=False))

print("\nDifferential expression analysis successful!")