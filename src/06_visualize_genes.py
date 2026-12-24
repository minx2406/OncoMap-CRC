from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from sklearn.decomposition import PCA

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results" / "figures"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

sns.set_theme(style="whitegrid")

results = pd.read_csv(
    DATA_DIR / "differential_expression_all.csv",
    dtype={"Gene_ID": str}
)

expression = pd.read_csv(
    DATA_DIR / "GSE44076_gene_expression.csv.gz",
    index_col=0
)

expression.index = expression.index.astype(str)
expression = expression.loc[results["Gene_ID"]]

metadata = pd.read_csv(
    DATA_DIR / "discovery_sample_labels.csv"
).set_index("Sample_ID")

metadata = metadata.loc[expression.columns]

colors = {
    "Upregulated": "#dc2626",
    "Downregulated": "#2563eb",
    "Not Significant": "#a3a3a3"
}

tissue_colors = {
    "Tumor": "#dc2626",
    "Adjacent": "#2563eb",
    "Healthy": "#16a34a"
}

# 1. VOLCANO PLOT

results["Negative_Log10_FDR"] = -np.log10(
    results["Adjusted_P_Value"].clip(lower=1e-300)
)

fig, ax = plt.subplots(figsize=(10, 7))

for group, color in colors.items():

    subset = results[results["Regulation"] == group]

    ax.scatter(
        subset["Log2_Fold_Change"],
        subset["Negative_Log10_FDR"],
        color=color,
        label=f"{group} ({len(subset)})",
        s=9,
        alpha=0.65
    )

ax.axvline(-1, linestyle="--", color="black")
ax.axvline(1, linestyle="--", color="black")
ax.axhline(-np.log10(0.05), linestyle="--", color="black")

ax.set_xlabel("Log2 Fold Change")
ax.set_ylabel("-Log10 Adjusted P-value")
ax.set_title("Colorectal Cancer Differential Gene Expression")
ax.legend()

fig.tight_layout()

fig.savefig(
    RESULTS_DIR / "01_volcano_plot.png",
    dpi=300
)

plt.close(fig)

# 2. GENE EXPRESSION HEATMAP

top = results[
    results["Regulation"] != "Not Significant"
].nsmallest(30, "Adjusted_P_Value")

heatmap = expression.loc[top["Gene_ID"]].copy()

gene_labels = top["Gene_Symbol"].fillna(
    top["Gene_ID"]
)

heatmap.index = gene_labels.tolist()

# Arrange samples by tissue group
group_order = ["Healthy", "Adjacent", "Tumor"]

ordered_samples = []

for group in group_order:

    ordered_samples.extend(
        metadata[metadata["Group"] == group].index.tolist()
    )

heatmap = heatmap[ordered_samples]

# Gene-wise Z-score for visualization only
heatmap = heatmap.sub(
    heatmap.mean(axis=1), axis=0
).div(
    heatmap.std(axis=1).replace(0, np.nan),
    axis=0
)

fig, ax = plt.subplots(figsize=(13, 10))

sns.heatmap(
    heatmap,
    cmap="vlag",
    center=0,
    xticklabels=False,
    yticklabels=True,
    ax=ax,
    cbar_kws={"label": "Gene-wise Z-score"}
)

ax.set_title("Top 30 Differentially Expressed Genes")
ax.set_ylabel("Candidate Genes")

ax.axvline(50, color="black", linewidth=2)
ax.axvline(148, color="black", linewidth=2)

ax.set_xticks([25, 99, 197])
ax.set_xticklabels(group_order)

fig.tight_layout()

fig.savefig(
    RESULTS_DIR / "02_gene_heatmap.png",
    dpi=300
)

plt.close(fig)

# 3. PCA ANALYSIS

# Select 2,000 most variable genes for exploratory PCA
variable_genes = expression.var(axis=1).nlargest(
    2000
).index

pca_input = expression.loc[variable_genes].T

pca = PCA(n_components=2, random_state=42)

coordinates = pca.fit_transform(pca_input)

pca_df = pd.DataFrame(
    coordinates,
    columns=["PC1", "PC2"],
    index=expression.columns
)

pca_df["Group"] = metadata["Group"]

variance = pca.explained_variance_ratio_ * 100

fig, ax = plt.subplots(figsize=(9, 7))

sns.scatterplot(
    data=pca_df,
    x="PC1",
    y="PC2",
    hue="Group",
    palette=tissue_colors,
    s=65,
    alpha=0.8,
    ax=ax
)

ax.set_xlabel(f"PC1 ({variance[0]:.1f}% variance)")
ax.set_ylabel(f"PC2 ({variance[1]:.1f}% variance)")
ax.set_title("PCA of Colorectal Tissue Expression Profiles")

fig.tight_layout()

fig.savefig(
    RESULTS_DIR / "03_pca_plot.png",
    dpi=300
)

plt.close(fig)

# 4. DIFFERENTIAL EXPRESSION SUMMARY

counts = results["Regulation"].value_counts().reindex(
    list(colors),
    fill_value=0
)

fig, ax = plt.subplots(figsize=(8, 6))

bars = ax.bar(
    counts.index,
    counts.values,
    color=[colors[group] for group in counts.index]
)

ax.bar_label(bars, padding=4)
ax.set_ylim(0, max(counts.values) * 1.12)
ax.set_ylabel("Number of Genes")
ax.set_title("Differential Gene Expression Summary")

fig.tight_layout()

fig.savefig(
    RESULTS_DIR / "04_expression_summary.png",
    dpi=300
)

plt.close(fig)

print("\nDIFFERENTIAL EXPRESSION SUMMARY")
print(counts)

print("\nPCA explained variance:", variance)

print("\nAll four scientific figures generated!")
print("Saved in:", RESULTS_DIR)