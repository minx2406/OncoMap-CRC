from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"
FIGURES_DIR = RESULTS_DIR / "figures"

sns.set_theme(style="whitegrid")

# Load model evaluation results
cv = pd.read_csv(
    RESULTS_DIR / "cross_validation_metrics.csv"
)

external = pd.read_csv(
    RESULTS_DIR / "external_validation_metrics.csv"
)

metrics = [
    "Accuracy",
    "Sensitivity",
    "Specificity",
    "ROC_AUC"
]

internal = cv.groupby("Model")[metrics].mean()

internal = internal.reset_index()
internal["Validation"] = "Internal CV"

external_summary = external[
    ["Model"] + metrics
].copy()

external_summary["Validation"] = "External"

comparison = pd.concat(
    [internal, external_summary],
    ignore_index=True
)

comparison.to_csv(
    RESULTS_DIR / "final_model_comparison.csv",
    index=False
)

plot_data = comparison.melt(
    id_vars=["Model", "Validation"],
    value_vars=metrics,
    var_name="Metric",
    value_name="Score"
)

# Figure 7: Model performance comparison
fig, axes = plt.subplots(
    1, 2, figsize=(14, 6),
    sharey=True
)

for ax, model in zip(
    axes,
    ["Logistic Regression", "Random Forest"]
):

    sns.barplot(
        data=plot_data[
            plot_data["Model"] == model
        ],
        x="Metric",
        y="Score",
        hue="Validation",
        palette=["#64748b", "#0d9488"],
        ax=ax
    )

    ax.set_ylim(0, 1.12)
    ax.set_title(model)
    ax.set_ylabel("Score")
    ax.set_xlabel("")

    for container in ax.containers:
        ax.bar_label(
            container,
            fmt="%.3f",
            fontsize=9
        )

fig.suptitle(
    "Internal and Independent External Validation"
)

fig.tight_layout()

fig.savefig(
    FIGURES_DIR / "07_model_comparison.png",
    dpi=300
)

plt.close(fig)

# Figure 8: External confusion matrices
fig, axes = plt.subplots(
    1, 2,
    figsize=(11, 5)
)

for ax, (_, row) in zip(
    axes,
    external.iterrows()
):

    matrix = [
        [
            row["True_Negatives"],
            row["False_Positives"]
        ],
        [
            row["False_Negatives"],
            row["True_Positives"]
        ]
    ]

    sns.heatmap(
        matrix,
        annot=True,
        fmt=".0f",
        cmap="Blues",
        cbar=False,
        vmin=0,
        vmax=35,
        xticklabels=["Normal", "Tumor"],
        yticklabels=["Normal", "Tumor"],
        ax=ax
    )

    ax.set_title(row["Model"])
    ax.set_xlabel("Predicted")
    ax.set_ylabel("Actual")

fig.suptitle("External Validation Confusion Matrices")

fig.tight_layout()

fig.savefig(
    FIGURES_DIR / "08_confusion_matrices.png",
    dpi=300
)

plt.close(fig)

# Print pathway summary
pathways = pd.read_csv(
    RESULTS_DIR / "significant_pathways.csv"
)

print("\nSIGNIFICANT PATHWAY COUNTS")
print(pathways["Regulation"].value_counts())
print("Total:", len(pathways))

# Identify final model genes
selected = pd.read_csv(
    DATA_DIR / "selected_model_genes.csv",
    dtype=str
)

de = pd.read_csv(
    DATA_DIR / "differential_expression_all.csv",
    dtype={"Gene_ID": str}
)

selected = selected.merge(
    de[
        [
            "Gene_ID",
            "Gene_Symbol",
            "Log2_Fold_Change",
            "Adjusted_P_Value"
        ]
    ],
    on="Gene_ID",
    how="left"
)

print("\nFINAL 20 MODEL GENES")
print(selected.to_string(index=False))

selected.to_csv(
    DATA_DIR / "final_gene_panel.csv",
    index=False
)

print("\nAll final research figures generated!")