from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
    roc_curve,
    confusion_matrix
)

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = BASE_DIR / "data" / "processed"
MODELS_DIR = BASE_DIR / "models"
RESULTS_DIR = BASE_DIR / "results"
FIGURES_DIR = RESULTS_DIR / "figures"

FIGURES_DIR.mkdir(parents=True, exist_ok=True)

# Load independent validation dataset
expression = pd.read_csv(
    DATA_DIR / "GSE23878_gene_expression.csv.gz",
    index_col=0
)

expression.index = expression.index.astype(str)

metadata = pd.read_csv(
    DATA_DIR / "GSE23878_metadata.csv"
).set_index("Sample_ID")

metadata = metadata.loc[expression.columns]

# Assign actual tissue labels
label_mapping = {
    "colon tumour": 1,
    "normal paired tissue": 0
}

y = metadata["source_name_ch1"].map(
    label_mapping
)

assert y.notna().all()
assert (y == 1).sum() == 35
assert (y == 0).sum() == 24

print("External samples:", len(y))
print("Cancer tissues:", (y == 1).sum())
print("Non-cancerous tissues:", (y == 0).sum())

models = {
    "Logistic Regression": "logistic_regression.joblib",
    "Random Forest": "random_forest.joblib"
}

records = []

fig, ax = plt.subplots(figsize=(8, 7))

for name, filename in models.items():

    print(f"\nEvaluating {name}...")

    saved = joblib.load(
        MODELS_DIR / filename
    )

    model = saved["model"]
    genes = saved["common_genes"]
    selected_genes = saved["selected_genes"]

    # Apply identical training preprocessing
    X = expression.loc[genes].rank(
        axis=0,
        pct=True
    ).T

    X = X[selected_genes]

    assert np.isfinite(X.to_numpy()).all()
    assert list(model.classes_) == [0, 1]

    # No model retraining
    probability = model.predict_proba(
        X
    )[:, 1]

    predicted = (probability >= 0.5).astype(int)

    tn, fp, fn, tp = confusion_matrix(
        y,
        predicted,
        labels=[0, 1]
    ).ravel()

    auc = roc_auc_score(y, probability)

    metrics = {
        "Model": name,
        "Accuracy": accuracy_score(y, predicted),
        "Balanced_Accuracy": balanced_accuracy_score(
            y, predicted
        ),
        "Precision": precision_score(
            y, predicted, zero_division=0
        ),
        "Sensitivity": recall_score(
            y, predicted, zero_division=0
        ),
        "Specificity": tn / (tn + fp),
        "F1": f1_score(
            y, predicted, zero_division=0
        ),
        "ROC_AUC": auc,
        "True_Positives": tp,
        "True_Negatives": tn,
        "False_Positives": fp,
        "False_Negatives": fn
    }

    records.append(metrics)

    fpr, tpr, _ = roc_curve(y, probability)

    ax.plot(
        fpr,
        tpr,
        linewidth=2,
        label=f"{name} (AUC = {auc:.3f})"
    )

# Save aggregate evaluation results
results = pd.DataFrame(records)

results.to_csv(
    RESULTS_DIR / "external_validation_metrics.csv",
    index=False
)

# ROC curve
ax.plot(
    [0, 1],
    [0, 1],
    "k--",
    label="Random ranking (AUC = 0.5)"
)

ax.set_xlabel("False Positive Rate")
ax.set_ylabel("True Positive Rate")
ax.set_title("Independent Colorectal Cancer Validation")
ax.legend(loc="lower right")

fig.tight_layout()

fig.savefig(
    FIGURES_DIR / "05_external_roc.png",
    dpi=300
)

plt.close(fig)

print("\nEXTERNAL VALIDATION RESULTS")
print(
    results.round(4).to_string(index=False)
)

print("\nExternal validation complete!")
print("No models were retrained.")