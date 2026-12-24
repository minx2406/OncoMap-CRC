from pathlib import Path

import joblib
import numpy as np
import pandas as pd

from scipy.stats import ttest_rel

from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
    confusion_matrix
)

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"
MODELS_DIR = BASE_DIR / "models"

RESULTS_DIR.mkdir(exist_ok=True)
MODELS_DIR.mkdir(exist_ok=True)

# Load discovery expression
expression = pd.read_csv(
    DATA_DIR / "GSE44076_gene_expression.csv.gz",
    index_col=0
)

expression.index = expression.index.astype(str)

genes = pd.read_csv(
    DATA_DIR / "common_genes.csv",
    dtype=str
)["Gene_ID"].tolist()

# Use within-sample percentile ranks
# for improved cross-platform comparability
X = expression.loc[genes].rank(
    axis=0,
    pct=True
).T

metadata = pd.read_csv(
    DATA_DIR / "discovery_sample_labels.csv"
).set_index("Sample_ID")

metadata = metadata.loc[X.index]

# Use matched tumor and adjacent tissues
metadata = metadata[
    metadata["Group"].isin(["Tumor", "Adjacent"])
].copy()

X = X.loc[metadata.index]

y = (metadata["Group"] == "Tumor").astype(int)
groups = metadata["Patient_ID"]

assert np.isfinite(X.to_numpy()).all()

N_FEATURES = 20

# Training-only gene selection
def select_genes(training_metadata):

    tumor = training_metadata[
        training_metadata["Group"] == "Tumor"
    ].set_index("Patient_ID")

    normal = training_metadata[
        training_metadata["Group"] == "Adjacent"
    ].set_index("Patient_ID")

    patients = sorted(
        set(tumor.index) & set(normal.index)
    )

    assert len(patients) * 2 == len(training_metadata)

    tumor_x = X.loc[
        tumor.loc[patients].index.map(
            lambda patient: tumor.loc[patient].name
        )
    ] if False else X.loc[
        training_metadata[
            training_metadata["Group"] == "Tumor"
        ].reset_index().set_index("Patient_ID")
        .loc[patients, "Sample_ID"].tolist()
    ]

    normal_x = X.loc[
        training_metadata[
            training_metadata["Group"] == "Adjacent"
        ].reset_index().set_index("Patient_ID")
        .loc[patients, "Sample_ID"].tolist()
    ]

    _, pvalues = ttest_rel(
        tumor_x.to_numpy(),
        normal_x.to_numpy(),
        axis=0
    )

    pvalues = np.where(
        np.isfinite(pvalues),
        pvalues,
        1.0
    )

    selected = np.argsort(
        pvalues,
        kind="stable"
    )[:N_FEATURES]

    return X.columns[selected].tolist()


def create_models():

    return {
        "Logistic Regression": make_pipeline(
            StandardScaler(),
            LogisticRegression(
                max_iter=2000,
                random_state=42
            )
        ),

        "Random Forest": RandomForestClassifier(
            n_estimators=200,
            max_depth=6,
            min_samples_leaf=2,
            random_state=42,
            n_jobs=2
        )
    }


# Evaluation metrics
def evaluate(actual, probability):

    predicted = (probability >= 0.5).astype(int)

    tn, fp, fn, tp = confusion_matrix(
        actual,
        predicted,
        labels=[0, 1]
    ).ravel()

    return {
        "Accuracy": accuracy_score(actual, predicted),
        "Balanced_Accuracy": balanced_accuracy_score(
            actual, predicted
        ),
        "Precision": precision_score(
            actual, predicted, zero_division=0
        ),
        "Sensitivity": recall_score(
            actual, predicted, zero_division=0
        ),
        "Specificity": tn / (tn + fp),
        "F1": f1_score(
            actual, predicted, zero_division=0
        ),
        "ROC_AUC": roc_auc_score(actual, probability)
    }


# Patient-wise five-fold cross-validation
cv = StratifiedGroupKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

records = []

print("Patients:", groups.nunique())
print("Samples:", len(X))
print("Available genes:", X.shape[1])

for fold, (train, test) in enumerate(
    cv.split(X, y, groups),
    start=1
):

    print(f"\nTraining fold {fold}/5")

    train_patients = set(groups.iloc[train])
    test_patients = set(groups.iloc[test])

    assert not train_patients.intersection(
        test_patients
    )

    selected_genes = select_genes(
        metadata.iloc[train]
    )

    X_train = X.iloc[train][selected_genes]
    X_test = X.iloc[test][selected_genes]

    for name, model in create_models().items():

        model.fit(X_train, y.iloc[train])

        probability = model.predict_proba(
            X_test
        )[:, 1]

        metrics = evaluate(
            y.iloc[test],
            probability
        )

        metrics["Model"] = name
        metrics["Fold"] = fold

        records.append(metrics)

        print(
            name,
            "| ROC-AUC:",
            round(metrics["ROC_AUC"], 4)
        )

# Save cross-validation results
results = pd.DataFrame(records)

results.to_csv(
    RESULTS_DIR / "cross_validation_metrics.csv",
    index=False
)

summary = results.groupby("Model")[
    [
        "Accuracy",
        "Balanced_Accuracy",
        "Sensitivity",
        "Specificity",
        "F1",
        "ROC_AUC"
    ]
].agg(["mean", "std"])

summary.to_csv(
    RESULTS_DIR / "cross_validation_summary.csv"
)

print("\nCROSS-VALIDATION SUMMARY")
print(summary.round(4).to_string())

# Train final models using all discovery patient pairs
selected_genes = select_genes(metadata)

for name, model in create_models().items():

    model.fit(X[selected_genes], y)

    filename = name.lower().replace(" ", "_")

    joblib.dump(
        {
            "model": model,
            "selected_genes": selected_genes,
            "common_genes": genes,
            "preprocessing": "within_sample_percentile_rank"
        },
        MODELS_DIR / f"{filename}.joblib"
    )

pd.DataFrame({
    "Gene_ID": selected_genes
}).to_csv(
    DATA_DIR / "selected_model_genes.csv",
    index=False
)

print("\nFinal models saved successfully!")
print("Selected genes:", len(selected_genes))
print("Machine learning analysis complete!")