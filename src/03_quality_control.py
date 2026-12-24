from pathlib import Path

import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"

datasets = {
    "GSE44076": "GPL13667",
    "GSE23878": "GPL570"
}

for accession, platform in datasets.items():

    print("\n" + "=" * 60)
    print("QUALITY CONTROL:", accession)
    print("=" * 60)

    expression = pd.read_csv(
        DATA_DIR / f"{accession}_expression.csv.gz",
        index_col=0
    )

    metadata = pd.read_csv(
        DATA_DIR / f"{accession}_metadata.csv"
    )

    annotation = pd.read_csv(
        DATA_DIR / f"{platform}_annotation.csv",
        low_memory=False
    )

    print("\nDATASET DIMENSIONS")
    print("Probes:", expression.shape[0])
    print("Samples:", expression.shape[1])

    assert expression.columns.tolist() == metadata["Sample_ID"].tolist()

    values = expression.to_numpy(dtype=float)

    print("\nDATA QUALITY")
    print("Missing values:", np.isnan(values).sum())
    print("Infinite values:", np.isinf(values).sum())
    print("Duplicate probes:", expression.index.duplicated().sum())
    print("Duplicate samples:", metadata["Sample_ID"].duplicated().sum())

    print("\nEXPRESSION DISTRIBUTION")

    for q in [0, 1, 25, 50, 75, 99, 100]:
        print(f"Percentile {q}:", np.nanpercentile(values, q))

    print("\nTISSUE GROUPS")
    print(metadata["source_name_ch1"].value_counts())

    print("\nSAMPLE TITLES BY TISSUE GROUP")

    for group, rows in metadata.groupby("source_name_ch1"):
        print("\nGroup:", group)
        print(rows["title"].head(5).tolist())

        if "characteristics_ch1" in rows.columns:
            print(rows["characteristics_ch1"].head(2).tolist())

    print("\nDATA PROCESSING INFORMATION")

    if "data_processing" in metadata.columns:
        for item in metadata["data_processing"].dropna().unique()[:2]:
            print(str(item)[:1000])

    print("\nPLATFORM ANNOTATION")
    print("Platform:", platform)
    print("Annotation records:", len(annotation))
    print("Annotation columns:", annotation.columns.tolist())

    print("\nQuality control inspection complete!")

print("\nAll datasets inspected successfully!")