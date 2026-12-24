from pathlib import Path

import GEOparse
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "data" / "raw"
OUTPUT_DIR = BASE_DIR / "data" / "processed"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

DATASETS = {
    "GSE44076": 246,
    "GSE23878": 59
}

for accession, expected_samples in DATASETS.items():

    print("\n" + "=" * 60)
    print("Processing:", accession)
    print("=" * 60)

    file_path = RAW_DIR / f"{accession}_family.soft.gz"

    gse = GEOparse.get_GEO(
        filepath=str(file_path),
        silent=True
    )

    assert len(gse.gsms) == expected_samples

    expression_columns = []
    metadata_records = []

    for sample_id, gsm in gse.gsms.items():

        # Extract probe-level expression values
        values = gsm.table.set_index("ID_REF")["VALUE"]

        if not values.index.is_unique:
            raise ValueError(f"Duplicate probes in {sample_id}")

        values = pd.to_numeric(values, errors="coerce")
        expression_columns.append(values.rename(sample_id))

        # Extract sample metadata
        record = {"Sample_ID": sample_id}

        for key, value in gsm.metadata.items():
            record[key] = " | ".join(map(str, value))

        metadata_records.append(record)

    # Assemble expression matrix
    expression = pd.concat(expression_columns, axis=1)
    metadata = pd.DataFrame(metadata_records)

    assert expression.columns.tolist() == metadata["Sample_ID"].tolist()

    # Save expression and metadata
    expression.to_csv(
        OUTPUT_DIR / f"{accession}_expression.csv.gz",
        compression="gzip"
    )

    metadata.to_csv(
        OUTPUT_DIR / f"{accession}_metadata.csv",
        index=False
    )

    # Save microarray annotation
    for platform_id, gpl in gse.gpls.items():

        gpl.table.to_csv(
            OUTPUT_DIR / f"{platform_id}_annotation.csv",
            index=False
        )

        print("Platform:", platform_id)
        print("Annotation columns:", gpl.table.columns.tolist())

    print("Expression matrix:", expression.shape)
    print("Number of samples:", len(metadata))
    print("Missing expression values:", expression.isna().sum().sum())

    print("\nSample metadata preview:")

    preview_columns = [
        col for col in [
            "Sample_ID",
            "title",
            "source_name_ch1",
            "characteristics_ch1"
        ]
        if col in metadata.columns
    ]

    print(metadata[preview_columns].head(5).to_string(index=False))

    if "source_name_ch1" in metadata.columns:
        print("\nTissue categories:")
        print(metadata["source_name_ch1"].value_counts())

    print("\nExtraction successful!")

    del gse, expression, metadata, expression_columns

print("\nAll expression datasets extracted successfully!")