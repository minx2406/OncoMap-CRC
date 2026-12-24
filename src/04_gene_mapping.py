from pathlib import Path

import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "processed"

DATASETS = {
    "GSE44076": ("GPL13667", "Entrez Gene"),
    "GSE23878": ("GPL570", "ENTREZ_GENE_ID")
}

gene_sets = {}

for accession, (platform, entrez_column) in DATASETS.items():

    print("\n" + "=" * 60)
    print("GENE MAPPING:", accession)
    print("=" * 60)

    expression = pd.read_csv(
        DATA_DIR / f"{accession}_expression.csv.gz",
        index_col=0
    )

    annotation = pd.read_csv(
        DATA_DIR / f"{platform}_annotation.csv",
        dtype=str,
        keep_default_na=False
    )

    expression.index = expression.index.astype(str)

    mapping = annotation[
        ["ID", entrez_column, "Gene Symbol"]
    ].copy()

    mapping.columns = [
        "Probe_ID", "Gene_ID", "Gene_Symbol"
    ]

    mapping["Probe_ID"] = mapping["Probe_ID"].str.strip()
    mapping["Gene_ID"] = (
        mapping["Gene_ID"].str.strip()
        .str.replace(r"\.0$", "", regex=True)
    )

    # Retain only unambiguous Entrez identifiers
    mapping = mapping[
        mapping["Gene_ID"].str.fullmatch(r"[1-9]\d*")
    ].copy()

    # Exclude probes with conflicting gene assignments
    conflicts = mapping.groupby("Probe_ID")["Gene_ID"].nunique()

    valid_probes = conflicts[conflicts == 1].index

    mapping = mapping[
        mapping["Probe_ID"].isin(valid_probes)
    ].copy()

    mapping = mapping.drop_duplicates("Probe_ID")

    # Match expression probes to gene identifiers
    probe_to_gene = mapping.set_index("Probe_ID")["Gene_ID"]

    mapped_probes = expression.index.intersection(
        probe_to_gene.index
    )

    mapped = expression.loc[mapped_probes].copy()

    mapped.index = probe_to_gene.loc[mapped_probes].values

    # Average probes belonging to the same gene
    gene_expression = mapped.groupby(level=0).mean()
    gene_expression.index.name = "Gene_ID"

    gene_expression.to_csv(
        DATA_DIR / f"{accession}_gene_expression.csv.gz",
        compression="gzip"
    )

    mapping.to_csv(
        DATA_DIR / f"{accession}_probe_gene_mapping.csv",
        index=False
    )

    gene_sets[accession] = set(gene_expression.index)

    print("Original probes:", len(expression))
    print("Mapped probes:", len(mapped_probes))
    print("Excluded probes:", len(expression) - len(mapped_probes))
    print("Unique genes:", len(gene_expression))
    print("Samples:", gene_expression.shape[1])

    print("\nGene mapping successful!")

# Identify genes measurable in both platforms
common_genes = sorted(
    gene_sets["GSE44076"] &
    gene_sets["GSE23878"],
    key=int
)

assert len(common_genes) > 0

pd.DataFrame({
    "Gene_ID": common_genes
}).to_csv(
    DATA_DIR / "common_genes.csv",
    index=False
)

print("\n" + "=" * 60)
print("CROSS-PLATFORM GENE MAPPING")
print("=" * 60)
print("Discovery genes:", len(gene_sets["GSE44076"]))
print("Validation genes:", len(gene_sets["GSE23878"]))
print("Common genes:", len(common_genes))

print("\nGene harmonization completed successfully!")