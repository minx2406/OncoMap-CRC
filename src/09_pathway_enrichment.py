from pathlib import Path
import json

import gseapy
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent.parent

DATA_DIR = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"
FIGURES_DIR = RESULTS_DIR / "figures"

FIGURES_DIR.mkdir(parents=True, exist_ok=True)

results = pd.read_csv(
    DATA_DIR / "differential_expression_all.csv",
    dtype={"Gene_ID": str}
)

# Retain unambiguous gene symbols
results["Gene_Symbol"] = (
    results["Gene_Symbol"]
    .fillna("")
    .str.strip()
    .str.upper()
)

results = results[
    results["Gene_Symbol"].str.fullmatch(
        r"[A-Z0-9][A-Z0-9.-]*"
    )
].copy()

results = results[
    ~results["Gene_Symbol"].duplicated(keep=False)
]

library_name = "Reactome_2022"

library_file = DATA_DIR / f"{library_name}.json"

# Download and cache pathway definitions
if library_file.exists():

    with open(library_file) as file:
        pathways = json.load(file)

else:

    print("Downloading Reactome pathway library...")

    pathways = gseapy.get_library(
        name=library_name,
        organism="Human",
        min_size=1,
        max_size=100000
    )

    with open(library_file, "w") as file:
        json.dump(pathways, file)

# Construct tested-gene background
pathways = {
    name: set(g.upper() for g in symbols)
    for name, symbols in pathways.items()
}

annotated_genes = set().union(*pathways.values())

background = (
    set(results["Gene_Symbol"])
    & annotated_genes
)

assert len(background) > 0

print("Background genes:", len(background))

records = []

for regulation in [
    "Upregulated",
    "Downregulated"
]:

    query = set(
        results.loc[
            results["Regulation"] == regulation,
            "Gene_Symbol"
        ]
    ) & background

    print(regulation, "mapped genes:", len(query))

    for pathway_name, pathway_genes in pathways.items():

        measured = pathway_genes & background

        if not 10 <= len(measured) <= 500:
            continue

        overlap = query & measured

        pvalue = hypergeom.sf(
            len(overlap) - 1,
            len(background),
            len(measured),
            len(query)
        )

        records.append({
            "Regulation": regulation,
            "Pathway": pathway_name,
            "Overlap": len(overlap),
            "Pathway_Size": len(measured),
            "Query_Size": len(query),
            "Background_Size": len(background),
            "P_Value": pvalue,
            "Genes": ";".join(sorted(overlap))
        })

enrichment = pd.DataFrame(records)

assert not enrichment.empty

# Correct across all tested pathways
enrichment["Adjusted_P_Value"] = multipletests(
    enrichment["P_Value"],
    method="fdr_bh"
)[1]

enrichment = enrichment.sort_values(
    "Adjusted_P_Value"
)

significant = enrichment[
    enrichment["Adjusted_P_Value"] < 0.05
]

enrichment.to_csv(
    RESULTS_DIR / "pathway_enrichment_all.csv",
    index=False
)

significant.to_csv(
    RESULTS_DIR / "significant_pathways.csv",
    index=False
)

print("\nSIGNIFICANT BIOLOGICAL PATHWAYS")
print("Total:", len(significant))

print(significant[
    [
        "Regulation",
        "Pathway",
        "Overlap",
        "Adjusted_P_Value"
    ]
].head(15).to_string(index=False))

# Scientific pathway visualization
fig, axes = plt.subplots(
    1, 2,
    figsize=(16, 8)
)

colors = {
    "Upregulated": "#dc2626",
    "Downregulated": "#2563eb"
}

for ax, regulation in zip(
    axes,
    colors.keys()
):

    top = significant[
        significant["Regulation"] == regulation
    ].head(10).copy()

    if top.empty:

        ax.text(
            0.5, 0.5,
            "No significant pathways",
            ha="center"
        )

        ax.set_axis_off()
        continue

    top["Score"] = -np.log10(
        top["Adjusted_P_Value"].clip(lower=1e-300)
    )

    ax.barh(
        top["Pathway"],
        top["Score"],
        color=colors[regulation]
    )

    ax.invert_yaxis()
    ax.set_xlabel("-Log10 Adjusted P-value")
    ax.set_title(regulation + " gene pathways")

fig.suptitle(
    "Colorectal Cancer Reactome Pathway Enrichment"
)

fig.tight_layout()

fig.savefig(
    FIGURES_DIR / "06_pathway_enrichment.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("\nPathway enrichment completed successfully!")