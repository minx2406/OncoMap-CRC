# OncoMap-CRC

### Colorectal Cancer Transcriptomics, Candidate
### Biomarker Identification and Machine Learning

![Python](https://img.shields.io/badge/Python-3.13-blue)
![Research](https://img.shields.io/badge/Research-Bioinformatics-teal)
![Machine Learning](https://img.shields.io/badge/Machine%20Learning-scikit--learn-orange)
![License](https://img.shields.io/badge/Code%20License-MIT-green)

## Project Overview

OncoMap-CRC is an independent computational
biotechnology research project investigating
colorectal cancer-associated gene expression
patterns through transcriptomic analysis,
statistical testing, machine learning and
biological pathway enrichment.

The project integrates two independent human
microarray datasets from NCBI GEO.

## Key Results

| Research parameter | Result |
|---|---:|
| GEO datasets | 2 |
| Tissue specimens | 305 |
| Common genes analyzed | 17,213 |
| Matched discovery patient pairs | 98 |
| Differentially expressed genes | 1,556 |
| Upregulated genes | 708 |
| Downregulated genes | 848 |
| Predictive gene panel | 20 |
| Significant pathway-direction results | 117 |
| Internal CV mean accuracy | 99.50% |
| External validation accuracy | 98.31% |
| Scientific figures generated | 8 |

## Computational Workflow

```mermaid
flowchart TD
    A[NCBI GEO Datasets] --> B[Quality Control]
    B --> C[Cross-Platform Gene Mapping]
    C --> D[Differential Expression]
    D --> E[Candidate Gene Identification]
    C --> F[Patient-Grouped Machine Learning]
    F --> G[Independent External Validation]
    D --> H[Reactome Pathway Enrichment]
    G --> I[Research Report]
    H --> I
```

## Datasets

### Discovery Cohort — GSE44076

- 98 colorectal tumor tissues
- 98 matched normal tissues
- 50 healthy donor tissues
- Affymetrix GPL13667 platform
- 246 tissue specimens

### External Validation — GSE23878

- 35 colorectal tumor tissues
- 24 non-cancerous tissues
- Affymetrix GPL570 platform
- 59 tissue specimens

Dataset sources:

- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44076
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23878

## Statistical Methodology

- Probe-to-gene mapping using Entrez Gene IDs
- Cross-platform gene harmonization
- Paired differential expression analysis
- Benjamini-Hochberg FDR correction
- Principal component analysis
- Within-sample expression ranking
- Training-fold-specific feature selection
- Patient-grouped five-fold cross-validation
- Independent external validation
- Hypergeometric pathway enrichment analysis

Differential expression selection criteria:

- Adjusted p-value < 0.05
- Absolute log2 fold change >= 1

## Machine Learning Models

- Logistic Regression
- Random Forest

### Internal Cross-Validation

| Metric | Logistic Regression | Random Forest |
|---|---:|---:|
| Accuracy | 0.9950 | 0.9950 |
| Balanced accuracy | 0.9950 | 0.9950 |
| Sensitivity | 0.9900 | 0.9900 |
| Specificity | 1.0000 | 1.0000 |
| F1-score | 0.9949 | 0.9949 |
| ROC-AUC | 1.0000 | 1.0000 |

### Independent External Validation

| Metric | Logistic Regression | Random Forest |
|---|---:|---:|
| Accuracy | 0.9831 | 0.9831 |
| Balanced accuracy | 0.9857 | 0.9857 |
| Precision | 1.0000 | 1.0000 |
| Sensitivity | 0.9714 | 0.9714 |
| Specificity | 1.0000 | 1.0000 |
| F1-score | 0.9855 | 0.9855 |
| ROC-AUC | 1.0000 | 1.0000 |

Both models correctly classified 58 of 59
external tissue specimens.

The external dataset was not used to retrain
the final models.

## Final 20-Gene Predictive Panel

| Gene | Log2 fold change |
|---|---:|
| KIAA1199 | 2.5530 |
| CLDN1 | 3.2883 |
| ETV4 | 3.2104 |
| OTOP2 | -4.5715 |
| CDH3 | 3.0327 |
| CA7 | -4.6510 |
| GTF2IRD1 | 2.3728 |
| SLC6A6 | 0.9709 |
| FOXQ1 | 5.1685 |
| C7orf68 | 2.2889 |
| BEST4 | -4.1673 |
| NONO | 1.1491 |
| XPOT | 1.4655 |
| PPM1H | 2.5728 |
| TMEM206 | 1.8734 |
| ABCA8 | -1.3113 |
| ABCG2 | -3.9006 |
| BMP3 | -2.2202 |
| TMEM100 | -3.4271 |
| MMP7 | 3.7648 |

These genes represent computationally selected
predictive features rather than clinically
validated diagnostic biomarkers.

## Biological Pathway Enrichment

Reactome pathway over-representation analysis
identified:

- 88 significant results for upregulated genes
- 29 significant results for downregulated genes

Representative enriched processes include:

- DNA replication
- Chromosome maintenance
- DNA strand elongation
- Mitotic spindle checkpoint
- Mitotic metaphase and anaphase

## Repository Structure

```text
OncoMap-CRC/
├── src/
│   ├── 01_download_datasets.py
│   ├── 02_extract_expression.py
│   ├── 03_quality_control.py
│   ├── 04_gene_mapping.py
│   ├── 05_differential_expression.py
│   ├── 06_visualize_genes.py
│   ├── 07_train_models.py
│   ├── 08_external_validation.py
│   ├── 09_pathway_enrichment.py
│   └── 10_final_results.py
├── docs/
│   ├── research_report.md
│   └── data_checksums.sha256
├── results/
├── requirements.txt
├── README.md
└── LICENSE
```

## Technology Stack

- Python
- NumPy
- Pandas
- SciPy
- Scikit-learn
- Statsmodels
- Matplotlib
- Seaborn
- GEOparse
- GSEApy
- Joblib

## Reproduce the Analysis

Create and activate the Python environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Create the required directories:

```bash
mkdir -p data/raw data/processed models
mkdir -p results/figures
```

Execute the complete research pipeline:

```bash
for script in src/[0-9][0-9]_*.py; do
    python "$script" || break
done
```

An internet connection is required for the
initial dataset and pathway library acquisition.

After all scripts have completed successfully,
verify the original input file checksums:

```bash
shasum -a 256 -c docs/data_checksums.sha256
```

Checksum differences should be investigated
before treating a reproduction as equivalent.

## Research Report

The complete research methodology, results,
discussion and limitations are available in:

[Read the full research report](docs/research_report.md)

## Research Limitations

- Limited external cohort size.
- Potential microarray platform and cohort effects.
- No patient-level confidence intervals.
- No prospective clinical evaluation.
- No experimental validation of candidate genes.
- No survival analysis.
- Perfect observed ROC-AUC requires further
  independent replication.

This project is intended for academic and
exploratory research, not clinical diagnosis.

## Related Research Project

[DrugTarget-AI](https://github.com/minx2406/DrugTarget-AI)

Machine learning-based drug-target binding
affinity prediction using molecular fingerprints,
protein sequence features and generalization
analysis.

## Author

**Muskan**

B.Tech Biotechnology

Jaypee Institute of Information Technology, Noida

Research interests:

- Bioinformatics
- Computational Biology
- Cancer Genomics
- Machine Learning in Biotechnology
- Drug Discovery

[GitHub Profile](https://github.com/minx2406)

## Acknowledgements

The project incorporates AI-assisted programming,
research guidance and documentation.

Public dataset contributors are acknowledged
for providing the original research data.

## License

MIT license for project code only.

External datasets and biological resources
remain subject to their respective terms.