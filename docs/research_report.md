# OncoMap-CRC

## Cross-Platform Transcriptomic Analysis and 
## Machine Learning for Colorectal Cancer 
## Candidate Biomarker Identification

**Author:** Muskan

**Academic affiliation:** B.Tech Biotechnology,
Jaypee Institute of Information Technology, Noida

**Project type:** Independent computational
biotechnology research project

**Date:** December 2026

---

## 1. Abstract

Colorectal cancer is a complex disease associated
with alterations in gene expression and cellular
regulatory mechanisms. This project investigates
transcriptomic differences between colorectal
tumor and non-cancerous tissues using publicly
available gene expression datasets.

Two independent microarray datasets, GSE44076
and GSE23878, comprising 305 tissue specimens,
were analyzed. Cross-platform gene harmonization
identified 17,213 common genes.

Paired differential expression analysis identified
1,556 candidate genes, including 708 upregulated
and 848 downregulated genes.

Logistic Regression and Random Forest classifiers
were developed using a 20-gene expression panel.
Both models achieved approximately 99.5% mean
accuracy during internal patient-grouped
cross-validation and 98.31% accuracy on an
independent dataset.

Reactome pathway over-representation analysis
identified 117 significant pathway-direction
results, including pathways associated with DNA
replication, chromosome maintenance and mitosis.

These findings demonstrate the potential of
integrating transcriptomics, statistical analysis
and machine learning for exploratory colorectal
cancer biomarker research.

The results are computational research findings
and do not establish clinical diagnostic validity.

## 2. Research Objectives

- Identify differentially expressed genes in
  colorectal cancer tissues.
- Harmonize gene expression measurements across
  different microarray platforms.
- Develop a compact predictive gene panel.
- Evaluate machine learning models using
  patient-grouped cross-validation.
- Assess performance on an independent cohort.
- Investigate biological pathway enrichment.
- Establish a reproducible computational workflow.

## 3. Datasets

| Parameter | Discovery | External validation |
|---|---|---|
| GEO accession | GSE44076 | GSE23878 |
| Platform | GPL13667 | GPL570 |
| Tissue samples | 246 | 59 |
| Tumor tissues | 98 | 35 |
| Paired normal tissues | 98 | 24 |
| Healthy donor tissues | 50 | 0 |
| Original probes | 49,386 | 54,675 |
| Mapped genes | 19,040 | 20,486 |

Total tissue specimens: 305.

Common genes across platforms: 17,213.

The discovery cohort contains 98 matched
tumor-normal patient pairs and 50 healthy donor
samples.

Healthy donor samples were retained for
exploratory analysis but excluded from the
primary paired classification experiment.

The external dataset contains 59 tissue specimens,
not 59 independent patients.

## 4. Methodology

### 4.1 Data Acquisition

Gene expression matrices, sample metadata and
platform annotations were obtained from the NCBI
Gene Expression Omnibus using GEOparse.

### 4.2 Quality Control

Both datasets were inspected for:

- Missing expression values
- Infinite values
- Duplicate probes
- Duplicate sample identifiers
- Expression value distributions
- Tissue classifications
- Platform annotations

No missing values, infinite values, duplicate
probes or duplicate sample identifiers were
detected.

The original processed expression scales were
retained without applying an additional
logarithmic transformation.

### 4.3 Cross-Platform Gene Harmonization

Microarray probes were mapped to Entrez Gene
identifiers using platform-specific annotations.

Ambiguous mappings were excluded, and multiple
probes assigned to the same gene were aggregated.

A common feature space of 17,213 genes was
established across the two datasets.

### 4.4 Differential Expression Analysis

Differential expression was evaluated using
paired statistical tests across 98 matched
tumor-normal patient pairs.

The Benjamini-Hochberg procedure was applied to
control the false discovery rate.

Candidate genes were selected using:

- Adjusted p-value < 0.05
- Absolute log2 fold change >= 1

Log2 fold changes were calculated using the
discovery cohort's processed RMA expression scale.

### 4.5 Exploratory Visualization

The following visualization approaches were used:

- Volcano plot
- Gene expression heatmap
- Principal component analysis
- Differential expression summary

These figures characterize the discovery dataset
and are not independent measures of predictive
performance.

### 4.6 Machine Learning

Two supervised classification algorithms were
evaluated:

- Logistic Regression
- Random Forest

Within-sample expression ranking was used to
reduce sensitivity to differences in expression
scales between microarray platforms.

Twenty predictive genes were selected through
training-fold-specific feature selection.

Five-fold patient-grouped cross-validation was
used to prevent matched specimens from the same
patient appearing across the training and
validation partitions.

Final models were subsequently fitted using
the complete paired discovery dataset.

### 4.7 External Validation

The final models were evaluated on GSE23878.

The selected gene panel and trained model
parameters were retained without retraining
on external validation samples.

Evaluation metrics included accuracy,
balanced accuracy, sensitivity, specificity,
precision, F1-score and ROC-AUC.

### 4.8 Pathway Enrichment

Reactome_2022 gene sets were obtained using
GSEApy and Enrichr resources.

Upregulated and downregulated genes were
analyzed separately using hypergeometric
over-representation tests.

The measured, pathway-annotated genes were
used as the statistical background.

Multiple-testing correction was applied across
the tested pathway-direction combinations.

## 5. Results

### 5.1 Differential Expression

| Regulation | Number of genes |
|---|---:|
| Upregulated | 708 |
| Downregulated | 848 |
| Not meeting selection criteria | 15,657 |
| Total tested | 17,213 |

A total of 1,556 genes satisfied the predefined
differential expression criteria.

Prominent expression changes were observed in
CA7, ETV4, KIAA1199, GUCA2B, CLDN1, OTOP2,
BEST4, AQP8 and FOXQ1.

### 5.2 Principal Component Analysis

| Component | Explained variance |
|---|---:|
| PC1 | 43.39% |
| PC2 | 14.45% |
| Combined | 57.84% |

### 5.3 Internal Cross-Validation

| Metric | Logistic Regression | Random Forest |
|---|---:|---:|
| Mean accuracy | 0.9950 | 0.9950 |
| Balanced accuracy | 0.9950 | 0.9950 |
| Sensitivity | 0.9900 | 0.9900 |
| Specificity | 1.0000 | 1.0000 |
| F1-score | 0.9949 | 0.9949 |
| ROC-AUC | 1.0000 | 1.0000 |

The standard deviation of accuracy across
the five folds was approximately 0.0112
for both models.

### 5.4 Independent External Validation

| Metric | Logistic Regression | Random Forest |
|---|---:|---:|
| Accuracy | 0.9831 | 0.9831 |
| Balanced accuracy | 0.9857 | 0.9857 |
| Precision | 1.0000 | 1.0000 |
| Sensitivity | 0.9714 | 0.9714 |
| Specificity | 1.0000 | 1.0000 |
| F1-score | 0.9855 | 0.9855 |
| ROC-AUC | 1.0000 | 1.0000 |

Both models correctly classified 58 of the
59 external tissue specimens.

| Classification outcome | Count per model |
|---|---:|
| True positives | 34 |
| True negatives | 24 |
| False positives | 0 |
| False negatives | 1 |

### 5.5 Final 20-Gene Predictive Panel

| Entrez ID | Gene | Log2 FC | Adjusted p-value |
|---:|---|---:|---:|
| 57214 | KIAA1199 | 2.5530 | 5.781965e-54 |
| 9076 | CLDN1 | 3.2883 | 2.825705e-53 |
| 2118 | ETV4 | 3.2104 | 2.599795e-54 |
| 92736 | OTOP2 | -4.5715 | 5.888264e-53 |
| 1001 | CDH3 | 3.0327 | 8.963899e-53 |
| 766 | CA7 | -4.6510 | 1.167819e-54 |
| 9569 | GTF2IRD1 | 2.3728 | 1.239925e-52 |
| 6533 | SLC6A6 | 0.9709 | 1.807723e-48 |
| 94234 | FOXQ1 | 5.1685 | 1.082920e-50 |
| 29923 | C7orf68 | 2.2889 | 3.843321e-46 |
| 266675 | BEST4 | -4.1673 | 7.494176e-52 |
| 4841 | NONO | 1.1491 | 1.518173e-47 |
| 11260 | XPOT | 1.4655 | 4.425729e-48 |
| 57460 | PPM1H | 2.5728 | 4.158969e-51 |
| 55248 | TMEM206 | 1.8734 | 1.555181e-50 |
| 10351 | ABCA8 | -1.3113 | 5.888264e-53 |
| 9429 | ABCG2 | -3.9006 | 2.989880e-48 |
| 651 | BMP3 | -2.2202 | 3.203038e-45 |
| 55273 | TMEM100 | -3.4271 | 2.625884e-49 |
| 4316 | MMP7 | 3.7648 | 6.381903e-39 |

The predictive panel was selected independently
of the fixed differential expression fold-change
threshold. Consequently, a predictive feature
such as SLC6A6 can fall below the absolute
log2 fold-change threshold of 1.

The panel represents research candidates,
not clinically established biomarkers.

### 5.6 Biological Pathway Enrichment

| Gene category | Significant results |
|---|---:|
| Upregulated | 88 |
| Downregulated | 29 |
| Total pathway-direction results | 117 |

Enriched biological processes included:

- DNA replication
- DNA strand elongation
- Chromosome maintenance
- Mitotic spindle checkpoint
- Mitotic metaphase and anaphase
- Mitotic spindle formation

These results identify statistically enriched
gene sets. They do not directly establish
pathway activation, inhibition or causality.

## 6. Discussion

This study integrates transcriptomic analysis,
statistical hypothesis testing, functional
enrichment and machine learning within a
reproducible computational workflow.

The high classification performance suggests
that the selected expression features capture
differences between tumor and non-cancerous
tissue specimens in the evaluated datasets.

The use of patient-grouped cross-validation
and an independent microarray cohort provides
a stronger evaluation design than relying
exclusively on a random sample split.

However, perfect ROC-AUC values in these
relatively small datasets require cautious
interpretation and independent replication.

The observed pathway enrichment provides
biological context for the differential
expression results without establishing
causal disease mechanisms.

## 7. Research Limitations

- Relatively small external validation cohort.
- Limited evaluation across disease stages.
- Historical microarray platform annotations.
- Potential population and technical batch effects.
- Correlation between matched tissue specimens.
- No uncertainty intervals for external metrics.
- No extensive hyperparameter optimization.
- No prospective clinical validation.
- No experimental or wet-laboratory validation.
- No survival or treatment-response analysis.
- No demonstration of blood-based or population
  screening performance.

## 8. Future Research

- Validation using additional independent cohorts.
- Investigation using RNA-sequencing datasets.
- Evaluation across colorectal cancer stages.
- Patient-level uncertainty estimation.
- Experimental validation of candidate genes.
- Survival and prognostic biomarker analysis.
- Investigation of candidate therapeutic targets.
- Comparison with additional machine learning
  and statistical classification methods.

## 9. Conclusion

OncoMap-CRC demonstrates a computational
approach to colorectal cancer transcriptomic
research using two independent public datasets.

The analysis identified 1,556 differentially
expressed genes, a 20-gene predictive panel and
117 significant pathway-direction results.

Both classifiers achieved 98.31% observed
accuracy on the independent external dataset.

Further biological validation and independent
replication are necessary before any clinical
application can be considered.

## 10. Reproducibility

The workflow consists of ten Python scripts.

Software dependency versions are recorded
in requirements.txt.

SHA-256 checksums document the input dataset
files and cached pathway library used.

Raw datasets and patient-level processed
records are retained locally rather than
redistributed through this repository.

## 11. References

1. NCBI Gene Expression Omnibus: GSE44076.
   https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44076

2. NCBI Gene Expression Omnibus: GSE23878.
   https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23878

3. Fang Z, Liu X, Peltz G. GSEApy: a comprehensive
   package for performing gene set enrichment
   analysis in Python. Bioinformatics.
   https://doi.org/10.1093/bioinformatics/btac757

4. Reactome Pathway Database.
   https://reactome.org/

5. Enrichr.
   https://maayanlab.cloud/Enrichr/

6. Scikit-learn.
   https://scikit-learn.org/

## 12. Acknowledgements

This project was developed and executed as
an independent undergraduate portfolio project
with AI-assisted programming, methodological
guidance and scientific documentation.

The original dataset contributors are
acknowledged for making their research
data publicly accessible.

This project has not been peer-reviewed and
is intended for research and educational
purposes only.