# Liver Cancer Transcriptomics and Candidate Biomarker Discovery

**GSE77314 | Hepatocellular carcinoma | R & Bioconductor**

## Project overview

This project investigates molecular differences between hepatocellular carcinoma (HCC) and matched non-tumor liver tissue using publicly available processed RNA-seq expression data. The workflow integrates paired differential expression, functional enrichment, protein association networks, community detection and exploratory candidate biomarker prioritization.

## Key results

| Metric | Result |
|---|---:|
| Tissue samples | 100 |
| Matched patient pairs | 50 |
| Initial expression features | 30,926 |
| Features tested | 30,689 |
| Significant directional features | 18,138 |
| Higher-expression features | 9,657 |
| Lower-expression features | 8,481 |
| Significant GO term results | 1,104 |
| Significant KEGG pathway results | 70 |
| STRING-mapped proteins | 468 |
| High-confidence associations | 1,547 |
| Network communities | 29 |
| Candidate genes | 8 |

## Analysis workflow

Data import → Quality control → PCA → Paired differential expression → Gene ID mapping → GO and KEGG enrichment → STRING network → Hub ranking → Louvain community detection → Sensitivity analysis → Candidate gene investigation

## Research findings

### 1. Principal component analysis

PCA revealed substantial but incomplete separation between tumor and non-tumor samples. PC1 and PC2 explained 26.12% and 11.13% of variance, respectively.

![PCA](figures/00_PCA_Plot.png)

### 2. Differential expression

Paired Wilcoxon signed-rank tests with Benjamini–Hochberg correction identified 18,138 features with adjusted p < 0.05 and nonzero median paired differences. Effect sizes represent differences in the supplied expression units, not log2 fold changes.

![Differential expression](figures/01_Significance_Plot.png)

### 3. Expression heatmap

The top 25 higher- and 25 lower-expression features show distinct expression patterns across matched tissue samples. This is descriptive clustering of features selected from the same cohort, not independent classification performance.

![Top 50 expression features](figures/05_Top50_Heatmap.png)

### 4. Gene Ontology enrichment

Higher-expression genes were enriched for cell division, chromosome segregation, DNA replication and RNA processing. Lower-expression genes were enriched for metabolic and immune-related functions.

![GO enrichment](figures/07_GO_Higher_BP.png)

### 5. KEGG pathway enrichment

Higher-expression genes showed enrichment for spliceosome, homologous recombination and cell cycle pathways. Lower-expression genes showed enrichment for amino acid metabolism and immune-related pathways. Enrichment does not establish pathway activation or inhibition.

![KEGG enrichment](figures/13_KEGG_Higher_Dotplot.png)

### 6. Protein association network and hub genes

An exploratory set of 250 genes per expression direction was selected for STRING v12 analysis. At confidence ≥ 0.70, 468 mapped proteins yielded 1,547 associations; 258 proteins had at least one association. CDK1, CDC20 and CCNA2 were among the highest-degree hubs.

![Hub genes](figures/17_Top20_Hub_Genes.png)

### 7. Functional network modules

Louvain community detection on the non-isolated network identified 29 communities (modularity approximately 0.371). Eight major communities contained at least five proteins. Module enrichment highlighted cell cycle, RNA processing, metabolism and immune-related functions.

![Network modules](figures/19_PPI_Functional_Modules_Corrected.png)

### 8. Candidate gene expression

Eight exploratory candidates were selected using expression differences and network context.

![Candidate heatmap](figures/23_Candidate_Hub_Gene_Heatmap.webp)

### 9. Network robustness

Increasing the STRING confidence threshold from 0.70 to 0.95 reduced the number of associations from 1,547 to 376. Degree-rank Spearman correlation relative to the 0.70 network was approximately 0.804 at 0.95.

![Network sensitivity](figures/24_Network_Sensitivity.webp)

### 10. Paired candidate gene investigation

| Gene | Tumor expression direction | Median paired difference |
|---|---|---:|
| CDK1 | Higher | 8.67 |
| CDC20 | Higher | 18.85 |
| MCM7 | Higher | 35.75 |
| SNRPB | Higher | 47.10 |
| CYP1A2 | Lower | -85.46 |
| ESR1 | Lower | -5.29 |
| ALDH6A1 | Lower | -58.71 |
| APOF | Lower | -78.13 |

All eight candidates showed adjusted p-values below 0.05 in the discovery cohort. These tests reuse the discovery data and do not establish independent biomarker validity.

![Paired candidate expression](figures/26_Candidate_Expression_Boxplots.webp)

## Tools and technical skills

- R, RStudio, Bioconductor
- readxl, dplyr, ggplot2, pheatmap, ggrepel
- AnnotationDbi, org.Hs.eg.db, clusterProfiler
- STRINGdb, igraph
- Paired statistical testing, multiple-testing correction, enrichment analysis, network analysis and scientific visualization

## Repository structure

- [Data documentation](Data/README.md)
- [R analysis scripts](scripts/)
- [Research figures](figures/)
- [Statistical results](results/)

## Reproducibility

Obtain the source data from the [GSE77314 GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77314). The analysis uses a processed expression workbook (Sheet5, gene_short_name column and matched N/T sample columns) and a published differential expression reference workbook. Review the R script for input paths and package requirements before running it. The original input workbooks are not redistributed here. The workflow was developed in R 4.4.1 with Bioconductor 3.20.

## Limitations and future work

- Processed expression data were analyzed; raw-read processing was not performed.
- The expression scale and repeated boundary values require further investigation.
- Approximately 57.34% of eligible background gene symbols mapped to unambiguous Entrez IDs, which may introduce annotation bias.
- STRING associations are not necessarily direct physical interactions; hub rankings depend on candidate selection and confidence thresholds.
- Candidate selection and expression testing used the same discovery cohort. No diagnostic or clinical performance is established.
- Independent validation using TCGA-LIHC and sensitivity analysis of candidate-set selection are planned.

## Data source

NCBI Gene Expression Omnibus: [GSE77314](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77314)

**Project status:** Discovery-stage analysis completed; independent validation pending.
