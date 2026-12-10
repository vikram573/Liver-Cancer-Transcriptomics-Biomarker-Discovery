# Liver Cancer Transcriptomics and Candidate Biomarker Discovery

![R](https://img.shields.io/badge/Language-R-blue) ![Dataset](https://img.shields.io/badge/Dataset-GSE77314-orange) ![Status](https://img.shields.io/badge/Status-Discovery%20Stage-yellow)

## Project overview

An integrative bioinformatics investigation of hepatocellular carcinoma using processed expression data from 50 matched tumor and non-tumor patient pairs. The workflow combines statistical analysis, functional enrichment, protein association networks and candidate biomarker prioritization in R.

## Dataset

- Source: [NCBI GEO GSE77314](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77314)
- Organism: Homo sapiens
- Samples: 100 (50 tumor and 50 non-tumor)
- Initial expression features: 30,926

## Workflow

Data import and quality control → PCA → paired differential expression → hierarchical clustering → gene identifier mapping → GO and KEGG enrichment → STRING network analysis → Louvain communities → candidate prioritization → network sensitivity analysis.

## Key results

| Metric | Result |
|---|---:|
| Expression features tested | 30,689 |
| Significant directional features | 18,138 |
| GO enrichment results | 1,104 |
| KEGG enrichment results | 70 |
| Selected network candidates | 500 |
| STRING-mapped proteins | 468 |
| High-confidence associations | 1,547 |
| Non-isolated proteins | 258 |
| Network communities | 29 |
| Major modules | 8 |
| Candidate biomarkers | 8 |

## Results and visualizations

### 1. Principal component analysis

The first two principal components explained 37.25% of total variance, showing distinct but partially overlapping tissue expression patterns.

![PCA](figures/PCA.png)

### 2. Paired differential expression

Paired Wilcoxon signed-rank tests and Benjamini–Hochberg correction (adjusted p < 0.05) identified 18,138 significant directional features. Effect sizes are median paired differences, not log2 fold changes.

![Differential expression](figures/Differential_Expression.png)

### 3. Hierarchical clustering

The top 50 directional features showed strong tissue separation after row-wise Z-score scaling. Descriptive cluster agreement was 99%, not independent classification accuracy.

![Expression heatmap](figures/Gene_Expression_Heatmap.png)

### 4. Gene Ontology enrichment

Higher-expression genes were enriched for chromosome segregation, DNA replication, nuclear division and RNA processing. Lower-expression genes were enriched for metabolic and immune-related processes.

![GO enrichment](figures/GO_Enrichment.png)

### 5. KEGG pathway enrichment

28 higher-expression and 42 lower-expression pathway results highlighted cell cycle, spliceosome, homologous recombination, amino acid metabolism and cytokine receptor interactions.

![KEGG enrichment](figures/KEGG_Enrichment.png)

### 6. Hub gene identification

STRING v12.0 associations at confidence ≥ 0.700 were ranked by degree centrality. Leading hubs included CDK1 (71), CDC20 (64), CCNA2 (60), TOP2A (59) and AURKB (59).

![Hub genes](figures/Hub_Genes.png)

### 7. Functional network modules

Louvain analysis identified 29 communities among non-isolated proteins, including eight modules with at least five proteins. Module functions included cell cycle, DNA repair, RNA processing, xenobiotic metabolism and lipid transport.

![Network modules](figures/PPI_Network_Modules.png)

### 8. Candidate biomarker prioritization

| Gene | Tumor expression | Median paired difference |
|---|---|---:|
| CDK1 | Higher | 8.67 |
| CDC20 | Higher | 18.85 |
| MCM7 | Higher | 35.75 |
| SNRPB | Higher | 47.10 |
| CYP1A2 | Lower | -85.46 |
| ESR1 | Lower | -5.29 |
| ALDH6A1 | Lower | -58.71 |
| APOF | Lower | -78.13 |

![Candidate heatmap](figures/Biomarker_Heatmap.png)

### 9. Network sensitivity

| STRING confidence | Associations |
|---|---:|
| 0.700 | 1,547 |
| 0.800 | 1,123 |
| 0.900 | 689 |
| 0.950 | 376 |

Degree-rank Spearman correlation at 0.950 relative to 0.700 was approximately 0.804.

![Network robustness](figures/Network_Robustness.png)

### 10. Paired candidate expression

All eight selected candidates showed significant paired differences in the discovery cohort. Independent validation remains pending.

![Candidate expression](figures/Biomarker_Expression.png)

## Tools and technologies

R, RStudio, Bioconductor, readxl, dplyr, ggplot2, ggrepel, pheatmap, clusterProfiler, enrichplot, AnnotationDbi, org.Hs.eg.db, STRINGdb and igraph.

## Repository organization (planned)

- `scripts/`: commented R analysis
- `figures/`: research visualizations
- `results/`: exported analysis tables
- `data/`: input documentation
- `sessionInfo.txt`: software versions

## Reproducibility and limitations

Results reported here are from the previous discovery analysis. The consolidated script still requires end-to-end execution verification. Reproduction requires the original expression and published comparison workbooks. Expression units and repeated boundary values remain unresolved. Approximately 57.34% of eligible background gene symbols mapped successfully. Enrichment does not establish pathway activation or causality; STRING associations need not be direct physical interactions. Network findings depend on candidate selection and thresholds. Candidate tests reuse the discovery cohort and do not establish clinical performance.

## Future directions

Independent TCGA-LIHC validation, evaluation of prognostic and diagnostic performance in independent cohorts, and experimental investigation of prioritized genes.

## Resources

[NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/) · [Gene Ontology](https://geneontology.org/) · [KEGG](https://www.genome.jp/kegg/) · [STRING](https://string-db.org/) · [Bioconductor](https://bioconductor.org/) · [R](https://www.r-project.org/)
