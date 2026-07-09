# Prenatal-Cannabis-Smoke-Placental-Transcriptomics
R scripts for placental transcriptomic analysis following prenatal cannabis smoke exposure.
## General information

### Dataset title

Placental transcriptomic analysis following prenatal cannabis smoke exposure

### Description

This repository contains R scripts used to analyze Clariom S Mouse microarray data from murine placentae following prenatal cannabis smoke exposure. The workflow includes preprocessing of normalized expression data, sample metadata matching, quality-control analysis, differential expression analysis, probe annotation, gene set variation analysis, gene set enrichment analysis, and figure generation for the associated manuscript.

The goal of this analysis was to identify placental transcriptional changes associated with prenatal cannabis smoke exposure. Normalized log2-transformed microarray expression values were analyzed using `limma`, with exposure group as the primary variable and fetal sex included as a covariate. Differentially expressed genes were identified using Benjamini-Hochberg false discovery rate correction and an absolute log2 fold-change threshold.

Gene set variation analysis was used to assess placental compartment-associated transcriptional signatures using curated murine placental gene sets. Gene set enrichment analysis was used to identify coordinated pathway-level changes across the ranked gene expression distribution. Genes were ranked using the moderated t-statistic from the `limma` exposure contrast. GSEA was performed separately for Gene Ontology Biological Process, KEGG, MSigDB Hallmark, and Reactome gene sets.

### Keywords

placenta; cannabis smoke exposure; prenatal exposure; transcriptomics; microarray; Clariom S Mouse; differential expression; limma; gene set variation analysis; GSVA; gene set enrichment analysis; GSEA; Gene Ontology; KEGG; Hallmark; Reactome; Mus musculus

### Language

English

### Contact

Cristina Monaco\
McMaster University\
Department of Medical Sciences\
Email: [monacc1\@mcmaster.ca](mailto:monacc1@mcmaster.ca){.email}

### Funding

This work was supported by the Michael G. DeGroote Centre for Medicinal Cannabis Research at McMaster University and the Natural Sciences and Engineering Research Council (NSERC) Discovery Grant program (RGPIN-2020-06739).

### Related publication

Title: Placental transcriptomics reveals alterations in metabolic and transport gene programs following prenatal cannabis smoke exposure

Authors: Cristina Monaco, Tina Podinic, Donald Xhuti, Jenny S. Feeney, Doris Tan, Melanie Lemaire, Andie MacAndrew, Maria Sunil, Joshua P. Nederveen, Samantha L. Wilson, Elyanne Ratcliffe, Sandeep Raha Journal: DOI: Preprint link when available:

------------------------------------------------------------------------

## Data and file overview

### Repository structure

``` text
project_root/
├── README.md
├── scripts/
├── data/
│   ├── raw/
│   └── processed/
├── metadata/
└── results/
    ├── qc/
    ├── differential_expression/
    ├── visualization/
    ├── gsva/
    │   └── tables/
    └── gsea/
        ├── tables/
        └── figures/
```

### Directory descriptions

``` text
scripts/
```

Contains R scripts used to perform preprocessing, quality control, differential expression analysis, annotation, differential expression visualization, GSVA, and GSEA.

``` text
data/raw/
```

Contains raw or source input files, including raw microarray data files when available.

``` text
data/processed/
```

Contains processed R objects and normalized expression data used by downstream scripts.

``` text
metadata/
```

Contains sample metadata files used to map expression matrix columns to biological sample information.

``` text
results/qc/
```

Contains quality-control figures and output tables.

``` text
results/differential_expression/
```

Contains limma differential expression results, annotated results, gene-level collapsed tables, the design matrix, and saved model objects.

``` text
results/visualization/
```

Contains differential expression visualization outputs, including volcano plot and heatmap outputs.

``` text
results/gsva/tables/
```

Contains GSVA score matrices, gene set coverage tables, limma results for GSVA scores, and Prism-ready GSVA plotting data.

``` text
results/gsea/tables/
```

Contains GSEA result tables for GO Biological Process, KEGG, Hallmark, and Reactome analyses.

``` text
results/gsea/figures/
```

Contains GSEA enrichment dot plots generated from the GSEA result tables.

------------------------------------------------------------------------

## Analysis workflow

Scripts should be run in numerical order. The GSVA compartment-signature analysis is performed as script 06 because it corresponds to the manuscript figure order. The GSEA workflow is divided into separate modules so that the ranked Entrez gene list is generated once and reused across GO Biological Process, KEGG, Hallmark, and Reactome enrichment analyses.

| Script | Purpose | Main outputs |
|------------------------|------------------------|------------------------|
| `01_Preprocess_expression_data.R` | Imports normalized Clariom S Mouse expression data and GEO-style sample metadata, aligns metadata to expression columns, creates analysis variables, and saves processed objects for downstream analysis. | `data/processed/expr_sampleinfo_processed.RData`; processed expression matrix and aligned sample metadata |
| `02_Quality_control.R` | Generates quality-control and exploratory transcriptomic visualizations, including PCA, expression distribution boxplot, and unsupervised clustering of the top 1,000 most variable features. | `PCA_plot.png`; `PCA_coordinates.csv`; `expression_distribution_boxplot.png`; `top1000_variable_features_heatmap.png`; `top1000_variable_features.csv` |
| `03_limma_differential_expression.R` | Performs differential expression analysis using `limma`, with exposure group as the main predictor and fetal sex as a covariate. | Full, ranked, and significant differential expression tables; design matrix; saved limma fit; unannotated ranked statistics |
| `04_annotation.R` | Annotates Clariom S Mouse probes with gene symbols, gene names, and Entrez identifiers, then generates filtered and gene-level collapsed result tables. | `DE_results_annotated_full.csv`; `DE_results_annotated_filtered.csv`; `DE_results_gene_level_collapsed.csv` |
| `05_visualization_DE.R` | Generates a volcano plot and sex-adjusted heatmap of significant differentially expressed genes. | `volcano_plot.png`; `DE_genes_used_for_heatmap.csv`; `DE_genes_heatmap_sex_adjusted.png`; `DE_genes_heatmap_expression_sex_adjusted.csv` |
| `06_GSVA_compartment_signature_analysis.R` | Performs GSVA using curated murine placental compartment-associated gene sets and analyzes GSVA scores using `limma`, adjusted for fetal sex. | `GSVA_gene_set_coverage.csv`; `GSVA_scores.rds`; `GSVA_scores.csv`; `GSVA_limma_results.csv`; `GSVA_plotting_data.csv` |
| `07A_build_gene_ranks.R` | Builds a ranked Entrez gene list from gene-level limma differential expression results using the moderated t-statistic from the exposure contrast. | `gene_ranks_entrez.rds`; `gene_ranks_entrez.csv` |
| `07B_GSEA_GO.R` | Performs Gene Ontology Biological Process GSEA using `clusterProfiler`. Redundant GO terms are reduced using semantic similarity-based simplification. | `GSEA_GO_full.csv`; `GSEA_GO_significant.csv`; `GSEA_GO.csv`; `GSEA_GO.png` |
| `07C_GSEA_KEGG.R` | Performs KEGG pathway GSEA using the ranked Entrez gene list. | `GSEA_KEGG_full.csv`; `GSEA_KEGG_significant.csv`; `GSEA_KEGG.csv`; `GSEA_KEGG.png` |
| `07D_GSEA_HALLMARK.R` | Performs MSigDB Hallmark GSEA using Hallmark gene sets obtained with `msigdbr`. | `GSEA_HALLMARK_full.csv`; `GSEA_HALLMARK_significant.csv`; `GSEA_HALLMARK.csv`; `GSEA_HALLMARK.png` |
| `07E_GSEA_REACTOME.R` | Performs Reactome GSEA using MSigDB Reactome gene sets obtained with `msigdbr`. | `GSEA_REACTOME_full.csv`; `GSEA_REACTOME_significant.csv`; `GSEA_REACTOME.csv`; `GSEA_REACTOME.png` |

------------------------------------------------------------------------

## Methodological information

### Experimental context

Murine placentae were collected following prenatal cannabis smoke exposure or control exposure. The transcriptomic analysis used normalized log2-transformed Clariom S Mouse microarray expression values. Fetal sex was included as a covariate in the differential expression, GSVA, and pathway-level modeling workflows.

### Preprocessing

Normalized expression data and sample metadata were imported and matched using processed sample identifiers. Metadata variables were cleaned to define exposure group and fetal sex. Processed objects were saved for downstream scripts.

Primary processed object:

``` text
data/processed/expr_sampleinfo_processed.RData
```

This object contains:

``` text
expr
sample_info
```

where `expr` is the normalized expression matrix and `sample_info` contains aligned sample metadata.

### Quality-control analysis

Quality-control analysis included principal component analysis, normalized expression distribution assessment, and unsupervised clustering of the top 1,000 most variable features. These analyses were used to evaluate sample-level structure and broad transcriptomic variation before differential expression analysis.

Primary outputs include:

``` text
results/qc/PCA_plot.png
results/qc/PCA_coordinates.csv
results/qc/expression_distribution_boxplot.png
results/qc/top1000_variable_features_heatmap.png
results/qc/top1000_variable_features.csv
```

### Differential expression analysis

Differential expression analysis was performed using `limma` on normalized log2-transformed expression values. The design matrix included exposure group and fetal sex:

``` r
~ group + sex
```

The primary comparison was cannabis smoke-exposed placentae versus controls. Since control was used as the reference level, positive log2 fold changes and positive moderated t-statistics indicate higher expression in cannabis smoke-exposed placentae relative to controls.

Moderated t-statistics were calculated using empirical Bayes variance estimation. P-values were adjusted using the Benjamini-Hochberg false discovery rate method.

Genes were considered differentially expressed using:

``` text
FDR < 0.05
absolute log2 fold change >= 0.5
```

Primary outputs include:

``` text
results/differential_expression/DE_results_full.csv
results/differential_expression/DE_results_ranked.csv
results/differential_expression/DE_results_significant_FDR0.05_logFC0.5.csv
results/differential_expression/design_matrix.csv
results/differential_expression/limma_fit.RData
results/gsea/gene_ranks_unannotated.rds
```

### Probe annotation and gene-level collapsing

Probe identifiers were annotated using `clariomsmousetranscriptcluster.db` and `AnnotationDbi`. Probes lacking gene symbols were removed before downstream gene-level analyses.

For the differential expression gene-level collapsed table, when multiple probes mapped to the same gene symbol, the representative probe was selected according to the collapsing rule implemented in the annotation script.

Primary outputs include:

``` text
results/differential_expression/DE_results_annotated_full.csv
results/differential_expression/DE_results_annotated_filtered.csv
results/differential_expression/DE_results_gene_level_collapsed.csv
```

### Differential expression visualization

Differential expression visualization outputs include a volcano plot and a heatmap of significant differentially expressed genes. The heatmap uses sex-adjusted expression values to visualize exposure-associated differences while accounting for fetal sex.

Primary outputs include:

``` text
results/visualization/volcano_plot.png
results/visualization/DE_genes_used_for_heatmap.csv
results/visualization/DE_genes_heatmap_sex_adjusted.png
results/visualization/DE_genes_heatmap_expression_sex_adjusted.csv
```

------------------------------------------------------------------------

### Gene set variation analysis

GSVA was performed using normalized log2-transformed gene-level expression values and manually curated murine placental compartment-associated gene sets.

The signatures represented:

``` text
Labyrinth_Zone
Junctional_Zone
```

GSVA scores were analyzed using `limma`, with exposure group as the primary predictor and fetal sex included as a covariate:

``` r
~ group + sex
```

GSVA results should be interpreted as changes in compartment-associated transcriptional signatures rather than direct measurements of placental zone size, cell abundance, or tissue composition.

The GSVA script does not generate figures. Prism-ready plotting data are exported as CSV and were used for final figure preparation.

Primary outputs include:

``` text
results/gsva/tables/GSVA_gene_set_coverage.csv
results/gsva/tables/GSVA_scores.rds
results/gsva/tables/GSVA_scores.csv
results/gsva/tables/GSVA_limma_results.csv
results/gsva/tables/GSVA_plotting_data.csv
```

------------------------------------------------------------------------

### Gene set enrichment analysis

Gene set enrichment analysis was performed using a ranked Entrez gene list generated from gene-level differential expression results. Genes were ranked according to the moderated t-statistic from the `limma` exposure contrast.

Positive normalized enrichment scores indicate pathways enriched toward genes with higher expression in cannabis smoke-exposed placentae. Negative normalized enrichment scores indicate pathways enriched toward genes with higher expression in control placentae.

The GSEA workflow is divided into five scripts:

``` text
07A_build_gene_ranks.R
07B_GSEA_GO.R
07C_GSEA_KEGG.R
07D_GSEA_HALLMARK.R
07E_GSEA_REACTOME.R
```

### Ranked gene list

`07A_build_gene_ranks.R` generates the ranked Entrez gene list used by all downstream GSEA modules. The ranked list is saved as:

``` text
results/gsea/gene_ranks_entrez.rds
results/gsea/gene_ranks_entrez.csv
```

The ranked list is filtered to remove missing values, missing Entrez identifiers, and duplicated Entrez identifiers before being sorted in decreasing order by moderated t-statistic.

### GO Biological Process GSEA

`07B_GSEA_GO.R` performs Gene Ontology Biological Process GSEA using `clusterProfiler`.

Parameters:

``` text
Ontology: Biological Process
Minimum gene set size: 15
Maximum gene set size: 200
Multiple-testing correction: Benjamini-Hochberg
Significance threshold: adjusted P-value < 0.05
GO simplification cutoff: 0.7
```

Primary outputs include:

``` text
results/gsea/tables/GSEA_GO_full.csv
results/gsea/tables/GSEA_GO_significant.csv
results/gsea/tables/GSEA_GO.csv
results/gsea/figures/GSEA_GO.png
```

### KEGG GSEA

`07C_GSEA_KEGG.R` performs KEGG pathway GSEA using the ranked Entrez gene list and `clusterProfiler`.

Parameters:

``` text
Organism: mmu
Minimum gene set size: 15
Maximum gene set size: 300
Multiple-testing correction: Benjamini-Hochberg
Significance threshold: adjusted P-value < 0.05
```

Primary outputs include:

``` text
results/gsea/tables/GSEA_KEGG_full.csv
results/gsea/tables/GSEA_KEGG_significant.csv
results/gsea/tables/GSEA_KEGG.csv
results/gsea/figures/GSEA_KEGG.png
```

### MSigDB Hallmark GSEA

`07D_GSEA_HALLMARK.R` performs Hallmark GSEA using MSigDB Hallmark gene sets obtained with `msigdbr`.

Parameters:

``` text
Species: Mus musculus
MSigDB category: H
Minimum gene set size: 10
Maximum gene set size: 500
Multiple-testing correction: Benjamini-Hochberg
Significance threshold: adjusted P-value < 0.05
```

Primary outputs include:

``` text
results/gsea/tables/GSEA_HALLMARK_full.csv
results/gsea/tables/GSEA_HALLMARK_significant.csv
results/gsea/tables/GSEA_HALLMARK.csv
results/gsea/figures/GSEA_HALLMARK.png
```

### Reactome GSEA

`07E_GSEA_REACTOME.R` performs Reactome pathway GSEA using MSigDB Reactome gene sets obtained with `msigdbr`.

Parameters:

``` text
Species: Mus musculus
MSigDB category: C2
MSigDB subcategory: CP:REACTOME
Minimum gene set size: 10
Maximum gene set size: 300
Multiple-testing correction: Benjamini-Hochberg
Significance threshold: adjusted P-value < 0.05
```

Primary outputs include:

``` text
results/gsea/tables/GSEA_REACTOME_full.csv
results/gsea/tables/GSEA_REACTOME_significant.csv
results/gsea/tables/GSEA_REACTOME.csv
results/gsea/figures/GSEA_REACTOME.png
```

### GSEA visualization

For each GSEA module, enrichment dot plots are generated for the top significant pathways. Dot plot position represents the normalized enrichment score. Point size represents the number of leading-edge/core enriched genes contributing to each enrichment signal. Dot color represents the strength of enrichment significance using `-log10(adjusted P-value)`.

------------------------------------------------------------------------

## Data-specific information

### Sample metadata

The processed sample metadata should contain the following core columns:

| Column | Description |
|------------------------------------|------------------------------------|
| `sample_id` | Clean sample identifier used for plotting and output tables |
| `processed_column` | Expression matrix column name corresponding to the sample |
| `group` | Exposure group; expected values are `CTRL` and `EXP` |
| `treatment` | Original treatment label from metadata |
| `sex` | Fetal sex; expected values are `F` and `M` |
| `sex_full` | Original sex label from metadata |
| `raw_file` | Raw CEL file name |
| `tissue` | Tissue source |
| `organism` | Organism |
| `strain` | Mouse strain |
| `developmental_stage` | Developmental stage |

### Differential expression result columns

Common columns in differential expression output tables include:

| Column | Description |
|------------------------------------|------------------------------------|
| `PROBEID` | Clariom S Mouse probe or transcript-cluster identifier |
| `SYMBOL` | Gene symbol |
| `GENENAME` | Gene name or description |
| `ENTREZID` | Entrez Gene identifier |
| `logFC` | Estimated log2 fold change for cannabis smoke-exposed versus control placentae |
| `AveExpr` | Average expression across samples |
| `t` | Moderated t-statistic from limma |
| `P.Value` | Nominal p-value |
| `adj.P.Val` | Benjamini-Hochberg adjusted p-value |
| `B` | Log-odds of differential expression |

### GSVA output columns

Common columns in GSVA output tables include:

| Column           | Description                                         |
|------------------|-----------------------------------------------------|
| `Signature`      | Placental compartment-associated gene set name      |
| `Genes_in_set`   | Number of genes in the original curated gene set    |
| `Genes_detected` | Number of genes detected in the expression matrix   |
| `Coverage`       | Fraction of genes detected in the expression matrix |
| `Sample`         | Sample identifier                                   |
| `Group`          | Exposure group                                      |
| `Sex`            | Fetal sex                                           |
| `GSVA_score`     | GSVA enrichment score                               |

### GSEA result columns

Common columns in GSEA output tables include:

| Column | Description |
|------------------------------------|------------------------------------|
| `ID` | Gene set or pathway identifier |
| `Description` | Gene set or pathway name |
| `setSize` | Number of genes from the gene set represented in the ranked list |
| `enrichmentScore` | Running enrichment score |
| `NES` | Normalized enrichment score |
| `pvalue` | Nominal enrichment p-value |
| `p.adjust` | Benjamini-Hochberg adjusted p-value |
| `qvalue` | q-value reported by the enrichment function, if available |
| `rank` | Rank position at which the maximum enrichment score occurs |
| `leading_edge` | Summary of leading-edge enrichment statistics |
| `core_enrichment` | Genes contributing to the leading-edge enrichment signal |
| `core_genes` | Number of genes in the core enrichment set |

### Missing data codes

Missing values are represented as:

``` text
NA
```

Empty character fields may occur in annotation columns when a probe could not be mapped to a gene symbol, gene name, or Entrez identifier. Unannotated probes are removed before gene-level and pathway-level analyses.

------------------------------------------------------------------------

## Software and computational environment

Analyses were performed in R version 4.5.2.

R packages used include:

``` text
AnnotationDbi version 1.72.0
clariomsmousetranscriptcluster.db version 8.8.0
clusterProfiler version 4.18.4
dplyr version 1.2.0
ggplot2 version 4.0.2
ggrepel version 0.9.7
GSVA version 2.4.7
limma version 3.66.0
msigdbr version 26.1.0
org.Mm.eg.db version 3.22.0
pheatmap version 1.0.13
stringr version 1.6.0
tidyr version 1.3.2
tidyverse version 2.0.0
```

Package versions reflect the analysis environment used for the final workflow.

------------------------------------------------------------------------

## Quality assurance

Quality-assurance steps included:

``` text
- Matching sample metadata to expression matrix columns before downstream analysis
- Confirming expression matrix and metadata alignment
- Checking for missing or non-numeric expression values
- Checking for duplicated probe identifiers
- Confirming expected exposure-group and fetal-sex labels
- Removing probes lacking gene symbols before gene-level analyses
- Removing genes lacking Entrez identifiers before GSEA
- Removing duplicated Entrez identifiers before GSEA ranking
- Checking GSVA gene set coverage before score calculation
- Saving intermediate processed objects, RDS files, and CSV files for inspection
```

No sample exclusion criteria should be inferred beyond those explicitly implemented in the scripts.

------------------------------------------------------------------------

## Sharing and access information

### Data availability

Raw CEL files, normalized expression matrices, sample metadata, and processed analysis outputs are available through the Gene Expression Omnibus under accession number:

``` text
GSE337449
```

------------------------------------------------------------------------

## Notes for reuse

This repository contains scripts used to reproduce the transcriptomic analyses reported in the associated manuscript. Raw and processed data files should be organized according to the repository structure shown above before running the scripts.

The scripts assume that relative file paths are preserved from the repository root. Run scripts from the project root directory.

GSVA compartment-associated signatures should be interpreted as transcriptional programs associated with placental compartments, not as direct measurements of placental zone size, cell abundance, or tissue composition.
