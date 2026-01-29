# ChickpeaOmicsR Shiny App

This Shiny application integrates various omics analyses for chickpea. It provides:
- Expression Heatmap
- Differential Expression Table
- Interaction Network
- Enrichment Analysis
- GWAS Manhattan Plot

## About the Project

ChickpeaOmicsR is designed to provide integrative analysis for chickpea omics data including gene expression, protein interactions, and genomic associations. The application helps researchers easily visualize complex biological data and derive meaningful insights.

ChickpeaOmicsR is an R package designed to facilitate multi-omics data analysis for chickpea research. The package offers tools to analyze gene expression, protein interaction networks, and genome-wide association studies (GWAS), helping chickpea breeders and researchers explore key biological processes such as flowering, salinity response, and stress adaptation.

## Dependencies

Before installing ChickpeaOmicsR, install the following packages if not already available:
```r
library(devtools)
# install.packages("devtools")
library(igraph)
# install.packages("igraph")
library(pheatmap)
# install.packages("pheatmap")
library(ggplot2)
# install.packages("ggplot2")
library(dplyr)
# install.packages("dplyr")
```

## Installation

To install ChickpeaOmicsR:
```r
devtools::install_github("AlsammanAlsamman/ChickpeaOmicsR")
```

1. Clone the repository.
2. Install R and required packages:
   - shiny
   - shinydashboard
   - ggplot2
   - pheatmap
   - reshape2
   - DT
   - visNetwork
   - geomnet
   - igraph
   - dplyr
   - shinyjs

## Datasets

The package includes preloaded datasets for chickpea studies:
- CaExpressionCounts: RNA-seq counts (28891 genes x 197 samples).
- CaExpressionMetadata: Associated gene expression metadata.
- CaGenomeAnnotation: Genome annotations.
- CaProteinEnrichment: Protein enrichment analysis data.
- CaProteinSequenceInfo: Protein sequence information.
- CaProteinInteractionNetwork: Protein-protein interaction data.
- CaExpressionSignificance: Gene expression significance data.
- CaGWAS: Genome-wide association study data.

## Features

- Interactive Expression Heatmap with customizable gene selection.
- Differential Expression Analysis displayed in tabular format.
- Dynamic Protein Interaction Network visualization.
- Enrichment Analysis with detailed bar plots.
- GWAS Manhattan Plot with genomic annotations.
- Easy-to-use Shiny interface with responsive design.

## Key Functions

### Gene Expression Analysis
- Retrieve gene expression by GO terms and plot heatmaps.
  Example:
  ```r
  genes <- get_geneids_bygotermkeywords(c("Flowering"))
  geneExp <- get_gene_logfc_bycategory(unlist(genes), pvalue = 0.01)
  plot_gene_expression_heatmap(geneExp, plot_height = 10, plot_width = 10, file = "gene_expression_heatmap.pdf")
  ```

### Protein Interaction Network Analysis
- Visualize protein interaction networks with gene expression overlay.
  Example:
  ```r
  ppiTable <- get_protein_interaction_table(unlist(genes))
  geneLOGFC <- get_gene_logfc(unlist(genes))
  plot_protein_interaction_network_with_gene_expression(ppiTable, geneLOGFC, plot_height = 20, plot_width = 20, file = "network.pdf")
  ```

### GO Term and GWAS Integration
- Combine gene expression data with GWAS results.
  Example:
  ```r
  gene_pheno_matrix <- gene_pheno_GWASmatrix_byGOKeyword("Flowering", pvalue = 0.05)
  plot_gene_pheno_GWASmatrix_byGOKeyword(gene_pheno_matrix, outfolder = "heatmaps", plotwidth = 5, plotheight = 8, pvalue = 0.05)
  ```

## Running the App

Run the application by executing the following in R:
```r
shiny::runApp('/home/samman/Documents/MyGitHub/ShinyApps/ChickpeaOmicsR')
```

## Application for Chickpea Breeders

ChickpeaOmicsR offers a comprehensive toolkit to:
- Identify key genes for traits like flowering, salinity tolerance, and disease resistance.
- Visualize gene expression patterns and protein networks.
- Integrate multi-omics data for informed breeding decisions.
- Conduct gene enrichment analysis for relevant biological processes.
- Access preloaded datasets for rapid analysis.

## Examples

Below are some usage examples:

**Retrieve Data for a Stress Study:**
```r
salinity_data <- get_study_data("Salinity")
head(salinity_data$counts)
```

**Retrieve Data for Specific Samples:**
```r
samples_data <- get_samples_data(c("SRR10331638", "SRR10331639", "SRR10331640"))
head(samples_data$counts)
```

**Fetch Gene Annotations:**
```r
gene_annotation <- get_gene_annotation_bygeneid(c("GRX3", "HIS2A"))
head(gene_annotation)
```

## Data

Ensure the necessary datasets are available as expected within the app. For large datasets, consider externalizing the data loading.

## Contributing

Contributions are welcome. Please open an issue or submit a pull request with suggested improvements or bug fixes.

## License

Add license details here.
