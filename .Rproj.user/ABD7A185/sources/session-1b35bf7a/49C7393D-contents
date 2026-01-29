# ChickpeaOmicsR Shiny App - Improved Version
# ===========================================

# Load required libraries
suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(ggplot2)
  library(pheatmap)
  library(reshape2)
  library(DT)
  library(visNetwork)
  library(igraph)
  library(dplyr)
  library(shinyjs)
  library(circlize)
  library(RColorBrewer)
  library(tidyr)
  library(ggrepel)
  library(patchwork)  # For combining plots
})

# Load datasets into global environment
tryCatch({
  data(CaExpressionCounts)
  data(CaExpressionMetadata)
  data(CaGenomeAnnotation)
  data(CaProteinEnrichment)
  data(CaProteinSequenceInfo)
  data(CaProteinInteractionNetwork)
  data(CaExpressionSignificance)
  data(CaGWAS)
  
  # Ensure data is in global environment
  if (!exists("CaGenomeAnnotation")) {
    stop("Failed to load CaGenomeAnnotation")
  }
  
  message("Successfully loaded all datasets")
}, error = function(e) {
  stop("Error loading data: ", e$message, "\nPlease ensure data files are in the data/ directory.")
})


# Global variables
global_geneExp <- NULL
GWAS_available_traits <- tryCatch(unique(CaGWAS$phenotype), error = function(e) c())
gene_expression_studies <- tryCatch(unique(CaExpressionSignificance$study), error = function(e) c())
genomeannotationCols <- tryCatch(colnames(CaGenomeAnnotation), error = function(e) c())

# Chromosome data for circos plots
chromData <- data.frame(
  chr = c("Ca1", "Ca2", "Ca3", "Ca4", "Ca5", "Ca6", "Ca7", "Ca8"),
  start = rep(1, 8),
  end = c(48359943, 36634854, 39989001, 49191682, 48169137, 59463898, 48961560, 16477302),
  acc = c("NC_021160.1", "NC_021161.1", "NC_021162.1", "NC_021163.1", 
          "NC_021164.1", "NC_021165.1", "NC_021166.1", "NC_021167.1"),
  stringsAsFactors = FALSE
)

# Store in global environment for multiomics functions
assign("chromData", chromData, envir = .GlobalEnv)

# ============================================================================
# Data Summary Functions
# ============================================================================

#' Get comprehensive dataset statistics
#' @return List with summary statistics
get_data_summary <- function() {
  summary_stats <- list(
    # Total genes
    total_genes = tryCatch({
      length(unique(CaGenomeAnnotation$geneid))
    }, error = function(e) 0),
    
    # Total SNPs
    total_snps = tryCatch({
      nrow(CaGWAS)
    }, error = function(e) 0),
    
    # Unique SNPs
    unique_snps = tryCatch({
      length(unique(CaGWAS$rs))
    }, error = function(e) 0),
    
    # Total phenotypes
    total_phenotypes = tryCatch({
      length(unique(CaGWAS$phenotype))
    }, error = function(e) 0),
    
    # Phenotypes list
    phenotypes = tryCatch({
      sort(unique(CaGWAS$phenotype))
    }, error = function(e) c()),
    
    # Total expression studies
    total_studies = tryCatch({
      length(unique(CaExpressionSignificance$study))
    }, error = function(e) 0),
    
    # Studies list
    studies = tryCatch({
      sort(unique(CaExpressionSignificance$study))
    }, error = function(e) c()),
    
    # Total expression experiments
    total_experiments = tryCatch({
      length(unique(CaExpressionSignificance$experiment))
    }, error = function(e) 0),
    
    # Total samples
    total_samples = tryCatch({
      nrow(CaExpressionMetadata)
    }, error = function(e) 0),
    
    # Genes with expression data
    genes_with_expression = tryCatch({
      length(unique(CaExpressionSignificance$geneid))
    }, error = function(e) 0),
    
    # Genes with GWAS data
    genes_with_gwas = tryCatch({
      length(unique(CaGWAS$geneid))
    }, error = function(e) 0),
    
    # Genes with both
    genes_with_both = tryCatch({
      length(intersect(
        unique(CaExpressionSignificance$geneid),
        unique(CaGWAS$geneid)
      ))
    }, error = function(e) 0),
    
    # Protein interactions
    total_interactions = tryCatch({
      nrow(CaProteinInteractionNetwork)
    }, error = function(e) 0),
    
    # GO terms
    total_go_terms = tryCatch({
      length(unique(CaProteinEnrichment$termid))
    }, error = function(e) 0),
    
    # Chromosomes
    chromosomes = chromData$chr,
    chromosome_lengths = chromData$end
  )
  
  return(summary_stats)
}


# ============================================================================
# UI Definition
# ============================================================================
ui <- dashboardPage(
  skin = "blue",
  
  dashboardHeader(
    title = "ChickpeaOmicsR",
    titleWidth = 280
  ),
  
  dashboardSidebar(
    width = 280,
    sidebarMenu(
      id = "selected_tab",
      
      # Navigation Menu
      menuItem("Data Summary", tabName = "summary_tab", 
               icon = icon("info-circle")),
      menuItem("Expression Heatmap", tabName = "plot_tab", 
               icon = icon("fire")),
      menuItem("Interaction Network", tabName = "network_tab", 
               icon = icon("project-diagram")),
      menuItem("Enrichment Analysis", tabName = "enrichment_tab", 
               icon = icon("chart-line")),
      menuItem("GWAS Manhattan Plot", tabName = "gwas_tab", 
               icon = icon("dna")),
      menuItem("Multi-Omics Integration", tabName = "multiomics_tab", 
               icon = icon("layer-group")),
      menuItem("Results Tables", tabName = "results_table", 
               icon = icon("table")),
      
      hr(),
      
      # Analysis Parameters
      h4("Analysis Parameters", style = "padding-left: 15px; font-weight: bold;"),
      
      selectInput("data_type", "Data Type:",
                  choices = c("Pathway" = "Pathway", 
                              "Trait" = "Trait", 
                              "Stress" = "Stress", 
                              "Gene IDs" = "Gene"),
                  selected = "Trait"),
      
      textAreaInput("keywords", 
                    "Keywords/Gene IDs (one per line):", 
                    value = "DTF\nDTM\nPH",
                    rows = 4,
                    resize = "vertical"),
      
      numericInput("pvalue", "P-value Threshold:", 
                   value = 0.05, min = 0.001, max = 1, step = 0.01),
      
      numericInput("fdr", "FDR Threshold:", 
                   value = 0.05, min = 0.001, max = 1, step = 0.01),
      
      actionButton("analyze", "Run Analysis", 
                   icon = icon("play"),
                   class = "btn-primary btn-block",
                   style = "font-weight: bold; margin: 10px 15px;"),
      
      hr(),
      
      # Plot Controls
      menuItem("Plot Settings", icon = icon("cog"), startExpanded = FALSE,
        sliderInput("plot_width", "Width (px):", 
                    min = 800, max = 2400, value = 1400, step = 50),
        sliderInput("plot_height", "Height (px):", 
                    min = 600, max = 1800, value = 900, step = 50),
        sliderInput("axis_text_size", "Text Size (pt):", 
                    min = 8, max = 20, value = 11, step = 1),
        numericInput("n_genes_to_show", "Max Genes:", 
                     value = 50, min = 10, max = 200, step = 10)
      ),
      
      hr(),
      
      # Info
      div(style = "padding: 15px; font-size: 11px; color: #777;",
          HTML("<b>ChickpeaOmicsR</b><br>Multi-omics data analysis<br>v1.0.1"))
    )
  ),
  dashboardBody(
    useShinyjs(),
    
    # Custom CSS
    tags$head(
      tags$style(HTML("
        .content-wrapper { background-color: #f4f6f9; }
        .box { border-radius: 5px; box-shadow: 0 2px 4px rgba(0,0,0,0.1); }
        .btn-primary { background-color: #3c8dbc; border-color: #367fa9; }
        .btn-success { background-color: #00a65a; border-color: #008d4c; }
        .small-box { border-radius: 5px; }
        .info-box { border-radius: 5px; }
      "))
    ),
    
    tabItems(
      # Data Summary Tab
      tabItem(
        tabName = "summary_tab",
        fluidRow(
          valueBoxOutput("totalGenesBox", width = 3),
          valueBoxOutput("totalSNPsBox", width = 3),
          valueBoxOutput("totalPhenotypesBox", width = 3),
          valueBoxOutput("totalStudiesBox", width = 3)
        ),
        fluidRow(
          box(
            title = "Dataset Overview", 
            status = "info", 
            solidHeader = TRUE,
            width = 6,
            tableOutput("datasetSummary")
          ),
          box(
            title = "Available GWAS Phenotypes", 
            status = "success", 
            solidHeader = TRUE,
            width = 6,
            DTOutput("phenotypesList")
          )
        ),
        fluidRow(
          box(
            title = "Available Expression Studies", 
            status = "warning", 
            solidHeader = TRUE,
            width = 6,
            DTOutput("studiesList")
          ),
          box(
            title = "Chromosome Information", 
            status = "primary", 
            solidHeader = TRUE,
            width = 6,
            tableOutput("chromosomeInfo")
          )
        )
      ),
      
      # Expression Heatmap Tab
      tabItem(
        tabName = "plot_tab",
        fluidRow(
          box(
            title = "Gene Expression Heatmap", 
            status = "primary", 
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            downloadButton("downloadPlot", "Download PNG", class = "btn-success pull-right"),
            br(), br(),
            plotOutput("plot", height = "auto"),
            hr(),
            p("This heatmap shows log2 fold changes across different studies/conditions.",
              style = "color: #666; font-size: 12px;")
          )
        )
      ),
      
      # Interaction Network Tab
      tabItem(
        tabName = "network_tab",
        fluidRow(
          box(
            title = "Protein-Protein Interaction Network", 
            status = "info", 
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            downloadButton("downloadNetwork", "Download HTML", class = "btn-success pull-right"),
            br(), br(),
            visNetworkOutput("network", height = "650px"),
            hr(),
            p("Interactive network visualization. Click nodes to highlight connections.",
              style = "color: #666; font-size: 12px;")
          )
        )
      ),
      
      # Enrichment Analysis Tab
      tabItem(
        tabName = "enrichment_tab",
        fluidRow(
          box(
            title = "Gene Ontology Enrichment", 
            status = "success", 
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            downloadButton("downloadEnrichmentPlot", "Download PNG", class = "btn-success pull-right"),
            br(), br(),
            plotOutput("enrichmentPlot", height = "auto"),
            hr(),
            p("Top enriched GO terms by gene count.",
              style = "color: #666; font-size: 12px;")
          )
        )
      ),
      
      # GWAS Manhattan Plot Tab
      tabItem(
        tabName = "gwas_tab",
        fluidRow(
          box(
            title = "GWAS Manhattan Plot", 
            status = "warning", 
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            downloadButton("downloadGWASPlot", "Download PNG", class = "btn-success pull-right"),
            br(), br(),
            plotOutput("gwasPlot", height = "auto"),
            hr(),
            p("Genome-wide association study results showing -log10(p-value) across chromosomes.",
              style = "color: #666; font-size: 12px;")
          )
        )
      ),
      
      # Multi-Omics Tab
      tabItem(
        tabName = "multiomics_tab",
        fluidRow(
          box(
            title = "Multi-Omics Integration Plot", 
            status = "danger", 
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            downloadButton("downloadMultiomicsPlot", "Download PNG", class = "btn-success pull-right"),
            br(), br(),
            plotOutput("multiomicsPlot", height = "auto"),
            hr(),
            p("Integrated visualization combining gene expression and GWAS data.",
              "Bubble size represents GWAS effect size.",
              style = "color: #666; font-size: 12px;")
          )
        )
      ),
      
      # Results Tables Tab
      tabItem(
        tabName = "results_table",
        fluidRow(
          box(
            title = "Analysis Results Tables", 
            status = "primary", 
            solidHeader = TRUE,
            width = 12,
            tabsetPanel(
              type = "tabs",
              tabPanel(
                "Differential Expression", 
                icon = icon("table"),
                br(),
                DTOutput("diffExpTable")
              ),
              tabPanel(
                "Interaction Network", 
                icon = icon("project-diagram"),
                br(),
                DTOutput("networkTable")
              ),
              tabPanel(
                "GO Enrichment", 
                icon = icon("chart-line"),
                br(),
                DTOutput("enrichTable")
              ),
              tabPanel(
                "GWAS Results", 
                icon = icon("dna"),
                br(),
                DTOutput("gwasTable")
              ),
              tabPanel(
                "Multi-Omics Integration", 
                icon = icon("layer-group"),
                br(),
                DTOutput("multiomicsTable")
              )
            )
          )
        )
      )
    )
  )
)

# ============================================================================
# Multi-omics Integration Functions
# ============================================================================

#' Generate integrated multi-omics plot with Split Panel Layout
#' @param gene_expr Gene expression data with logfc values
#' @param gwas GWAS data with pvalue and effect sizes
#' @return Combined patchwork plot object
generate_multiomics_plot <- function(gene_expr, gwas) {
  
  # Validate inputs
  if (is.null(gene_expr) || nrow(gene_expr) == 0) {
    stop("Gene expression data is empty or NULL")
  }
  
  if (is.null(gwas) || nrow(gwas) == 0) {
    stop("GWAS data is empty or NULL")
  }
  
  # Print for debugging
  message("Gene expression rows: ", nrow(gene_expr))
  message("GWAS rows: ", nrow(gwas))
  
  # Get gene expression summary (average per gene)
  expr_summary <- gene_expr %>%
    group_by(geneid) %>%
    summarise(
      logfc = mean(as.numeric(logfc), na.rm = TRUE),
      expr_pvalue = mean(as.numeric(pvalue), na.rm = TRUE),
      n_studies = n(),
      studies = paste(unique(study), collapse = ", "),
      .groups = "drop"
    ) %>%
    filter(!is.na(logfc)) %>%
    mutate(expr_neg_log10_p = -log10(expr_pvalue + 1e-300))
  
  message("Expression summary: ", nrow(expr_summary), " genes")
  
  # Get GWAS summary (best p-value per gene)
  gwas_summary <- gwas %>%
    mutate(
      chr_num = as.numeric(gsub("Ca", "", chr)),
      chr_num = ifelse(is.na(chr_num), 0, chr_num)
    ) %>%
    group_by(geneid) %>%
    arrange(pvalue) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(
      beta = as.numeric(beta),
      gwas_pvalue = as.numeric(pvalue),
      gwas_neg_log10_p = -log10(gwas_pvalue + 1e-300)
    )
  
  message("GWAS summary: ", nrow(gwas_summary), " genes")
  
  # Find common genes for highlighting
  common_genes <- inner_join(
    expr_summary %>% select(geneid),
    gwas_summary %>% select(geneid),
    by = "geneid"
  )$geneid
  
  message("Common genes: ", length(common_genes))
  
  # Prepare data for plots
  expr_plot_data <- expr_summary %>%
    mutate(
      in_both = geneid %in% common_genes,
      is_sig = abs(logfc) > 1 & expr_pvalue < 0.05
    ) %>%
    arrange(desc(abs(logfc)))
  
  gwas_plot_data <- gwas_summary %>%
    mutate(
      in_both = geneid %in% common_genes,
      is_sig = gwas_pvalue < 0.05
    ) %>%
    arrange(gwas_pvalue)
  
  # Calculate chromosome positions for Manhattan plot
  if ("chr_num" %in% colnames(gwas_plot_data) && "ps" %in% colnames(gwas_plot_data)) {
    chr_lengths <- gwas_plot_data %>%
      group_by(chr_num) %>%
      summarise(max_pos = max(as.numeric(ps), na.rm = TRUE), .groups = "drop") %>%
      arrange(chr_num) %>%
      mutate(
        chr_start = lag(cumsum(max_pos), default = 0),
        chr_center = chr_start + max_pos / 2
      )
    
    gwas_plot_data <- gwas_plot_data %>%
      left_join(chr_lengths %>% select(chr_num, chr_start), by = "chr_num") %>%
      mutate(
        plot_pos = chr_start + as.numeric(ps),
        chr_label = paste0("Ca", chr_num)
      )
  } else {
    # Fallback if position data not available
    gwas_plot_data <- gwas_plot_data %>%
      mutate(plot_pos = row_number())
    chr_lengths <- NULL
  }
  
  # Select top genes for labeling
  top_expr_genes <- expr_plot_data %>%
    filter(in_both, is_sig) %>%
    head(10)
  
  top_gwas_genes <- gwas_plot_data %>%
    filter(in_both, is_sig) %>%
    head(10)
  
  # ============================================================================
  # LEFT PANEL: GWAS Manhattan Plot
  # ============================================================================
  
  manhattan_plot <- ggplot(gwas_plot_data, aes(x = plot_pos, y = gwas_neg_log10_p)) +
    # Chromosome background alternating colors
    {
      if (!is.null(chr_lengths)) {
        lapply(1:nrow(chr_lengths), function(i) {
          chr_data <- chr_lengths[i, ]
          if (chr_data$chr_num %% 2 == 0) {
            annotate("rect", 
                    xmin = chr_data$chr_start, 
                    xmax = chr_data$chr_start + chr_data$max_pos,
                    ymin = 0, ymax = Inf, 
                    fill = "gray95", alpha = 0.5)
          }
        })
      }
    } +
    # Significance line
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", 
               color = "red", linewidth = 0.6) +
    # Points
    geom_point(aes(color = phenotype, 
                   size = abs(beta),
                   shape = in_both,
                   alpha = in_both)) +
    scale_shape_manual(values = c(1, 19), 
                      labels = c("GWAS only", "Both datasets"),
                      name = "Data Presence") +
    scale_alpha_manual(values = c(0.4, 0.8), guide = "none") +
    # Labels
    geom_text_repel(
      data = top_gwas_genes,
      aes(label = geneid),
      size = 3,
      fontface = "bold",
      box.padding = 0.5,
      max.overlaps = 15,
      segment.color = "gray40"
    ) +
    # Color scheme
    {
      n_phenotypes <- length(unique(gwas_plot_data$phenotype))
      if (n_phenotypes <= 9) {
        scale_color_brewer(palette = "Set1", name = "GWAS Phenotype")
      } else {
        scale_color_manual(values = colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))(n_phenotypes),
                          name = "GWAS Phenotype")
      }
    } +
    scale_size_continuous(range = c(2, 8), name = "|Effect Size|") +
    # Axes and labels
    {
      if (!is.null(chr_lengths)) {
        scale_x_continuous(
          breaks = chr_lengths$chr_center,
          labels = paste0("Ca", chr_lengths$chr_num),
          expand = c(0.01, 0)
        )
      }
    } +
    labs(
      x = "Chromosome",
      y = "-log₁₀(P-value)",
      title = "GWAS Associations",
      subtitle = sprintf("%d genes | %d significant (P<0.05) | %d in both datasets",
                        nrow(gwas_plot_data), 
                        sum(gwas_plot_data$is_sig),
                        sum(gwas_plot_data$in_both))
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",  # Will show in combined legend
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.8),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "gray40"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      plot.margin = margin(10, 10, 10, 10)
    )
  
  # ============================================================================
  # RIGHT PANEL: Expression Volcano Plot
  # ============================================================================
  
  volcano_plot <- ggplot(expr_plot_data, aes(x = logfc, y = expr_neg_log10_p)) +
    # Significance regions
    annotate("rect", xmin = 1, xmax = Inf, ymin = -log10(0.05), ymax = Inf,
             fill = "lightcoral", alpha = 0.15) +
    annotate("rect", xmin = -Inf, xmax = -1, ymin = -log10(0.05), ymax = Inf,
             fill = "lightblue", alpha = 0.15) +
    # Reference lines
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", 
               color = c("blue", "red"), linewidth = 0.5) +
    geom_vline(xintercept = 0, linetype = "solid", 
               color = "gray40", linewidth = 0.3) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "darkgreen", linewidth = 0.6) +
    # Points
    geom_point(aes(color = studies,
                   shape = in_both,
                   size = n_studies,
                   alpha = in_both)) +
    scale_shape_manual(values = c(1, 19),
                      labels = c("Expression only", "Both datasets"),
                      name = "Data Presence") +
    scale_alpha_manual(values = c(0.4, 0.8), guide = "none") +
    scale_size_continuous(range = c(2, 8), name = "# Studies") +
    # Labels
    geom_text_repel(
      data = top_expr_genes,
      aes(label = geneid),
      size = 3,
      fontface = "bold",
      box.padding = 0.5,
      max.overlaps = 15,
      segment.color = "gray40"
    ) +
    # Colors - use fewer colors for studies
    scale_color_manual(
      values = colorRampPalette(RColorBrewer::brewer.pal(8, "Dark2"))(
        length(unique(expr_plot_data$studies))
      ),
      name = "Expression Study",
      guide = guide_legend(ncol = 2, override.aes = list(size = 3))
    ) +
    labs(
      x = "Log₂ Fold Change",
      y = "-log₁₀(P-value)",
      title = "Gene Expression Changes",
      subtitle = sprintf("%d genes | %d significant (|FC|>1, P<0.05) | %d in both datasets",
                        nrow(expr_plot_data),
                        sum(expr_plot_data$is_sig),
                        sum(expr_plot_data$in_both))
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",  # Will show in combined legend
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "gray70", fill = NA, linewidth = 0.8),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "gray40"),
      plot.margin = margin(10, 10, 10, 10)
    )
  
  # ============================================================================
  # Combine plots with patchwork
  # ============================================================================
  
  combined_plot <- manhattan_plot + volcano_plot +
    plot_annotation(
      title = "Multi-Omics Integration: Split Panel View",
      subtitle = sprintf("Integrated analysis showing %d genes present in both GWAS and Expression datasets",
                        length(common_genes)),
      caption = paste("Left: GWAS Manhattan plot | Right: Expression Volcano plot",
                     "| Filled circles indicate genes present in both datasets"),
      theme = theme(
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 12, color = "gray30", hjust = 0.5),
        plot.caption = element_text(size = 10, color = "gray50", hjust = 0.5)
      )
    ) +
    plot_layout(ncol = 2, widths = c(1.2, 1), guides = "collect") &
    theme(legend.position = "bottom", legend.box = "horizontal")
  
  # Create integrated table with both GWAS and Expression data
  integrated_table <- inner_join(
    expr_summary %>% select(geneid, logfc, expr_pvalue, n_studies, studies),
    gwas_summary %>% select(geneid, chr, ps, beta, gwas_pvalue, phenotype),
    by = "geneid"
  ) %>%
    arrange(gwas_pvalue) %>%
    rename(
      GeneID = geneid,
      Expression_LogFC = logfc,
      Expression_Pvalue = expr_pvalue,
      N_Studies = n_studies,
      Studies = studies,
      Chromosome = chr,
      Position = ps,
      GWAS_Beta = beta,
      GWAS_Pvalue = gwas_pvalue,
      GWAS_Phenotype = phenotype
    ) %>%
    mutate(
      Expression_LogFC = round(Expression_LogFC, 3),
      Expression_Pvalue = format(Expression_Pvalue, scientific = TRUE, digits = 3),
      GWAS_Beta = round(GWAS_Beta, 4),
      GWAS_Pvalue = format(GWAS_Pvalue, scientific = TRUE, digits = 3)
    )
  
  return(list(plot = combined_plot, table = integrated_table))
}



# ============================================================================
# Server Logic
# ============================================================================
server <- function(input, output, session) {
  
  # Show welcome notification
  showNotification(
    "Welcome to ChickpeaOmicsR! Select data type and enter keywords to analyze.",
    type = "message",
    duration = 5
  )
  
  # ========================================================================
  # Data Summary Outputs
  # ========================================================================
  
  # Get summary statistics
  data_summary <- get_data_summary()
  
  # Value boxes
  output$totalGenesBox <- renderValueBox({
    valueBox(
      value = format(data_summary$total_genes, big.mark = ","),
      subtitle = "Total Genes Annotated",
      icon = icon("dna"),
      color = "blue"
    )
  })
  
  output$totalSNPsBox <- renderValueBox({
    valueBox(
      value = format(data_summary$total_snps, big.mark = ","),
      subtitle = paste("Total GWAS Records (", 
                      format(data_summary$unique_snps, big.mark = ","), 
                      " unique SNPs)", sep = ""),
      icon = icon("project-diagram"),
      color = "green"
    )
  })
  
  output$totalPhenotypesBox <- renderValueBox({
    valueBox(
      value = data_summary$total_phenotypes,
      subtitle = "GWAS Phenotypes",
      icon = icon("chart-bar"),
      color = "yellow"
    )
  })
  
  output$totalStudiesBox <- renderValueBox({
    valueBox(
      value = data_summary$total_studies,
      subtitle = "Expression Studies",
      icon = icon("flask"),
      color = "red"
    )
  })
  
  # Dataset summary table
  output$datasetSummary <- renderTable({
    data.frame(
      Category = c(
        "Total Genes",
        "Genes with Expression Data",
        "Genes with GWAS Data",
        "Genes in Both Datasets",
        "Total Expression Samples",
        "Total Expression Experiments",
        "Total Protein Interactions",
        "Total GO Terms"
      ),
      Count = c(
        format(data_summary$total_genes, big.mark = ","),
        format(data_summary$genes_with_expression, big.mark = ","),
        format(data_summary$genes_with_gwas, big.mark = ","),
        format(data_summary$genes_with_both, big.mark = ","),
        format(data_summary$total_samples, big.mark = ","),
        format(data_summary$total_experiments, big.mark = ","),
        format(data_summary$total_interactions, big.mark = ","),
        format(data_summary$total_go_terms, big.mark = ",")
      ),
      stringsAsFactors = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  # Phenotypes list
  output$phenotypesList <- renderDT({
    phenotype_data <- data.frame(
      Phenotype = data_summary$phenotypes,
      Description = c(
        "Aerial Part Biomass", "Aerial Side Branches", "Basal Part Biomass",
        "Basal Side Branches", "Days to Flowering", "Days to Maturity",
        "Flowering Duration", "Grain Yield", "Hundred Seed Weight",
        "Plant Biomass (cm)", "Plant Biomass", "Plant Height",
        "Pod Length of the Stem", "Primary Pods per Plant", "Pod Weight",
        "Side Branches (cm)", "Side Branches", "Seeds per Pod",
        "Total Branches (cm)", "Total Branches", "Yield per Plant",
        "Yield per Plant"
      )[1:length(data_summary$phenotypes)],
      stringsAsFactors = FALSE
    )
    
    # Count GWAS records per phenotype
    phenotype_counts <- tryCatch({
      CaGWAS %>%
        group_by(phenotype) %>%
        summarise(Records = n(), .groups = "drop")
    }, error = function(e) {
      data.frame(phenotype = character(), Records = numeric())
    })
    
    phenotype_data <- merge(
      phenotype_data, 
      phenotype_counts, 
      by.x = "Phenotype", 
      by.y = "phenotype", 
      all.x = TRUE
    )
    
    datatable(
      phenotype_data,
      options = list(
        pageLength = 10,
        scrollX = FALSE,
        dom = 't'
      ),
      rownames = FALSE
    )
  })
  
  # Studies list
  output$studiesList <- renderDT({
    study_counts <- tryCatch({
      CaExpressionSignificance %>%
        group_by(study) %>%
        summarise(
          Genes = n_distinct(geneid),
          Records = n(),
          .groups = "drop"
        ) %>%
        arrange(desc(Genes))
    }, error = function(e) {
      data.frame(study = character(), Genes = numeric(), Records = numeric())
    })
    
    colnames(study_counts) <- c("Study", "Unique Genes", "Total Records")
    
    datatable(
      study_counts,
      options = list(
        pageLength = 10,
        scrollX = FALSE,
        dom = 't'
      ),
      rownames = FALSE
    ) %>%
      formatRound(columns = c('Unique Genes', 'Total Records'), digits = 0)
  })
  
  # Chromosome information
  output$chromosomeInfo <- renderTable({
    data.frame(
      Chromosome = chromData$chr,
      Length_Mb = round(chromData$end / 1e6, 2),
      Accession = chromData$acc,
      stringsAsFactors = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  # ========================================================================
  # Analysis Section
  # ========================================================================
  
  # Update keywords based on selected data type
  observeEvent(input$data_type, {
    new_keywords <- switch(input$data_type,
      Pathway = "Flowering",
      Trait = paste(head(GWAS_available_traits, 5), collapse = "\n"),
      Stress = paste(head(gene_expression_studies, 5), collapse = "\n"),
      Gene = "LOC101488375\nLOC101488376\nLOC101488377",
      ""
    )
    updateTextAreaInput(session, "keywords", value = new_keywords)
  })
  
  # Main analysis reactive - runs when "Analyze" button is clicked
  analysis_results <- eventReactive(input$analyze, {
    req(input$keywords)
    
    withProgress(message = 'Performing analysis...', value = 0, {
      incProgress(0.2, detail = "Processing keywords...")
      
      result <- tryCatch({
        handle_analysis(input, session)
      }, error = function(e) {
        showNotification(
          paste("Analysis error:", e$message),
          type = "error",
          duration = 10
        )
        return(list(type = NULL, error = e$message))
      })
      
      incProgress(1, detail = "Complete!")
      return(result)
    })
  })
  
  # Reactive values for storing current plots
  current_values <- reactiveValues(
    plot = NULL,
    network = NULL,
    enrichplot = NULL,
    gwasplot = NULL,
    multiomicsplot = NULL
  )
  
  # Update plots when analysis completes
  observeEvent(analysis_results(), {
    res <- analysis_results()
    req(res$type)
    
    if (!is.null(res$plot)) {
      current_values$plot <- res$plot + 
        theme(axis.text = element_text(size = input$axis_text_size))
    }
    
    if (!is.null(res$network_view)) {
      current_values$network <- res$network_view
    }
    
    if (!is.null(res$enrichplot)) {
      current_values$enrichplot <- res$enrichplot
    }
    
    if (!is.null(res$gwas_plot)) {
      current_values$gwasplot <- res$gwas_plot
    }
  })
  
  # Re-render heatmap when n_genes_to_show changes
  observeEvent(input$n_genes_to_show, {
    req(global_geneExp)
    if (!is.null(global_geneExp) && nrow(global_geneExp) > 0) {
      newPlot <- plotGeneExpressionHeatmap(global_geneExp, n_genes_to_show = input$n_genes_to_show)
      current_values$plot <- newPlot + 
        theme(axis.text = element_text(size = input$axis_text_size))
    }
  })
  
  # Re-render heatmap when axis text size changes
  observeEvent(input$axis_text_size, {
    if (!is.null(current_values$plot)) {
      current_values$plot <- current_values$plot + 
        theme(axis.text = element_text(size = input$axis_text_size))
    }
  })
    
  # ========================================================================
  # Output Renderers - Plots
  # ========================================================================
  
  output$plot <- renderPlot({
    req(current_values$plot)
    current_values$plot
  }, width = function() input$plot_width, 
     height = function() input$plot_height)
  
  output$enrichmentPlot <- renderPlot({
    req(current_values$enrichplot)
    current_values$enrichplot
  }, width = function() input$plot_width, 
     height = function() input$plot_height)
  
  output$gwasPlot <- renderPlot({
    req(current_values$gwasplot)
    current_values$gwasplot
  }, width = function() input$plot_width, 
     height = function() input$plot_height)
    
  output$network <- renderVisNetwork({
    req(analysis_results()$network_view)
    net <- analysis_results()$network_view
    visNetwork(net$nodes, net$edges) %>%
      visOptions(
        highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE),
        nodesIdSelection = TRUE,
        selectedBy = "group"
      ) %>%
      visInteraction(navigationButtons = TRUE) %>%
      visLayout(randomSeed = 123)
  })
  
  # ========================================================================
  # Output Renderers - Tables
  # ========================================================================
  
  output$diffExpTable <- renderDT({
    req(analysis_results()$table)
    datatable(
      analysis_results()$table,
      extensions = c('Buttons', 'FixedColumns'),
      options = list(
        dom = 'Bfrtip',
        buttons = c('copy', 'csv', 'excel'),
        pageLength = 25,
        scrollX = TRUE,
        scrollY = "500px",
        fixedColumns = list(leftColumns = 1),
        autoWidth = TRUE,
        columnDefs = list(list(className = 'dt-center', targets = '_all'))
      ),
      filter = 'top',
      rownames = FALSE
    ) %>%
      formatRound(columns = which(sapply(analysis_results()$table, is.numeric)), digits = 3)
  })
    
  output$networkTable <- renderDT({
    req(analysis_results()$network_table)
    datatable(
      analysis_results()$network_table,
      options = list(
        pageLength = 25,
        scrollX = TRUE,
        scrollY = "500px",
        autoWidth = TRUE
      ),
      filter = 'top',
      rownames = FALSE
    )
  })
  
  output$enrichTable <- renderDT({
    req(analysis_results()$enrich_table)
    datatable(
      analysis_results()$enrich_table,
      extensions = c('Buttons'),
      options = list(
        dom = 'Bfrtip',
        buttons = c('copy', 'csv', 'excel'),
        pageLength = 25,
        scrollX = TRUE,
        scrollY = "500px",
        autoWidth = TRUE
      ),
      filter = 'top',
      rownames = FALSE
    )
  })
  
  output$gwasTable <- renderDT({
    req(analysis_results()$gwas_table)
    datatable(
      analysis_results()$gwas_table,
      options = list(
        pageLength = 25,
        scrollX = TRUE,
        scrollY = "500px",
        autoWidth = TRUE
      ),
      filter = 'top',
      rownames = FALSE
    ) %>%
      formatRound(columns = c('pvalue', 'beta'), digits = 6)
  })
  
  output$multiomicsTable <- renderDT({
    req(current_values$multiomics_table)
    datatable(
      current_values$multiomics_table,
      extensions = c('Buttons', 'FixedColumns'),
      options = list(
        dom = 'Bfrtip',
        buttons = c('copy', 'csv', 'excel'),
        pageLength = 25,
        scrollX = TRUE,
        scrollY = "500px",
        fixedColumns = list(leftColumns = 1),
        autoWidth = TRUE,
        columnDefs = list(list(className = 'dt-center', targets = '_all'))
      ),
      filter = 'top',
      rownames = FALSE,
      caption = htmltools::tags$caption(
        style = 'caption-side: top; text-align: left; color: #333; font-size: 14px;',
        htmltools::strong('Multi-Omics Integration Table: '),
        'Genes present in both GWAS and Expression datasets, ranked by GWAS p-value'
      )
    )
  })
    
  # ========================================================================
  # Multiomics Plot - Generate when tab is selected WITH DIAGNOSTICS
  # ========================================================================
  
  output$multiomicsPlot <- renderPlot({
    
    # DIAGNOSTIC LOGGING
    cat("\n=== MULTIOMICS PLOT DIAGNOSTIC ===\n")
    cat("Time:", as.character(Sys.time()), "\n")
    
    # Check if analysis has been run
    cat("Analysis results exist:", !is.null(analysis_results()), "\n")
    
    if (!is.null(analysis_results())) {
      cat("Analysis type:", analysis_results()$type, "\n")
      cat("Has table:", !is.null(analysis_results()$table), "\n")
      cat("Has gwas_table:", !is.null(analysis_results()$gwas_table), "\n")
      
      if (!is.null(analysis_results()$table)) {
        cat("Table rows:", nrow(analysis_results()$table), "\n")
        cat("Table columns:", paste(colnames(analysis_results()$table), collapse=", "), "\n")
      }
      
      if (!is.null(analysis_results()$gwas_table)) {
        cat("GWAS table rows:", nrow(analysis_results()$gwas_table), "\n")
        cat("GWAS table columns:", paste(colnames(analysis_results()$gwas_table), collapse=", "), "\n")
      }
    }
    
    # Check global_geneExp
    cat("global_geneExp exists:", exists("global_geneExp"), "\n")
    if (exists("global_geneExp")) {
      cat("global_geneExp is null:", is.null(global_geneExp), "\n")
      if (!is.null(global_geneExp)) {
        cat("global_geneExp rows:", nrow(global_geneExp), "\n")
        cat("global_geneExp columns:", paste(colnames(global_geneExp), collapse=", "), "\n")
      }
    }
    
    # Check analysis_results()$gene_expr (NEW WAY)
    cat("analysis_results()$gene_expr exists:", !is.null(analysis_results()$gene_expr), "\n")
    if (!is.null(analysis_results()$gene_expr)) {
      cat("analysis_results()$gene_expr rows:", nrow(analysis_results()$gene_expr), "\n")
      cat("analysis_results()$gene_expr columns:", paste(colnames(analysis_results()$gene_expr), collapse=", "), "\n")
    }
    cat("=================================\n\n")
    
    # Now attempt to render the plot
    tryCatch({
      # Check if analysis has been run
      if (is.null(analysis_results()) || is.null(analysis_results()$type)) {
        return(
          ggplot() +
            annotate("text", x = 0.5, y = 0.6, 
                     label = "DIAGNOSTIC: No analysis has been run",
                     size = 6, hjust = 0.5, color = "orange", fontface = "bold") +
            annotate("text", x = 0.5, y = 0.4, 
                     label = "Please click 'Run Analysis' button first",
                     size = 5, hjust = 0.5, color = "gray40") +
            theme_void()
        )
      }
      
      # Check if we have gene expression data (USE ANALYSIS_RESULTS NOW)
      gene_expr_data <- analysis_results()$gene_expr
      
      if (is.null(gene_expr_data) || nrow(gene_expr_data) == 0) {
        diag_msg <- paste0(
          "DIAGNOSTIC INFO:\n",
          "Analysis type: ", analysis_results()$type, "\n",
          "Has table: ", !is.null(analysis_results()$table), "\n",
          "Has gene_expr: ", !is.null(analysis_results()$gene_expr)
        )
        
        return(
          ggplot() +
            annotate("text", x = 0.5, y = 0.7, 
                     label = "No gene expression data available",
                     size = 6, hjust = 0.5, color = "red", fontface = "bold") +
            annotate("text", x = 0.5, y = 0.5, 
                     label = diag_msg,
                     size = 3, hjust = 0.5, color = "gray40", family = "mono") +
            annotate("text", x = 0.5, y = 0.3, 
                     label = "Check R console for detailed diagnostics",
                     size = 4, hjust = 0.5, color = "blue") +
            theme_void()
        )
      }
      
      # Check if we have GWAS data
      if (is.null(analysis_results()$gwas_table) || nrow(analysis_results()$gwas_table) == 0) {
        return(
          ggplot() +
            annotate("text", x = 0.5, y = 0.6, 
                     label = "No GWAS data available",
                     size = 6, hjust = 0.5, color = "orange", fontface = "bold") +
            annotate("text", x = 0.5, y = 0.4, 
                     label = "Selected genes have no GWAS associations.\nTry different keywords or trait names.",
                     size = 4, hjust = 0.5, color = "gray40") +
            theme_void()
        )
      }
      
      # All checks passed - generate the plot (USE gene_expr_data from analysis_results)
      cat("All checks passed - generating multiomics plot with", nrow(gene_expr_data), "expression rows...\n")
      result <- generate_multiomics_plot(gene_expr_data, analysis_results()$gwas_table)
      
      # Store the table for the table output
      current_values$multiomics_table <- result$table
      
      # Return the plot
      result$plot
      
    }, error = function(e) {
      # Error plot with detailed message
      cat("ERROR in multiomicsPlot:", e$message, "\n")
      ggplot() +
        annotate("text", x = 0.5, y = 0.7, 
                 label = "Error generating plot:",
                 size = 5, hjust = 0.5, color = "red", fontface = "bold") +
        annotate("text", x = 0.5, y = 0.5, 
                 label = e$message,
                 size = 3.5, hjust = 0.5, color = "darkred") +
        annotate("text", x = 0.5, y = 0.3, 
                 label = "Check R console for detailed diagnostics",
                 size = 4, hjust = 0.5, color = "blue") +
        theme_void()
    })
  }, width = function() input$plot_width, 
     height = function() input$plot_height)
    
  # ========================================================================
  # Download Handlers
  # ========================================================================
  
  output$downloadPlot <- downloadHandler(
    filename = function() paste0("Expression_Heatmap_", Sys.Date(), ".png"),
    content = function(file) {
      req(current_values$plot)
      ggsave(file, plot = current_values$plot, device = "png",
             width = input$plot_width/100, height = input$plot_height/100, 
             units = "in", dpi = 300)
    }
  )
  
  output$downloadEnrichmentPlot <- downloadHandler(
    filename = function() paste0("Enrichment_Plot_", Sys.Date(), ".png"),
    content = function(file) {
      req(current_values$enrichplot)
      ggsave(file, plot = current_values$enrichplot, device = "png",
             width = input$plot_width/100, height = input$plot_height/100, 
             units = "in", dpi = 300)
    }
  )
  
  output$downloadGWASPlot <- downloadHandler(
    filename = function() paste0("GWAS_Manhattan_", Sys.Date(), ".png"),
    content = function(file) {
      req(current_values$gwasplot)
      ggsave(file, plot = current_values$gwasplot, device = "png",
             width = input$plot_width/100, height = input$plot_height/100, 
             units = "in", dpi = 300)
    }
  )
  
  output$downloadMultiomicsPlot <- downloadHandler(
    filename = function() paste0("Multiomics_Plot_", Sys.Date(), ".png"),
    content = function(file) {
      req(analysis_results()$gene_expr)
      result <- generate_multiomics_plot(analysis_results()$gene_expr, analysis_results()$gwas_table)
      ggsave(file, plot = result$plot, device = "png",
             width = input$plot_width/100, height = input$plot_height/100, 
             units = "in", dpi = 300)
    }
  )
  
  output$downloadNetwork <- downloadHandler(
    filename = function() paste0("Network_", Sys.Date(), ".html"),
    content = function(file) {
      req(analysis_results()$network_view)
      net <- analysis_results()$network_view
      vn <- visNetwork(net$nodes, net$edges) %>%
        visOptions(highlightNearest = TRUE, nodesIdSelection = TRUE)
      visSave(vn, file = file)
    }
  )
}

# ============================================================================
# Helper Function: Handle Analysis WITH DIAGNOSTICS
# ============================================================================
handle_analysis <- function(input, session) {
  cat("\n=== ANALYSIS HANDLER DIAGNOSTIC ===\n")
  cat("Time:", as.character(Sys.time()), "\n")
  
  keywords <- preprocessKeywords(input$keywords)
  cat("Keywords:", paste(keywords, collapse=", "), "\n")
  cat("Data type:", input$data_type, "\n")
  
  if (length(keywords) == 0) {
    showNotification("Please enter at least one keyword.", type = "warning")
    return(list(type = NULL, error = "No keywords provided"))
  }
  
  result <- runOmicsAnalysis(
    keywords, 
    input$data_type, 
    input$n_genes_to_show, 
    input$pvalue, 
    input$fdr
  )
  
  cat("Analysis completed\n")
  cat("Has error:", !is.null(result$error), "\n")
  cat("Error message:", result$error, "\n")
  cat("Has table:", !is.null(result$table), "\n")
  cat("Has gwas_table:", !is.null(result$gwas_table), "\n")
  cat("Has gene_expr:", !is.null(result$gene_expr), "\n")
  if (!is.null(result$gene_expr)) {
    cat("gene_expr rows:", nrow(result$gene_expr), "\n")
  }
  
  # Check global_geneExp after analysis
  cat("Checking global_geneExp after runOmicsAnalysis...\n")
  cat("global_geneExp exists:", exists("global_geneExp", envir = .GlobalEnv), "\n")
  if (exists("global_geneExp", envir = .GlobalEnv)) {
    global_ge <- get("global_geneExp", envir = .GlobalEnv)
    cat("global_geneExp is null:", is.null(global_ge), "\n")
    if (!is.null(global_ge)) {
      cat("global_geneExp rows:", nrow(global_ge), "\n")
      cat("global_geneExp columns:", paste(colnames(global_ge), collapse=", "), "\n")
    }
  }
  cat("===================================\n\n")
  
  if (!is.null(result$error)) {
    return(list(type = NULL, error = result$error))
  }
  
  list(
    type = "gene_expression",
    plot = result$plot,
    table = result$table,
    gene_expr = result$gene_expr,  # ADD THIS - pass through gene_expr
    network_table = result$network_table,
    network_view = result$network_view,
    enrich_table = result$enrich_table,
    gwas_table = result$gwas_table,
    gwas_plot = result$gwas_plot,
    enrichplot = result$enrichplot
  )
}

# ============================================================================
# Run Application
# ============================================================================
shinyApp(ui = ui, server = server)