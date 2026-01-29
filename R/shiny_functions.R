library(dplyr)
library(ggplot2)
library(reshape2)



# Preprocess keywords (trim, remove extra whitespace)
preprocessKeywords <- function(keywords) {
    lines <- unlist(strsplit(keywords, "\n"))
    lines <- trimws(lines)
    lines <- gsub("\t", " ", lines)
    lines[nzchar(lines)]
}

# Create Manhattan plot for GWAS data
createManhattanPlot <- function(gwasData) {
    requiredCols <- c("chr", "ps", "pvalue", "phenotype")
    if (!all(requiredCols %in% colnames(gwasData))) 
        stop("Input data must contain: chr, ps, pvalue, phenotype")
    gwasData$chr <- factor(gwasData$chr, levels = unique(gwasData$chr))
    gwasData <- gwasData %>% mutate(logp = -log10(pvalue))
    numColors <- length(unique(gwasData$chr))
    colors <- colorRampPalette(c("blue", "red"))(numColors)
    ggplot(gwasData, aes(x = ps/1e6, y = logp, color = chr)) +
        geom_point(alpha = 0.6) +
        scale_color_manual(values = colors) +
        facet_wrap(~chr, scales = "free_x") +
        labs(title = "Manhattan Plot",
             x = "Genomic Position (Mb)",
             y = expression(-log[10](p-value)),
             color = "Chromosome") +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 90, hjust = 1),
              axis.title = element_text(size = 12, face = "bold"),
              plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
              strip.text = element_text(size = 10, face = "bold"))
}

# Generate gene expression heatmap plot
plotGeneExpressionHeatmap <- function(geneExp, n_genes_to_show = 50) {
    if (nrow(geneExp) > n_genes_to_show) {
        geneExp <- geneExp[order(geneExp$logfc, decreasing = TRUE), ][1:n_genes_to_show, ]
    }
    geneExp$log_pvalue <- -log10(geneExp$pvalue)
    ggplot(geneExp, aes(x = geneid, y = study, fill = logfc, size = log_pvalue)) +
        geom_point(shape = 21) +
        scale_fill_gradient(low = "blue", high = "red") +
        scale_size(range = c(1, 10)) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
        labs(title = "Gene Expression Heatmap", x = "Gene", y = "Study")
}

# Generate protein interaction network (separate from gene expression)
generateInteractionNetwork <- function(genes) {
    ppiTable <- get_protein_interaction_table(genes)  # This function should be defined elsewhere
    if (nrow(ppiTable) > 100) ppiTable <- ppiTable[1:100, ]
    edges <- ppiTable %>% select(from = p1_geneid, to = p2_geneid, width = score)
    nodes <- ppiTable %>% select(id = p1_geneid) %>% distinct() %>%
        mutate(label = id, group = 1) %>%
        bind_rows(ppiTable %>% select(id = p2_geneid) %>% distinct() %>% mutate(label = id, group = 1)) %>% distinct()
    nodes$group <- sample(1:50, nrow(nodes), replace = TRUE)
    #list(nodes = nodes, edges = edges)
    list(networkTable = ppiTable, network= list(nodes = nodes, edges = edges))
}

# Helper function to truncate a label to maxLength characters, preserving whole words.
truncateLabel <- function(label, maxLength = 50) {
    if(nchar(label) <= maxLength) return(label)
    words <- unlist(strsplit(label, " "))
    truncated <- ""
    for(word in words) {
        newLabel <- if(truncated == "") word else paste(truncated, word)
        if(nchar(newLabel) > maxLength) break
        truncated <- newLabel
    }
    paste0(truncated, "...")
}

# Generate gene enrichment plot with enhanced details and combined labels
generateEnrichmentPlot <- function(genes) {
    geneEnrichment <- CaProteinEnrichment[CaProteinEnrichment$geneid %in% genes, ]
    enrichmentSummary <- geneEnrichment %>%
        group_by(category, term, termid) %>%
        summarize(gene_count = n(), .groups = 'drop') %>%
        arrange(desc(gene_count))
    enrichmentSummary <- enrichmentSummary[1:50, ]  # adjust as needed
    # Create combined label: "term (termid)"
    combinedLabels <- paste0(enrichmentSummary$term, " (", enrichmentSummary$termid, ")")
    enrichmentSummary$label <- sapply(combinedLabels, truncateLabel, maxLength = 50)
    nplot <- ggplot(enrichmentSummary, aes(x = reorder(label, gene_count), y = gene_count, fill = category)) +
        geom_bar(stat = "identity") +
        geom_text(aes(label = gene_count), hjust = -0.1, size = 3) +
        coord_flip() +
        scale_fill_brewer(palette = "Set3") +
        labs(title = "Gene Enrichment Analysis",
             subtitle = "Top 50 GO Terms by Gene Count",
             x = "GO Term (Term ID)",
             y = "Gene Count",
             fill = "Category") +
        theme_minimal() +
        theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
              plot.subtitle = element_text(face = "italic", size = 12, hjust = 0.5),
              axis.text.y = element_text(size = 10),
              axis.title = element_text(size = 12))
    return(list(plot = nplot, table = geneEnrichment))
}

# Generate GWAS plot from gene candidates
generateGWASPlot <- function(genes) {
    gwasData <- CaGWAS[CaGWAS$geneid %in% genes, ]
    manPlot <- if(nrow(gwasData) > 0) createManhattanPlot(gwasData) else NULL
    return(list(manPlot = manPlot, gwasData = gwasData))
}

# Main analysis function for omics data (renamed from analyzeGeneExpression)
runOmicsAnalysis <- function(keywords, data_type = "Pathway", n_genes_to_show = 50, pvalue = 0.05, fdr = 0.05) {
    cat("\n=== runOmicsAnalysis DIAGNOSTIC ===\n")
    cat("Keywords:", paste(keywords, collapse=", "), "\n")
    cat("Data type:", data_type, "\n")
    
    genes <- switch(data_type,
                    Pathway = get_geneids_bygotermkeywords(keywords),
                    Trait = get_geneids_bytrait(keywords),
                    Stress = get_geneids_bystudy(keywords),
                    Gene = keywords,
                    NULL)
    
    cat("Genes found:", length(genes), "\n")
    if (is.null(genes) || length(genes) == 0)
        return(list(plot = NULL, table = NULL, error = "No genes found for the criteria."))
    
    geneExp <- get_gene_logfc_bycategory(unlist(genes), pvalue = pvalue, fdr = fdr)
    cat("After get_gene_logfc_bycategory - rows:", if(is.null(geneExp)) "NULL" else nrow(geneExp), "\n")
    
    if (data_type == "Stress") geneExp <- geneExp[geneExp$study %in% keywords, ]
    cat("After stress filter (if applied) - rows:", if(is.null(geneExp)) "NULL" else nrow(geneExp), "\n")
    
    cat("Setting global_geneExp...\n")
    global_geneExp <<- geneExp
    cat("global_geneExp set. Is null:", is.null(geneExp), "\n")
    cat("===================================\n\n")
    
    if (is.null(geneExp) || nrow(geneExp) == 0)
        return(list(plot = NULL, table = NULL, error = "No expression data found."))
    
    # Differential expression table
    geneExpTable <- dcast(geneExp, geneid ~ study, value.var = "logfc")
    if (ncol(geneExpTable) > 2)
        geneExpTable[, -1] <- lapply(geneExpTable[, -1], function(x) format(round(x, 3), nsmall = 3))
    else
        geneExpTable[, -1] <- format(round(geneExpTable[, -1], 3), nsmall = 3)
    geneExpTable <- merge(geneExpTable, CaGenomeAnnotation, by = "geneid", all.x = TRUE)
    
    heatmapPlot <- plotGeneExpressionHeatmap(geneExp, n_genes_to_show)
    
    # Network: get both network table and network view
    network <- generateInteractionNetwork(genes)
    network_table <- network$networkTable
    network_view <- network$network
    
    # Enrichment: get plot and table from generateEnrichmentPlot
    enrichObj <- generateEnrichmentPlot(genes)
    
    # GWAS table and Manhattan plot
    gwasPlotObj <- generateGWASPlot(genes)
    manPlot <- gwasPlotObj$manPlot
    gwas_table <- gwasPlotObj$gwasData
    
    cat("Returning from runOmicsAnalysis with gene_expr rows:", nrow(geneExp), "\n")
    
    list(
         plot = heatmapPlot,
         table = geneExpTable,
         gene_expr = geneExp,  # ADD THIS - the raw gene expression data for multiomics plot
         enrichplot = enrichObj$plot,
         network_table = network_table,
         network_view = network_view,
         gwas_plot = manPlot,
         enrich_table = enrichObj$table,
         gwas_table = gwas_table
    )
}

# Function to handle analysis (now only omics analysis is supported)
handle_analysis <- function(input, session) {
  keywords <- preprocessKeywords(input$keywords)
  result <- runOmicsAnalysis(keywords, input$data_type, input$n_genes_to_show, input$pvalue, input$fdr)
  if (!is.null(result$error)) {
    showNotification(result$error, type = "error")
    return(list(type = NULL))
  }
  list(
    type = "gene_expression",
    plot = result$plot,
    table = result$table,
    network_table = result$network_table,
    network_view = result$network_view,
    enrichplot = result$enrichplot,
    gwas_plot = result$gwas_plot,
    enrich_table = result$enrich_table,
    gwas_table = result$gwas_table
  )
}