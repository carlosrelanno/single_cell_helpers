# =============================================================================
# gex_analysis_functions.R
# Gene-expression equivalents of the marker / contrast functions in
# regulon_analysis_functions.R. Same arguments, same caching and same output
# layout, so a notebook section written for regulons works for GEX by changing
# the function name:
#
#   regulon_markers()            -> gex_markers()
#   marker_count_table()         -> marker_count_table()      (shared)
#   regulon_jaccard()            -> gex_jaccard()
#   pick_top()                   -> pick_top()                (shared)
#   regulon_heatmap()            -> gex_heatmap()
#   regulon_heatmap_bycluster()  -> gex_heatmap_bycluster()
#   regulon_contrasts()          -> gex_contrasts()
#   combine_contrasts()          -> combine_contrasts()       (shared)
#   volcano_regulons()           -> volcano_genes()
#
# The shared functions are identical in both files, so both can be sourced.
# File names are the ones the GEX notebooks already used, so existing rds
# results are reused.
#
# Required packages (load in the notebook):
#   Seurat, dplyr, tidyr, purrr, tibble, readr, openxlsx, gtools,
#   ComplexHeatmap, circlize, ggplot2, ggrepel, DT
# =============================================================================

# valid Excel sheet names: <=31 chars, no  / \ ? * : [ ] , and unique
sanitize_sheet_names <- function(x) {
  s <- gsub("[/\\\\?*:\\[\\]]", "_", x)   # replace forbidden characters
  s <- substr(s, 1, 31)
  make.unique(s, sep = "_") |> substr(1, 31)
}

# -----------------------------------------------------------------------------
# gex_markers(): DE-vs-All gene markers per cluster.
# Caches the result (rds) and writes xlsx + tsv. Returns the markers tibble.
#   exp_cluster / exp_rest : mean normalised expression (expm1 of the log data)
#   genesMeta : optional data.frame with uniq_name + ensembl_gene_id
#               (e.g. genesMetadataInExperiment) to add the Ensembl id.
# -----------------------------------------------------------------------------
gex_markers <- function(seu,
                        clustering,
                        outputPath,
                        subsetName,
                        assay        = "RNA",
                        testUse      = "MAST",
                        minPct       = 30,     # percent (0-100)
                        pval         = 0.01,
                        cellSet      = "All",
                        contrastType = "DEvsAll",
                        latvars      = c(),
                        genesMeta    = NULL,
                        geneCardUrl  = "http://www.genecards.org/cgi-bin/carddisp.pl?gene=",
                        force        = FALSE) {
  
  Idents(seu)       <- clustering
  DefaultAssay(seu) <- assay
  
  dir.create(file.path(outputPath, "contrastsBtwnClusters", subsetName, contrastType),
             recursive = TRUE, showWarnings = FALSE)
  stem    <- paste(contrastType, subsetName, cellSet, clustering, minPct, testUse, sep = ".")
  baseDir <- file.path(outputPath, "contrastsBtwnClusters", subsetName, contrastType)
  outRds  <- file.path(baseDir, paste0(stem, ".rds"))
  
  if (file.exists(outRds) && !force) {
    message("reading Cluster Markers from ", outRds)
    return(readRDS(outRds))
  }
  
  message("Find Markers: ", subsetName, " / ", clustering)
  
  expr <- expm1(GetAssayData(seu, assay = assay, layer = "data"))
  
  # cells per cluster (from cell names + the clustering metadata; robust)
  cl <- seu@meta.data[[clustering]]
  names(cl) <- colnames(seu)
  cellsPerCluster <- split(colnames(seu), factor(cl))
  
  markers <- FindAllMarkers(seu, assay = assay, slot = "data",
                            min.pct = minPct / 100, return.thresh = pval,
                            test.use = testUse, only.pos = TRUE,
                            latent.vars = latvars, verbose = TRUE)
  
  # mean expression in the cluster / in the rest, only for the marker genes
  genes <- unique(markers$gene)
  cAvr <- function(x, m) Matrix::rowMeans(m[genes, colnames(m) %in% x, drop = FALSE])
  rAvr <- function(x, m) Matrix::rowMeans(m[genes, !colnames(m) %in% x, drop = FALSE])
  cm <- lapply(cellsPerCluster, cAvr, expr)
  rm <- lapply(cellsPerCluster, rAvr, expr)
  nbyCluster <- lengths(cellsPerCluster)
  
  # per-cluster average expression of every gene (for the xlsx)
  aExprs <- AverageExpression(seu, assays = assay, group.by = clustering, verbose = FALSE)[[assay]] %>%
    as.matrix() %>% as.data.frame() %>% mutate(gene = rownames(.))
  
  markers <- markers %>%
    as_tibble() %>%
    rowwise() %>%
    mutate(n_cluster   = nbyCluster[[as.character(cluster)]],
           n_rest      = sum(nbyCluster) - n_cluster,
           exp_cluster = cm[[as.character(cluster)]][gene],
           exp_rest    = rm[[as.character(cluster)]][gene]) %>%
    ungroup() %>%
    rename(pct_cluster = "pct.1", pct_rest = "pct.2") %>%
    dplyr::select(all_of(c("cluster", "gene", "avg_log2FC", "p_val_adj",
                           "exp_cluster", "exp_rest", "pct_cluster", "pct_rest",
                           "n_cluster", "n_rest")))
  
  if (!is.null(genesMeta))
    markers <- markers %>%
    left_join(genesMeta %>% dplyr::select(uniq_name, ensembl_gene_id) %>% distinct(uniq_name, .keep_all = TRUE),
              by = c("gene" = "uniq_name"))
  
  # xlsx with GeneCards hyperlink + per-cluster mean expression
  dm <- markers %>% mutate(GeneCardLink = paste0(geneCardUrl, gene)) %>% left_join(aExprs, by = "gene")
  class(dm$GeneCardLink) <- "hyperlink"
  openxlsx::write.xlsx(dm, sheetName = "ContrastVsAll",
                       file = file.path(baseDir, paste0(stem, ".xlsx")),
                       firstRow = TRUE, firstCol = TRUE, overwrite = TRUE)
  
  markers %>%
    mutate(GeneCardLink = paste0("<a href='", geneCardUrl, gene, "' target='_blank'>", gene, "</a>")) %>%
    readr::write_tsv(file.path(baseDir, paste0(stem, ".tsv")))
  
  saveRDS(markers, outRds)
  markers
}

# -----------------------------------------------------------------------------
# marker_count_table(): DT datatable of significant markers per cluster.
# (same function as in regulon_analysis_functions.R)
# -----------------------------------------------------------------------------
marker_count_table <- function(markers, pval = 0.01, caption = "Cluster sig markers") {
  tb <- table(markers[markers$p_val_adj < pval, "cluster"])
  DT::datatable(t(as.matrix(tb)), caption = caption,
                options = list(searching = FALSE, ordering = FALSE, info = FALSE,
                               paging = FALSE, scrollX = FALSE))
}

# -----------------------------------------------------------------------------
# gex_jaccard(): Jaccard-similarity heatmap of significant marker sets
# between clusters. Returns a ComplexHeatmap.
# -----------------------------------------------------------------------------
gex_jaccard <- function(markers, pval = 0.01,
                        col_fun = circlize::colorRamp2(c(0, 0.5, 1), c("white", "blue", "black"))) {
  cl  <- as.character(sort(unique(markers$cluster)))
  sig <- markers %>% filter(p_val_adj < pval)
  ma  <- split(sig$gene, factor(as.character(sig$cluster), levels = cl))
  
  jac <- matrix(NA, length(cl), length(cl), dimnames = list(cl, cl))
  for (i in cl) for (j in cl)
    jac[i, j] <- length(intersect(ma[[i]], ma[[j]])) / length(union(ma[[i]], ma[[j]]))
  
  ComplexHeatmap::Heatmap(jac, col = col_fun, name = "Jaccard",
                          column_title = "Cluster marker similarity")
}

# -----------------------------------------------------------------------------
# pick_top(): top-n markers per cluster, ranked by a column.
#   by = "avg_log2FC" (descending) or "p_val_adj" (ascending)
# (same function as in regulon_analysis_functions.R)
# -----------------------------------------------------------------------------
pick_top <- function(markers, ntop = 10, by = "avg_log2FC") {
  if (by == "p_val_adj") {
    top <- markers %>% group_by(cluster) %>% slice_min(p_val_adj, n = ntop, with_ties = FALSE) %>% ungroup()
  } else {
    top <- markers %>% group_by(cluster) %>% slice_max(.data[[by]], n = ntop, with_ties = FALSE) %>% ungroup()
  }
  unique(top$gene)
}

# -----------------------------------------------------------------------------
# gex_heatmap(): cell-level heatmap, one function for the 4 variants.
#   mode        : "continuous" (scaled log-normalised expression) or
#                 "binary" (gene detected / not detected in the cell)
#   orientation : "vertical" (genes in rows) or "horizontal" (genes in cols)
#   annotCols   : extra cell metadata columns for the annotation (besides clustering)
# Draws the heatmap and invisibly returns the Heatmap object.
# -----------------------------------------------------------------------------
gex_heatmap <- function(seu,
                        features,
                        clustering,
                        color.list,
                        mode         = c("continuous", "binary"),
                        orientation  = c("vertical", "horizontal"),
                        assay        = "RNA",
                        annotCols    = c(),
                        subsampleFrac= 0.5,
                        seed         = 1,
                        contCols     = circlize::colorRamp2(c(-2, 0, 2), c("purple", "black", "yellow")),
                        binCols      = c("Off" = "grey92", "On" = "#08306B"),
                        row_fontsize = 7,
                        col_fontsize = 10,
                        use_raster   = TRUE) {
  
  mode        <- match.arg(mode)
  orientation <- match.arg(orientation)
  set.seed(seed)
  
  dat  <- GetAssayData(seu, assay = assay, layer = "data")
  feat <- intersect(unique(sort(features)), rownames(dat))
  
  # --- annotation + cell order (built fresh; robust to reruns) ---
  allAnnots <- c(clustering, annotCols)
  hab <- FetchData(seu, vars = allAnnots)
  colnames(hab) <- c("Clusters", annotCols)
  hab$cellName <- rownames(hab)
  hab <- hab %>%
    filter(cellName %in% colnames(dat)) %>%
    arrange(across(all_of(c("Clusters", annotCols)))) %>%
    group_by(Clusters) %>% sample_frac(subsampleFrac) %>% ungroup() %>%
    as.data.frame()
  
  cellOrder <- hab$cellName
  mat <- as.matrix(dat[feat, cellOrder])          # genes x cells
  
  # --- mode-specific prep: matrix to display + row dendrogram ---
  if (mode == "continuous") {
    keep <- apply(mat, 1, sd) > 0                 # drop zero-variance rows (scale -> NaN)
    mat  <- mat[keep, , drop = FALSE]
    disp <- t(scale(t(mat)))                      # z-score per gene
    gene_hc <- hclust(dist(disp))                 # euclidean
    fillCol <- contCols
    heat_legend <- ComplexHeatmap::Legend(at = c(-2, 0, 2), col_fun = contCols, title = "Scaled\nLog(NormCounts)")
  } else {
    mat  <- (mat > 0) * 1
    keep <- rowSums(mat) > 0 & rowSums(mat) < ncol(mat)   # drop constant rows
    message(sprintf("Genes descartados por constantes: %d de %d", sum(!keep), length(keep)))
    mat  <- mat[keep, , drop = FALSE]
    gene_hc <- hclust(dist(mat, method = "binary"), method = "complete")
    disp <- matrix(ifelse(mat > 0, "On", "Off"), nrow = nrow(mat), dimnames = dimnames(mat))
    fillCol <- binCols
    heat_legend <- ComplexHeatmap::Legend(at = c("Off", "On"), legend_gp = grid::gpar(fill = binCols), title = "Gene\ndetected")
  }
  
  # --- finalize annotation aligned to columns of disp ---
  rownames(hab) <- hab$cellName
  hab$cellName <- NULL
  hab <- hab %>% mutate(across(all_of(c("Clusters", annotCols)), factor))
  stopifnot(ncol(disp) == nrow(hab))
  
  # --- annotation colors + legends ---
  colAnnotColors <- list()
  for (a in c("Clusters", annotCols)) {
    lv <- levels(hab[, a])
    colAnnotColors[[a]] <- setNames(color.list[seq_along(lv)], lv)
  }
  annLegends <- lapply(c("Clusters", annotCols), function(x)
    ComplexHeatmap::Legend(at = levels(hab[, x]),
                           legend_gp = grid::gpar(fill = colAnnotColors[[x]]),
                           title = x))
  lgdList <- c(list(heat_legend), annLegends)
  
  # --- draw, orientation-dependent ---
  if (orientation == "vertical") {          # genes in rows, cells in columns
    ht <- ComplexHeatmap::Heatmap(
      disp, col = fillCol,
      cluster_rows = gene_hc, cluster_columns = FALSE,
      column_split = hab$Clusters, column_title = NULL, cluster_column_slices = FALSE,
      top_annotation = ComplexHeatmap::HeatmapAnnotation(df = hab, show_legend = FALSE, col = colAnnotColors),
      show_column_names = FALSE, show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = row_fontsize),
      show_heatmap_legend = FALSE, use_raster = use_raster)
  } else {                                  # transposed: cells in rows, genes in columns
    ht <- ComplexHeatmap::Heatmap(
      t(disp), col = fillCol,
      cluster_rows = FALSE, row_split = hab$Clusters, row_title = NULL, cluster_row_slices = FALSE,
      cluster_columns = gene_hc,
      left_annotation = ComplexHeatmap::rowAnnotation(df = hab, show_legend = FALSE, col = colAnnotColors),
      show_row_names = FALSE, show_column_names = TRUE,
      column_names_gp = grid::gpar(fontsize = col_fontsize),
      show_heatmap_legend = FALSE, use_raster = use_raster)
  }
  
  ComplexHeatmap::draw(ht, annotation_legend_list = lgdList)
  invisible(ht)
}

# -----------------------------------------------------------------------------
# gex_heatmap_bycluster(): cluster-level aggregated gene heatmap.
# Columns are CLUSTERS (not cells) and are clustered by similarity.
#   mode = "continuous" -> mean log-normalised expression per cluster, z-scored
#                          per gene, diverging palette.
#   mode = "binary"     -> fraction of cells expressing the gene per cluster
#                          (0-1), sequential palette, no scaling.
# Draws the heatmap and invisibly returns the Heatmap object.
# -----------------------------------------------------------------------------
gex_heatmap_bycluster <- function(seu,
                                  features,
                                  clustering,
                                  color.list  = NULL,    # colors for the cluster annotation bar
                                  mode        = c("continuous", "binary"),
                                  orientation = c("vertical", "horizontal"),
                                  assay       = "RNA",
                                  clust_clusters = TRUE, # cluster the CLUSTER axis
                                  clust_genes    = TRUE, # cluster the GENE axis
                                  seqCols     = circlize::colorRamp2(c(0, 0.5, 1), c("#F7F7F7", "#6BAED6", "#08306B")),
                                  contCols    = circlize::colorRamp2(c(-2, 0, 2), c("purple", "black", "yellow")),
                                  row_fontsize = 7,
                                  col_fontsize = 10) {
  
  mode        <- match.arg(mode)
  orientation <- match.arg(orientation)
  dat  <- GetAssayData(seu, assay = assay, layer = "data")
  feat <- intersect(unique(sort(features)), rownames(dat))
  dat  <- dat[feat, , drop = FALSE]
  if (mode == "binary") dat <- dat > 0
  
  # aggregate per cluster: mean over the cluster's cells
  cl <- seu@meta.data[[clustering]]; names(cl) <- colnames(seu)
  agg <- sapply(split(colnames(seu), factor(cl)),
                function(cells) Matrix::rowMeans(dat[, cells, drop = FALSE]))
  # genes x clusters (binary -> fraction expressing; continuous -> mean expression)
  
  agg <- agg[apply(agg, 1, sd) > 0, , drop = FALSE]   # drop flat genes
  
  if (mode == "binary") {
    m   <- agg
    col <- seqCols
    legendTitle <- "Frac. cells\nexpressing"
  } else {
    m   <- t(scale(t(agg)))                           # z-score per gene
    col <- contCols
    legendTitle <- "Scaled\navg exp"
  }
  
  # cluster color mapping (same style as gex_heatmap)
  clusterColors <- NULL
  if (!is.null(color.list)) {
    lv <- colnames(m)   # cluster names
    clusterColors <- setNames(color.list[seq_along(lv)], lv)
  }
  
  if (orientation == "vertical") {           # genes in rows, clusters in columns
    topAnn <- if (!is.null(clusterColors))
      ComplexHeatmap::HeatmapAnnotation(Cluster = colnames(m),
                                        col = list(Cluster = clusterColors),
                                        show_annotation_name = FALSE,
                                        annotation_legend_param = list(Cluster = list(title = clustering)))
    else NULL
    ht <- ComplexHeatmap::Heatmap(
      m, col = col, name = legendTitle,
      cluster_rows = clust_genes, cluster_columns = clust_clusters,
      top_annotation = topAnn,
      row_names_gp = grid::gpar(fontsize = row_fontsize),
      column_names_gp = grid::gpar(fontsize = col_fontsize))
  } else {                                   # transposed: clusters in rows, genes in columns
    leftAnn <- if (!is.null(clusterColors))
      ComplexHeatmap::rowAnnotation(Cluster = rownames(t(m)),
                                    col = list(Cluster = clusterColors),
                                    show_annotation_name = FALSE,
                                    annotation_legend_param = list(Cluster = list(title = clustering)))
    else NULL
    ht <- ComplexHeatmap::Heatmap(
      t(m), col = col, name = legendTitle,
      cluster_rows = clust_clusters, cluster_columns = clust_genes,
      left_annotation = leftAnn,
      row_names_gp = grid::gpar(fontsize = col_fontsize),
      column_names_gp = grid::gpar(fontsize = row_fontsize))
  }
  
  ComplexHeatmap::draw(ht)
  invisible(ht)
}

# -----------------------------------------------------------------------------
# gex_contrasts(): per-cluster (and All-cells) condition contrasts on gene
# expression. contrastList: list where each TOP-LEVEL name is a metadata column
# and each entry is c(cond1, cond2) -> logFC of cond1 vs cond2.
# Caches (rds) and writes one xlsx per contrast. Returns the nested list.
#   minPct / minPctAll : FindMarkers min.pct (fraction) per cluster / all cells
#   genesMeta          : optional uniq_name + ensembl_gene_id table
# -----------------------------------------------------------------------------
gex_contrasts <- function(seu,
                          contrastList,
                          clustering,
                          outputPath,
                          subsetName,
                          prefix,
                          assay        = "RNA",
                          testUse      = "MAST",
                          minPct       = 0.1,
                          minPctAll    = 0.3,
                          logfcThresh  = 0.1,
                          minCells     = 3,
                          latvars      = c(),
                          cellSet      = "All",
                          genesMeta    = NULL,
                          geneCardUrl  = "http://www.genecards.org/cgi-bin/carddisp.pl?gene=",
                          force        = FALSE) {
  
  DefaultAssay(seu) <- assay
  Idents(seu) <- clustering
  contrastByCond <- list()
  
  addStats <- function(df, cond1, cond2, ident1, ident2, mExp, extra) {
    e1 <- Matrix::rowMeans(mExp[rownames(df), Idents(seu) == ident1, drop = FALSE])   # mean exp cond1
    e2 <- Matrix::rowMeans(mExp[rownames(df), Idents(seu) == ident2, drop = FALSE])   # mean exp cond2
    df <- df %>%
      mutate(gene = rownames(df)) %>%
      mutate("exp_{cond1}" := e1,
             "exp_{cond2}" := e2,
             "n_{cond1}"   := sum(Idents(seu) == ident1),
             "n_{cond2}"   := sum(Idents(seu) == ident2)) %>%
      rename("pct_{cond1}" := "pct.1", "pct_{cond2}" := "pct.2") %>%
      mutate(!!!extra, GeneCardLink = paste0(geneCardUrl, gene))
    if (!is.null(genesMeta))
      df <- df %>%
      left_join(genesMeta %>% dplyr::select(uniq_name, ensembl_gene_id) %>% distinct(uniq_name, .keep_all = TRUE),
                by = c("gene" = "uniq_name"))
    df
  }
  
  for (contrastFactor in names(contrastList)) {
    
    baseDir <- file.path(outputPath, paste0("ContrastBy", contrastFactor), subsetName)
    dir.create(baseDir, recursive = TRUE, showWarnings = FALSE)
    rdsFile <- file.path(baseDir, paste(prefix, paste0("ContrastBy", contrastFactor),
                                        subsetName, cellSet, clustering, testUse, "rds", sep = "."))
    
    if (file.exists(rdsFile) && !force) {
      message("Load Contrasts by ", contrastFactor, " from ", rdsFile)
      contrastByCond[[contrastFactor]] <- readRDS(rdsFile)[[contrastFactor]]
      next
    }
    
    mExp <- expm1(GetAssayData(seu, assay = assay, layer = "data"))
    
    for (contrast in names(contrastList[[contrastFactor]])) {
      cond1 <- contrastList[[contrastFactor]][[contrast]][1]
      cond2 <- contrastList[[contrastFactor]][[contrast]][2]
      message(contrast)
      dir.create(file.path(baseDir, contrast), recursive = TRUE, showWarnings = FALSE)
      
      clusters   <- gtools::mixedsort(levels(Idents(seu)))
      clIdents   <- Idents(seu); namesIdent <- names(clIdents)
      combined   <- factor(paste(clIdents, seu@meta.data[namesIdent, contrastFactor], sep = "."))
      names(combined) <- namesIdent
      seu <- SetIdent(seu, value = combined)
      
      contrastByCond[[contrastFactor]][[contrast]] <- list()
      
      # ---- per cluster ----
      for (cluster in clusters) {
        ident1 <- paste(cluster, cond1, sep = "."); ident2 <- paste(cluster, cond2, sep = ".")
        if (sum(Idents(seu) == ident1) < minCells | sum(Idents(seu) == ident2) < minCells) {
          message("  ", cluster, ": not enough cells"); next
        }
        message("  ", cluster)
        mc <- FindMarkers(seu, assay = assay, slot = "data",
                          ident.1 = ident1, ident.2 = ident2, latent.vars = latvars,
                          min.pct = minPct, logfc.threshold = logfcThresh, test.use = testUse) %>%
          addStats(cond1, cond2, ident1, ident2, mExp,
                   extra = list(contrastFactor = contrastFactor, contrast = contrast, cluster = cluster)) %>%
          dplyr::select(contrastFactor, contrast, cluster, gene, avg_log2FC, p_val_adj, everything())
        class(mc$GeneCardLink) <- "hyperlink"
        contrastByCond[[contrastFactor]][[contrast]][[cluster]] <- mc
      }
      
      # ---- all cells ----
      cond <- factor(seu@meta.data[namesIdent, contrastFactor]); names(cond) <- namesIdent
      seu <- SetIdent(seu, value = cond)
      mcAll <- FindMarkers(seu, assay = assay, slot = "data",
                           ident.1 = cond1, ident.2 = cond2, latent.vars = latvars,
                           min.pct = minPctAll, logfc.threshold = logfcThresh, test.use = testUse, verbose = FALSE) %>%
        addStats(cond1, cond2, cond1, cond2, mExp,
                 extra = list(contrastFactor = contrastFactor, contrast = contrast, cluster = "All")) %>%
        dplyr::select(contrastFactor, contrast, cluster, gene, avg_log2FC, p_val_adj, everything())
      class(mcAll$GeneCardLink) <- "hyperlink"
      contrastByCond[[contrastFactor]][[contrast]][["All"]] <- mcAll
      
      Idents(seu) <- clustering
      toWrite <- contrastByCond[[contrastFactor]][[contrast]]
      names(toWrite) <- sanitize_sheet_names(names(toWrite))   # Excel sheet-name limits
      openxlsx::write.xlsx(toWrite,
                           file = file.path(baseDir, contrast,
                                            paste(paste0("ContrastBy", contrastFactor), subsetName, cellSet,
                                                  clustering, contrast, testUse, "xlsx", sep = ".")),
                           overwrite = TRUE)
    }
    saveRDS(contrastByCond, rdsFile)
  }
  contrastByCond
}

# -----------------------------------------------------------------------------
# combine_contrasts(): flatten the nested contrast list into one tibble.
# (same function as in regulon_analysis_functions.R)
# -----------------------------------------------------------------------------
combine_contrasts <- function(contrastByCond) {
  contrastByCond %>%
    map(~ .x %>% map(~ bind_rows(.x)) %>% bind_rows()) %>%
    bind_rows() %>%
    mutate(cluster = factor(cluster, levels = gtools::mixedsort(unique(cluster))))
}

# -----------------------------------------------------------------------------
# volcano_genes(): volcano per cluster for one contrast.
#   xmode  = "logfc" -> x = avg_log2FC (Seurat)
#   xmode  = "ratio" -> x = log2(exp_cond1 / exp_cond2), derived from contrastList
#   nLabel = significant genes labelled per cluster (lowest p_val_adj); Inf = all
# -----------------------------------------------------------------------------
volcano_genes <- function(cByConds, cont, contrastList,
                          xmode   = c("logfc", "ratio"),
                          padjCut = 0.05, lfc = 0.25, eps = 1e-4,
                          nLabel  = 10,
                          cols = c(down = "#3B4CC0", ns = "grey70", up = "#B40426"),
                          max.overlaps = 10) {
  xmode <- match.arg(xmode)
  d <- cByConds %>% filter(contrast == cont)
  
  cf     <- names(which(sapply(contrastList, function(x) cont %in% names(x))))
  conds  <- contrastList[[cf]][[cont]]
  refName <- conds[1]                       # <- referencia = c1
  
  if (xmode == "ratio") {
    c1 <- paste0("exp_", conds[1]); c2 <- paste0("exp_", conds[2])
    d <- d %>% mutate(x = log2((.data[[c1]] + eps) / (.data[[c2]] + eps)))
    xlab <- sprintf("log2(%s / %s)", conds[1], conds[2])
  } else {
    d <- d %>% mutate(x = avg_log2FC)
    xlab <- "avg_log2FC"
  }
  
  # up/down RELATIVO A c1: up = mas expresado en c1 (x > 0); down = menos expresado en c1 (x < 0)
  d <- d %>%
    mutate(sig = p_val_adj < padjCut & abs(x) > lfc,
           dir = factor(dplyr::case_when(sig & x > 0 ~ "up",
                                         sig & x < 0 ~ "down",
                                         TRUE        ~ "ns"),
                        levels = c("down", "ns", "up")),
           y = -log10(pmax(p_val_adj, .Machine$double.xmin)))   # avoid Inf when p = 0
  
  lab <- d %>% filter(sig) %>% group_by(cluster) %>%
    slice_min(p_val_adj, n = nLabel, with_ties = FALSE) %>% ungroup()
  
  ggplot(d, aes(x, y, label = gene)) +
    geom_point(aes(color = dir)) +
    scale_color_manual(values = cols,
                       breaks = c("up", "down"),
                       labels = c(paste("Up in", refName), paste("Down in", refName)),
                       name = NULL) +
    ggrepel::geom_text_repel(data = lab, max.overlaps = max.overlaps) +
    geom_vline(xintercept = c(-lfc, lfc), lty = 3, color = "grey50") +
    geom_hline(yintercept = -log10(padjCut), lty = 2) +
    facet_wrap("cluster", scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(x = xlab, y = "-log10(p_val_adj)", title = cont) +
    theme(plot.margin = margin(t = 12, r = 8, b = 6, l = 6))
}

# =============================================================================
# FUNCTIONAL ENRICHMENT (enrichR)
#
#   enrichDF <- enrichr_markers(Cluster.markers, clustering = "res.Final",
#                               outputPath = outputPath, subsetName = subsetName)
#   enrichDF <- enrichr_contrasts(cByConds, clustering = "res.Final",
#                                 outputPath = outputPath, subsetName = subsetName)
#   enrichr_dotplot(enrichDF, db = "GO_Biological_Process_2023")
#   enrichr_barplots(enrichDF)
#   enrichr_overlap_heatmap(enrichDF, seuratSC, "res.Final", cluster = "C0")
#
# Both enrichr_*() return one row per term and cluster with:
#   Category (database), Term, TermID, abrv, Count / Pop.Hits (overlap),
#   P.value, Adjusted.P.value, Odds.Ratio, Combined.Score, Genes (";"-separated)
#   and zscore = mean / sd of the avg_log2FC of the term genes in that cluster
#   (> 0: term genes mostly up; < 0: mostly down).
# Requires: enrichR (+ internet access to the Enrichr server).
# =============================================================================

# databases to query; names are the abbreviations used in TermIDs and plots
enrichr_dbs <- c(TRR = "TRRUST_Transcription_Factors_2019",
                 BP  = "GO_Biological_Process_2023",
                 MF  = "GO_Molecular_Function_2023",
                 CC  = "GO_Cellular_Component_2023",
                 KPM = "KEGG_2019_Mouse",
                 WPM = "WikiPathways_2024_Mouse")

# internal: one Enrichr query (isolated so it can be mocked / swapped)
.enrichr_query <- function(genes, dbs) {
  enrichR::setEnrichrSite("Enrichr")
  enrichR::enrichr(genes, unname(dbs))
}

# internal: enrichR for each cluster of a DE table (top `ntop` significant genes
# by |avg_log2FC|) -> tidy table. Clusters without significant genes are skipped.
.enrichr_by_cluster <- function(de, dbs, pval, ntop) {
  de$cluster <- as.character(de$cluster)
  res <- lapply(split(de, de$cluster), function(d) {
    genes <- d %>% filter(p_val_adj < pval) %>% slice_max(abs(avg_log2FC), n = ntop, with_ties = FALSE) %>% pull(gene)
    if (length(genes) == 0) { message("  ", d$cluster[1], ": no significant genes, skipped"); return(NULL) }
    message("  ", d$cluster[1], ": ", length(genes), " genes")
    r <- .enrichr_query(genes, dbs)
    r <- r[sapply(r, function(x) is.data.frame(x) && nrow(x) > 0)]
    bind_rows(r, .id = "Category")
  })
  res <- bind_rows(res, .id = "Cluster")
  if (nrow(res) == 0) return(res)
  
  res %>%
    as_tibble() %>%
    # TermID when present (GO terms and WikiPathways), otherwise <abrv><number>
    mutate(Term = sub("(WP\\d+)$", "|\\1", Term, perl = TRUE),
           Term = sub("\\)$", "", Term),
           Term = sub("\\((GO\\:)", "|\\1", Term, perl = TRUE)) %>%
    separate(Term, into = c("Term", "TermID"), sep = "\\|", fill = "right") %>%
    mutate(Term = trimws(Term), abrv = names(dbs)[match(Category, dbs)]) %>%
    group_by(Category) %>%
    mutate(TermID = ifelse(is.na(TermID), paste0(abrv, as.numeric(factor(Term))), TermID)) %>%
    ungroup() %>%
    separate(Overlap, into = c("Count", "Pop.Hits"), convert = TRUE) %>%
    dplyr::select(-contains("Old")) %>%
    mutate(Cluster = factor(Cluster, levels = gtools::mixedsort(unique(Cluster))))
}

# internal: add the z-score of the log2FC of the genes of each term
.enrichr_zscore <- function(enrichDF, de) {
  if (nrow(enrichDF) == 0) return(enrichDF)
  fc <- de %>% transmute(Cluster = as.character(cluster), Genes = toupper(gene), avg_log2FC)
  z <- enrichDF %>%
    mutate(Cluster = as.character(Cluster), .row = row_number()) %>%
    dplyr::select(.row, Cluster, Genes) %>%
    separate_rows(Genes, sep = ";") %>%
    left_join(fc, by = c("Cluster", "Genes")) %>%
    group_by(.row) %>%
    summarise(zscore = mean(avg_log2FC, na.rm = TRUE) / sd(avg_log2FC, na.rm = TRUE), .groups = "drop")
  enrichDF %>%
    mutate(Count = as.numeric(Count), zscore = z$zscore[match(row_number(), z$.row)])
}

# internal: xlsx with the significant terms, one sheet per cluster
.enrichr_xlsx <- function(enrichDF, file, pval = 0.05) {
  s <- enrichDF %>% filter(Adjusted.P.value < pval) %>% arrange(Adjusted.P.value)
  if (nrow(s) == 0) return(invisible(NULL))
  sheets <- split(s, droplevels(factor(s$Cluster)))
  names(sheets) <- sanitize_sheet_names(names(sheets))
  openxlsx::write.xlsx(sheets, file = file, firstRow = TRUE, firstCol = TRUE, overwrite = TRUE)
}

# -----------------------------------------------------------------------------
# enrichr_markers(): enrichR of the markers of each cluster (from gex_markers()).
# For each cluster: significant markers (p_val_adj < pval), top `ntop` by log2FC.
# Caches (rds) and writes an xlsx with the significant terms (sheet per cluster):
#   <out>/contrastsBtwnClusters/<subset>/<type>/enrichR/EnrichR.<subset>.<cellSet>.<clustering>.AllClusters.*
# -----------------------------------------------------------------------------
enrichr_markers <- function(markers,
                            clustering,
                            outputPath,
                            subsetName,
                            dbs          = enrichr_dbs,
                            pval         = 0.05,
                            ntop         = 600,
                            cellSet      = "All",
                            contrastType = "DEvsAll",
                            force        = FALSE) {
  
  baseDir <- file.path(outputPath, "contrastsBtwnClusters", subsetName, contrastType, "enrichR")
  dir.create(baseDir, recursive = TRUE, showWarnings = FALSE)
  stem   <- file.path(baseDir, paste("EnrichR", subsetName, cellSet, clustering, "AllClusters", sep = "."))
  outRds <- paste0(stem, ".rds")
  
  if (file.exists(outRds) && !force) {
    message("reading Enrichment from ", outRds)
    enrichDF <- readRDS(outRds)
  } else {
    message("EnrichR of markers: ", subsetName, " / ", clustering)
    enrichDF <- .enrichr_by_cluster(markers, dbs, pval, ntop)
    saveRDS(enrichDF, outRds)
  }
  
  enrichDF <- .enrichr_zscore(enrichDF, markers)
  if (!file.exists(paste0(stem, ".zscore.xlsx")) || force)
    .enrichr_xlsx(enrichDF, paste0(stem, ".zscore.xlsx"))
  enrichDF
}

# -----------------------------------------------------------------------------
# enrichr_contrasts(): enrichR of every contrast and cluster of cByConds (from
# combine_contrasts()). For each contrast/cluster: significant genes
# (p_val_adj < pval), top `ntop` by |log2FC| (up and down together; the zscore
# tells the direction). Caches one rds per contrast + xlsx with significant terms:
#   <out>/ContrastBy<factor>/<subset>/<contrast>/enrichR/<subset>.<cellSet>.<clustering>.<factor>.<contrast>.EnrichR.*
# Returns one tibble with all contrasts (columns contrastFactor, contrast, Cluster...).
# -----------------------------------------------------------------------------
enrichr_contrasts <- function(cByConds,
                              clustering,
                              outputPath,
                              subsetName,
                              dbs      = enrichr_dbs,
                              pval     = 0.05,
                              ntop     = 300,
                              cellSet  = "All",
                              force    = FALSE) {
  
  contrasts <- cByConds %>% distinct(contrastFactor, contrast)
  res <- list()
  
  for (i in seq_len(nrow(contrasts))) {
    cf <- contrasts$contrastFactor[i]; ct <- contrasts$contrast[i]
    de <- cByConds %>% filter(contrastFactor == cf, contrast == ct)
    
    baseDir <- file.path(outputPath, paste0("ContrastBy", cf), subsetName, ct, "enrichR")
    dir.create(baseDir, recursive = TRUE, showWarnings = FALSE)
    stem   <- file.path(baseDir, paste(subsetName, cellSet, clustering, cf, ct, "EnrichR", sep = "."))
    outRds <- paste0(stem, ".rds")
    
    if (file.exists(outRds) && !force) {
      message("Load enrichment from ", outRds)
      enrichDF <- readRDS(outRds)
    } else {
      message(ct)
      enrichDF <- .enrichr_by_cluster(de, dbs, pval, ntop)
      if (nrow(enrichDF) > 0)
        enrichDF <- enrichDF %>% mutate(contrastFactor = cf, contrast = ct) %>%
        dplyr::select(contrastFactor, contrast, Cluster, everything())
      saveRDS(enrichDF, outRds)
    }
    
    enrichDF <- .enrichr_zscore(enrichDF, de)
    if (!file.exists(paste0(stem, ".zscore.xlsx")) || force)
      .enrichr_xlsx(enrichDF, paste0(stem, ".zscore.xlsx"))
    res[[paste(cf, ct)]] <- enrichDF %>% mutate(Cluster = as.character(Cluster))
  }
  
  bind_rows(res) %>%
    mutate(Cluster = factor(Cluster, levels = gtools::mixedsort(unique(Cluster))))
}

# internal: significant terms, top `topf` per database and cluster (and contrast)
.enrichr_top <- function(enrichDF, pval, minCount, topf) {
  enrichDF %>%
    filter(Adjusted.P.value < pval, Count >= minCount) %>%
    group_by(across(any_of(c("contrast", "Cluster", "Category")))) %>%
    arrange(Adjusted.P.value, desc(Combined.Score), .by_group = TRUE) %>%
    slice_head(n = topf) %>%
    ungroup()
}

# -----------------------------------------------------------------------------
# enrichr_dotplot(): overview of one database: top `topf` terms of each cluster
# (rows) x clusters (columns). Size = genes in the term, colour = zscore of
# their log2FC. With contrasts, one panel per contrast.
#   db : database name or abbreviation (names of enrichr_dbs), e.g. "BP"
# -----------------------------------------------------------------------------
enrichr_dotplot <- function(enrichDF, db = "BP", pval = 0.05, minCount = 3, topf = 5) {
  d <- enrichDF %>% filter(Category == db | abrv == db)
  terms <- .enrichr_top(d, pval, minCount, topf)$Term
  d <- d %>% filter(Term %in% terms, Adjusted.P.value < pval, Count >= minCount)
  
  p <- ggplot(d, aes(Cluster, reorder(Term, as.numeric(Cluster), FUN = min), size = Count, color = zscore)) +
    geom_point() +
    scale_color_gradient2(low = "#3B4CC0", mid = "grey85", high = "#B40426", na.value = "grey50") +
    scale_y_discrete(labels = function(x) stringr::str_trunc(x, 60)) +
    labs(x = NULL, y = NULL, title = unique(d$Category)) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
  if ("contrast" %in% names(d)) p <- p + facet_wrap("contrast", nrow = 1)
  p
}

# -----------------------------------------------------------------------------
# enrichr_barplots(): bar plot (Combined.Score, filled by zscore, labelled with
# the gene count) of the top terms of each database and cluster.
# Returns a named list (one element per database) of lists of ggplots.
# -----------------------------------------------------------------------------
enrichr_barplots <- function(enrichDF, pval = 0.05, minCount = 3, topf = 20) {
  d   <- .enrichr_top(enrichDF, pval, minCount, topf)
  grp <- intersect(c("contrast", "Cluster"), names(d))
  lapply(split(d, d$Category), function(x)
    lapply(group_split(x, across(all_of(grp))), function(y)
      ggplot(y, aes(reorder(Term, Combined.Score), Combined.Score, fill = zscore)) +
        geom_col() +
        coord_flip() +
        geom_text(aes(label = Count), position = position_stack(0.5)) +
        scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
        labs(x = NULL, subtitle = y$Category[1],
             title = paste(sapply(grp, function(v) as.character(y[[v]][1])), collapse = ".")) +
        theme_classic()))
}

# -----------------------------------------------------------------------------
# enrichr_overlap_heatmap(): for ONE cluster (and contrast), the top `topf`
# terms of each database: right, % of genes shared between terms (to spot
# redundant terms); left, scaled mean expression of the term genes in every
# cluster of `clustering`. Row annotations: zscore, Adjusted.P.value, Combined.Score.
# Draws the heatmap and invisibly returns it (NULL if < 2 terms).
# -----------------------------------------------------------------------------
enrichr_overlap_heatmap <- function(enrichDF,
                                    seu,
                                    clustering,
                                    cluster,
                                    contrast   = NULL,
                                    color.list = NULL,
                                    assay      = "RNA",
                                    pval       = 0.05,
                                    minCount   = 3,
                                    topf       = 10) {
  
  x <- enrichDF %>% filter(Cluster == cluster)
  if (!is.null(contrast)) x <- x[x$contrast == contrast, ]
  x <- .enrichr_top(x, pval, minCount, topf) %>% distinct(TermID, .keep_all = TRUE)
  if (nrow(x) < 2) { message("Less than 2 significant terms for ", cluster); return(invisible(NULL)) }
  
  # gene overlap between terms: ov[i, j] = fraction of the genes of term i also in term j
  genes <- strsplit(x$Genes, ";")
  inc <- sapply(genes, function(g) unique(unlist(genes)) %in% g) * 1
  ov  <- crossprod(inc); ov <- ov / diag(ov)
  dimnames(ov) <- list(paste0(x$abrv, ":(", x$Count, ")", x$Term), x$TermID)
  
  # mean expression of the term genes per cluster, scaled per term
  avg <- AverageExpression(seu, assays = assay, group.by = clustering, verbose = FALSE)[[assay]] %>% as.matrix()
  rownames(avg) <- toupper(rownames(avg))
  ex <- t(sapply(genes, function(g) colMeans(avg[intersect(g, rownames(avg)), , drop = FALSE])))
  ex <- t(scale(t(log1p(ex)))); ex[is.na(ex)] <- 0
  
  d  <- sqrt(2 * ncol(ov) * (1 - suppressWarnings(cor(t(ov)))))
  hc <- if (anyNA(d)) hclust(as.dist(1 - ov)) else hclust(as.dist(d), method = "average")
  
  topAnn <- if (!is.null(color.list))
    ComplexHeatmap::HeatmapAnnotation(Cluster = colnames(ex), show_legend = FALSE,
                                      col = list(Cluster = setNames(color.list[seq_len(ncol(ex))], colnames(ex))))
  else NULL
  h1 <- ComplexHeatmap::Heatmap(
    ex, name = "Scaled\nLog(AvrExp)", cluster_rows = hc, cluster_columns = FALSE,
    col = circlize::colorRamp2(c(-2, 0, 2), c("#3B4CC0", "#F7F7F7", "#B40426")),
    show_row_names = FALSE, top_annotation = topAnn, width = ncol(ex) * grid::unit(5, "mm"))
  h2 <- ComplexHeatmap::Heatmap(
    ov, name = "% Gene Overlap", cluster_rows = hc, cluster_columns = hc,
    col = circlize::colorRamp2(c(0, 1), c("white", "purple")),
    column_names_gp = grid::gpar(fontsize = 4),
    row_names_gp = grid::gpar(fontsize = if (nrow(ov) >= 50) 6 else 8),
    width = ncol(ov) * grid::unit(3, "mm"),
    column_title = paste(c(contrast, cluster), collapse = " / "),
    right_annotation = ComplexHeatmap::rowAnnotation(
      zscore = x$zscore, Adjusted.P.value = x$Adjusted.P.value, Combined.Score = x$Combined.Score,
      col = list(zscore = circlize::colorRamp2(c(-5, 0, 5), c("blue", "white", "red")),
                 Adjusted.P.value = circlize::colorRamp2(c(0, pval), c("yellow", "black")),
                 Combined.Score = circlize::colorRamp2(range(x$Combined.Score) + c(0, 1e-6), c("white", "darkgreen")))))
  
  ht <- ComplexHeatmap::draw(h1 + h2, main_heatmap = "% Gene Overlap",
                             heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
  invisible(ht)
}

# =============================================================================
# GSEA (fgsea)
#
#   gseaDF <- gsea_markers(seuratSC, clustering = "res.Final",
#                          outputPath = outputPath, subsetName = subsetName,
#                          gene.sets = file.path(gsea.dir, c("mh.all.v2024.1.Mm.symbols.gmt",
#                                                            "m5.go.bp.v2024.1.Mm.symbols.gmt")))
#   gseaDF.c <- gsea_contrasts(seuratSC, contrastList, clustering = "res.Final",
#                              outputPath = outputPath, subsetName = subsetName,
#                              gene.sets = <same as above>)
#   gsea_dotplot(gseaDF, db = "HALLMARK")
#
# Unlike enrichR (which tests a list of significant markers), GSEA needs ALL the
# genes ranked. gex_markers() only keeps positive, filtered markers, so
# gsea_markers() takes the Seurat object and ranks every gene of each cluster by
# its log2FC vs the rest of the cells.
# Requires: fgsea.
# =============================================================================

# internal: one fgsea run (isolated so it can be mocked / swapped)
.fgsea_run <- function(gene.sets, ranks, minSize, maxSize) {
  fgsea::fgsea(pathways = gene.sets, stats = ranks, minSize = minSize, maxSize = maxSize)
}

# internal: read gmt files if paths are given; upper-case genes to match any naming
.gsea_gene_sets <- function(gene.sets) {
  if (is.character(gene.sets)) gene.sets <- do.call(c, lapply(gene.sets, fgsea::gmtPathways))
  lapply(gene.sets, function(g) unique(toupper(g)))
}

# internal: FoldChange table -> ranking (genes detected in >= minPct %) -> fgsea
.gsea_rank_and_run <- function(fc, gene.sets, minPct, minSize, maxSize, label = "") {
  fc <- fc[pmax(fc$pct.1, fc$pct.2) >= minPct / 100, ]
  ranks <- setNames(fc$avg_log2FC, toupper(rownames(fc)))
  ranks <- sort(ranks[!duplicated(names(ranks)) & is.finite(ranks)], decreasing = TRUE)
  message("  ", label, ": ", length(ranks), " genes ranked")
  .fgsea_run(gene.sets, ranks, minSize, maxSize)
}

# internal: list of fgsea results (one per cluster) -> tidy tibble
.gsea_tidy <- function(res, clusters) {
  bind_rows(res, .id = "Cluster") %>%
    as_tibble() %>%
    mutate(database    = sub("_.*$", "", pathway),           # HALLMARK, GOBP, REACTOME...
           pathway     = sub("^[^_]+_", "", pathway),
           leadingEdge = sapply(leadingEdge, paste, collapse = ";"),
           Cluster     = factor(Cluster, levels = clusters[clusters %in% Cluster])) %>%
    dplyr::select(Cluster, database, pathway, NES, pval, padj, size, leadingEdge) %>%
    arrange(Cluster, padj)
}

# internal: xlsx with the significant pathways, one sheet per cluster
.gsea_xlsx <- function(gseaDF, file, pval = 0.05) {
  sig <- gseaDF[gseaDF$padj < pval & !is.na(gseaDF$padj), ]
  if (nrow(sig) == 0) return(invisible(NULL))
  sheets <- split(sig, droplevels(sig$Cluster))
  names(sheets) <- sanitize_sheet_names(names(sheets))
  openxlsx::write.xlsx(sheets, file = file, firstRow = TRUE, firstCol = TRUE, overwrite = TRUE)
}

# -----------------------------------------------------------------------------
# gsea_markers(): GSEA of each cluster vs the rest of the cells.
# For each cluster, all genes detected in >= minPct % of the cells of the cluster
# or of the rest are ranked by log2FC (cluster vs rest) and tested with fgsea.
#   gene.sets : paths to .gmt files, or a named list of gene vectors.
#               Genes are matched ignoring case (HES1 = Hes1).
# Caches (rds) and writes an xlsx with the significant pathways (sheet per cluster):
#   <out>/contrastsBtwnClusters/<subset>/<type>/GSEA/GSEA.<subset>.<cellSet>.<clustering>.AllClusters.*
# Returns a tibble: Cluster, database, pathway, NES, pval, padj, size, leadingEdge.
#   NES > 0: pathway genes are higher in the cluster; NES < 0: lower.
# -----------------------------------------------------------------------------
gsea_markers <- function(seu,
                         clustering,
                         outputPath,
                         subsetName,
                         gene.sets,
                         assay        = "RNA",
                         minPct       = 10,     # percent (0-100)
                         minSize      = 10,
                         maxSize      = 500,
                         pval         = 0.05,
                         cellSet      = "All",
                         contrastType = "DEvsAll",
                         force        = FALSE) {
  
  baseDir <- file.path(outputPath, "contrastsBtwnClusters", subsetName, contrastType, "GSEA")
  dir.create(baseDir, recursive = TRUE, showWarnings = FALSE)
  stem   <- file.path(baseDir, paste("GSEA", subsetName, cellSet, clustering, "AllClusters", sep = "."))
  outRds <- paste0(stem, ".rds")
  
  if (file.exists(outRds) && !force) {
    message("reading GSEA from ", outRds)
    return(readRDS(outRds))
  }
  
  message("GSEA of clusters: ", subsetName, " / ", clustering)
  
  gene.sets <- .gsea_gene_sets(gene.sets)
  
  Idents(seu)       <- clustering
  DefaultAssay(seu) <- assay
  clusters <- gtools::mixedsort(as.character(unique(Idents(seu))))
  
  res <- lapply(setNames(clusters, clusters), function(cl) {
    fc <- FoldChange(seu, ident.1 = cl, assay = assay)      # all genes, cluster vs rest
    .gsea_rank_and_run(fc, gene.sets, minPct, minSize, maxSize, label = cl)
  })
  
  gseaDF <- .gsea_tidy(res, clusters)
  .gsea_xlsx(gseaDF, paste0(stem, ".xlsx"), pval)
  
  saveRDS(gseaDF, outRds)
  gseaDF
}

# -----------------------------------------------------------------------------
# gsea_contrasts(): GSEA of condition contrasts inside every cluster (and All cells).
# Same contrastList as gex_contrasts(): for each contrast c(cond1, cond2) and
# cluster, all genes detected in >= minPct % of the cells of either condition are
# ranked by log2FC (cond1 vs cond2) and tested with fgsea. It takes the Seurat
# object (not cByConds) because GSEA needs every gene ranked, not only the ones
# that passed the filters of gex_contrasts().
# Caches one rds per contrast + xlsx with the significant pathways (sheet per cluster):
#   <out>/ContrastBy<factor>/<subset>/<contrast>/GSEA/<subset>.<cellSet>.<clustering>.<factor>.<contrast>.GSEA.*
# Returns one tibble: contrastFactor, contrast, Cluster, database, pathway, NES,
# pval, padj, size, leadingEdge.  NES > 0: pathway higher in cond1; < 0: higher in cond2.
# -----------------------------------------------------------------------------
gsea_contrasts <- function(seu,
                           contrastList,
                           clustering,
                           outputPath,
                           subsetName,
                           gene.sets,
                           assay    = "RNA",
                           minPct   = 10,     # percent (0-100)
                           minCells = 3,
                           minSize  = 10,
                           maxSize  = 500,
                           pval     = 0.05,
                           cellSet  = "All",
                           force    = FALSE) {
  
  DefaultAssay(seu) <- assay
  cl <- as.character(seu@meta.data[[clustering]])
  clusters <- gtools::mixedsort(unique(cl))
  sets <- NULL
  res  <- list()
  
  for (contrastFactor in names(contrastList)) {
    cond <- as.character(seu@meta.data[[contrastFactor]])
    
    for (contrast in names(contrastList[[contrastFactor]])) {
      cond1 <- contrastList[[contrastFactor]][[contrast]][1]
      cond2 <- contrastList[[contrastFactor]][[contrast]][2]
      
      baseDir <- file.path(outputPath, paste0("ContrastBy", contrastFactor), subsetName, contrast, "GSEA")
      dir.create(baseDir, recursive = TRUE, showWarnings = FALSE)
      stem   <- file.path(baseDir, paste(subsetName, cellSet, clustering, contrastFactor, contrast, "GSEA", sep = "."))
      outRds <- paste0(stem, ".rds")
      
      if (file.exists(outRds) && !force) {
        message("Load GSEA from ", outRds)
        res[[paste(contrastFactor, contrast)]] <- readRDS(outRds)
        next
      }
      
      message(contrast)
      if (is.null(sets)) sets <- .gsea_gene_sets(gene.sets)
      
      r <- list()
      for (cluster in c(clusters, "All")) {
        inCl <- if (cluster == "All") rep(TRUE, length(cl)) else cl == cluster
        c1 <- colnames(seu)[inCl & cond == cond1]
        c2 <- colnames(seu)[inCl & cond == cond2]
        if (length(c1) < minCells | length(c2) < minCells) { message("  ", cluster, ": not enough cells"); next }
        fc <- FoldChange(seu[[assay]], cells.1 = c1, cells.2 = c2)      # all genes, cond1 vs cond2
        r[[cluster]] <- .gsea_rank_and_run(fc, sets, minPct, minSize, maxSize, label = cluster)
      }
      
      gseaDF <- .gsea_tidy(r, c(clusters, "All")) %>%
        mutate(contrastFactor = contrastFactor, contrast = contrast) %>%
        dplyr::select(contrastFactor, contrast, everything())
      .gsea_xlsx(gseaDF, paste0(stem, ".xlsx"), pval)
      saveRDS(gseaDF, outRds)
      res[[paste(contrastFactor, contrast)]] <- gseaDF
    }
  }
  
  lv <- c(clusters, "All")
  bind_rows(lapply(res, function(x) mutate(x, Cluster = as.character(Cluster)))) %>%
    mutate(Cluster = factor(Cluster, levels = lv[lv %in% Cluster]))
}

# -----------------------------------------------------------------------------
# gsea_dotplot(): overview of one database: top `topf` pathways of each cluster
# (rows) x clusters (columns). Colour = NES, size = -log10(padj).
#   db : database prefix of the pathway names, e.g. "HALLMARK", "GOBP", "REACTOME"
# -----------------------------------------------------------------------------
gsea_dotplot <- function(gseaDF, db = "HALLMARK", pval = 0.05, topf = 5) {
  d <- gseaDF %>% filter(database == db, padj < .env$pval)   # .env: gseaDF also has a `pval` column
  if (nrow(d) == 0) { message("No significant pathways for ", db); return(invisible(NULL)) }
  top <- d %>% group_by(across(any_of(c("contrast", "Cluster")))) %>%
    slice_min(padj, n = topf, with_ties = FALSE) %>% pull(pathway)
  d <- d %>% filter(pathway %in% top)
  
  p <- ggplot(d, aes(Cluster, reorder(pathway, as.numeric(Cluster), FUN = min), color = NES, size = -log10(padj))) +
    geom_point() +
    scale_color_gradient2(low = "#3B4CC0", mid = "grey85", high = "#B40426") +
    scale_y_discrete(labels = function(x) stringr::str_trunc(x, 60)) +
    labs(x = NULL, y = NULL, title = db) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
  if ("contrast" %in% names(d)) p <- p + facet_wrap("contrast", nrow = 1)
  p
}

# =============================================================================
# OTHER HELPERS
# =============================================================================

# cluster_jaccard(): Jaccard entre dos clusterings (filas = `new`, columnas = `old`).
# `oldSeu` si el clustering antiguo está en otro objeto (se empareja por nombre de célula).
cluster_jaccard <- function(seu, new, old, oldSeu = seu) {
  a <- split(colnames(seu),    seu@meta.data[[new]],    drop = TRUE)
  b <- split(colnames(oldSeu), oldSeu@meta.data[[old]], drop = TRUE)
  m <- outer(seq_along(a), seq_along(b), Vectorize(function(i, j)
    length(intersect(a[[i]], b[[j]])) / length(union(a[[i]], b[[j]]))))
  dimnames(m) <- list(names(a), paste0("Old_", names(b)))
  ComplexHeatmap::Heatmap(m, name = "Jaccard",
                          col = circlize::colorRamp2(c(0, 1), c("white", "#08306B")))
}

# cc_loadings_plot(): peso relativo de los genes de ciclo celular (cc.genes de
# Seurat) en cada PC. > 1 = pesan más que la media de genes en ese PC.
cc_loadings_plot <- function(seu, pcs = 1:20, reduction = "PCA") {
  ld <- Loadings(seu, reduction = reduction)
  cc <- rownames(ld)[toupper(rownames(ld)) %in% toupper(unlist(Seurat::cc.genes))]
  if (length(cc) == 0) stop("Ningún gen de ciclo celular entre los genes de '", reduction, "'")
  message(length(cc), " genes de ciclo celular entre los genes variables")
  
  data.frame(PC = factor(colnames(ld)[pcs], levels = colnames(ld)[pcs]),
             cc = colMeans(abs(ld[cc, pcs, drop = FALSE])) / colMeans(abs(ld[, pcs, drop = FALSE]))) %>%
    ggplot(aes(PC, cc)) +
    geom_col() +
    geom_hline(yintercept = 1, lty = 2) +
    theme(axis.text.x = element_text(angle = 90))
}

# plot_props(): % de células de cada condición que cae en cada cluster
#   type   = "stacked" (una barra por condición) o "by_cluster" (un panel por cluster)
#   levels = orden de las condiciones en el eje x (opcional)
plot_props <- function(seu, clustering, condition, color.list,
                       type = c("stacked", "by_cluster"), levels = NULL) {
  type <- match.arg(type)
  d <- seu@meta.data %>%
    count(.data[[clustering]], .data[[condition]]) %>%
    group_by(.data[[condition]]) %>%
    mutate(proportion = n / sum(n) * 100) %>%
    ungroup()
  if (!is.null(levels)) d[[condition]] <- factor(d[[condition]], levels = levels)
  
  p <- ggplot(d, aes(.data[[condition]], proportion, fill = .data[[clustering]])) +
    geom_col() +
    scale_fill_manual(values = color.list) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
    labs(x = NULL, y = "Cluster proportion in sample (%)", fill = "Cluster")
  
  if (type == "by_cluster") p <- p + facet_wrap(clustering, scales = "free_y")
  p
}