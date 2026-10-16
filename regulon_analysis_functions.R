# =============================================================================
# regulon_analysis_functions.R
# Reusable functions for SCENIC regulon analysis on Seurat objects.
# source() this file from your analysis notebook, then call the functions
# per subset (All, Myocardium, ...) changing only the arguments.
#
# Required packages (load in the notebook):
#   Seurat, dplyr, tidyr, purrr, tibble, readr, openxlsx, gtools,
#   ComplexHeatmap, circlize, ggplot2, ggrepel, DT
# =============================================================================

# -----------------------------------------------------------------------------
# add_regulon_assay(): import an AUC or binarized regulon matrix (cells x regulons
# CSV, as written by the python pipeline) into a Seurat object as a new assay.
# Regulon names are kept as-is (e.g. "Hey2(+)", "Foxp1(-)") so the activator /
# repressor sign is preserved. NOTE: Seurat may rewrite some characters on
# assay creation -> check head(rownames(obj[["AUC"]])) afterwards.
# -----------------------------------------------------------------------------
add_regulon_assay <- function(obj, csv, assayName = "AUC") {
  m <- read.csv(csv, row.names = 1, check.names = FALSE)
  m <- t(as.matrix(m))                                  # regulons x cells
  common <- intersect(colnames(obj), colnames(m))
  message(sprintf(">> %s: %d/%d cells in common", assayName, length(common), ncol(obj)))
  obj[[assayName]] <- CreateAssayObject(data = m[, common])
  obj
}

# regulon feature name -> TF symbol (strips (+)/(-) or _pos/_neg suffixes)
regulon_to_tf <- function(x) {
  x <- sub("\\(.*$", "", x)        # Hey2(+) -> Hey2
  x <- sub("_(pos|neg)$", "", x)   # Hey2_pos -> Hey2
  x
}

# valid Excel sheet names: <=31 chars, no  / \ ? * : [ ] , and unique
sanitize_sheet_names <- function(x) {
  s <- gsub("[/\\\\?*:\\[\\]]", "_", x)   # replace forbidden characters
  s <- substr(s, 1, 31)
  make.unique(s, sep = "_") |> substr(1, 31)
}


# -----------------------------------------------------------------------------
# regulon_markers(): DE-vs-All regulon markers per cluster.
# Caches the result (rds) and writes xlsx + tsv. Returns the markers tibble.
# -----------------------------------------------------------------------------
regulon_markers <- function(seu,
                            clustering,
                            outputPath,
                            subsetName,
                            assay        = "AUC",
                            testUse      = "wilcox",
                            minPct       = 0,      # percent (0-100); 0 = no filter
                            pval         = 0.01,
                            cellSet      = "All",
                            contrastType = "DEvsAll",
                            latvars      = c(),
                            eps          = 1e-4,   # pseudocount for the activity ratio
                            geneCardUrl  = "https://www.informatics.jax.org/quicksearch/summary?queryType=exactPhrase&query=",
                            force        = FALSE) {
  
  Idents(seu)       <- clustering
  DefaultAssay(seu) <- assay
  
  dir.create(file.path(outputPath, "contrastsBtwnClusters", subsetName, contrastType),
             recursive = TRUE, showWarnings = FALSE)
  stem    <- paste(contrastType, "Regulons", subsetName, cellSet, clustering, minPct, testUse, sep = ".")
  baseDir <- file.path(outputPath, "contrastsBtwnClusters", subsetName, contrastType)
  outRds  <- file.path(baseDir, paste0(stem, ".rds"))
  
  if (file.exists(outRds) && !force) {
    message("reading Regulon Markers from ", outRds)
    return(readRDS(outRds))
  }
  
  message("Find Regulon Markers: ", subsetName, " / ", clustering)
  
  act <- GetAssayData(seu, assay = assay, layer = "data")
  
  # cells per cluster (from cell names + the clustering metadata; robust)
  cl <- seu@meta.data[[clustering]]
  names(cl) <- colnames(seu)
  cellsPerCluster <- split(colnames(seu), factor(cl))
  
  markers <- FindAllMarkers(seu, assay = assay, slot = "data",
                            min.pct = minPct / 100, return.thresh = pval,
                            test.use = testUse, only.pos = TRUE,
                            latent.vars = latvars, verbose = TRUE)
  
  cAvr <- function(x, m) Matrix::rowMeans(m[, colnames(m) %in% x, drop = FALSE])
  rAvr <- function(x, m) Matrix::rowMeans(m[, !colnames(m) %in% x, drop = FALSE])
  cm <- lapply(cellsPerCluster, cAvr, act)
  rm <- lapply(cellsPerCluster, rAvr, act)
  nbyCluster <- lengths(cellsPerCluster)
  
  aAct <- as.data.frame(cm) %>% mutate(gene = rownames(.))
  
  markers <- markers %>%
    as_tibble() %>%
    rowwise() %>%
    mutate(n_cluster = nbyCluster[[as.character(cluster)]],
           n_rest    = sum(nbyCluster) - n_cluster,
           act_cluster = cm[[as.character(cluster)]][gene],
           act_rest    = rm[[as.character(cluster)]][gene],
           log2_act_ratio = log2((act_cluster + eps) / (act_rest + eps)),   # log2(cluster / rest)
           tf = regulon_to_tf(gene)) %>%
    ungroup() %>%
    rename(pct_cluster = "pct.1", pct_rest = "pct.2") %>%
    dplyr::select(all_of(c("cluster", "gene", "tf", "avg_log2FC", "log2_act_ratio", "p_val_adj",
                           "act_cluster", "act_rest", "pct_cluster", "pct_rest",
                           "n_cluster", "n_rest")))
  
  # xlsx with GeneCards hyperlink + per-cluster mean activity
  dm <- markers %>% mutate(GeneCardLink = paste0(geneCardUrl, tf)) %>% left_join(aAct, by = "gene")
  class(dm$GeneCardLink) <- "hyperlink"
  openxlsx::write.xlsx(dm, sheetName = "ContrastVsAll",
                       file = file.path(baseDir, paste0(stem, ".xlsx")),
                       firstRow = TRUE, firstCol = TRUE, overwrite = TRUE)
  
  markers %>%
    mutate(GeneCardLink = paste0("<a href='", geneCardUrl, tf, "' target='_blank'>", gene, "</a>")) %>%
    readr::write_tsv(file.path(baseDir, paste0(stem, ".tsv")))
  
  saveRDS(markers, outRds)
  markers
}

# -----------------------------------------------------------------------------
# marker_count_table(): DT datatable of significant regulons per cluster.
# -----------------------------------------------------------------------------
marker_count_table <- function(markers, pval = 0.01, caption = "Cluster sig regulons") {
  tb <- table(markers[markers$p_val_adj < pval, "cluster"])
  DT::datatable(t(as.matrix(tb)), caption = caption,
                options = list(searching = FALSE, ordering = FALSE, info = FALSE,
                               paging = FALSE, scrollX = FALSE))
}

# -----------------------------------------------------------------------------
# regulon_jaccard(): Jaccard-similarity heatmap of significant marker sets
# between clusters. Returns a ComplexHeatmap.
# -----------------------------------------------------------------------------
regulon_jaccard <- function(markers, pval = 0.01,
                            col_fun = circlize::colorRamp2(c(0, 0.5, 1), c("white", "blue", "black"))) {
  ma <- markers %>%
    filter(p_val_adj < pval) %>%
    dplyr::select(cluster, gene) %>%
    group_split(cluster) %>%
    set_names(sort(unique(markers$cluster))) %>%
    lapply(function(x) x$gene)
  
  cl  <- names(ma)
  jac <- matrix(NA, length(cl), length(cl), dimnames = list(cl, cl))
  for (i in cl) for (j in cl)
    jac[i, j] <- length(intersect(ma[[i]], ma[[j]])) / length(union(ma[[i]], ma[[j]]))
  
  ComplexHeatmap::Heatmap(jac, col = col_fun, name = "Jaccard",
                          column_title = "Cluster regulon similarity")
}

# -----------------------------------------------------------------------------
# pick_top(): top-n regulons per cluster, ranked by a column.
#   by = "avg_log2FC" (descending) or "p_val_adj" (ascending)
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
# regulon_heatmap(): one function for the 4 variants.
#   mode        : "continuous" (scaled AUC) or "binary" (0/1 from BIN assay)
#   orientation : "vertical" (regulons in rows) or "horizontal" (regulons in cols)
#   annotCols   : extra cell metadata columns for the annotation (besides clustering)
# Draws the heatmap and invisibly returns the Heatmap object.
# -----------------------------------------------------------------------------
regulon_heatmap <- function(seu,
                            features,
                            clustering,
                            color.list,
                            mode         = c("continuous", "binary"),
                            orientation  = c("vertical", "horizontal"),
                            assay        = if (mode[1] == "binary") "BIN" else "AUC",
                            annotCols    = c(),
                            subsampleFrac= 0.5,
                            seed         = 1,
                            contCols     = circlize::colorRamp2(c(-2, 0, 2), c("#3B4CC0", "#F7F7F7", "#B40426")),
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
  mat <- as.matrix(dat[feat, cellOrder])          # regulons x cells
  
  # --- mode-specific prep: matrix to display + row dendrogram ---
  if (mode == "continuous") {
    keep <- apply(mat, 1, sd) > 0                 # drop zero-variance rows (scale -> NaN)
    mat  <- mat[keep, , drop = FALSE]
    disp <- t(scale(t(mat)))                      # z-score per regulon
    reg_hc  <- hclust(dist(disp))                 # euclidean
    fillCol <- contCols
    heat_legend <- ComplexHeatmap::Legend(at = c(-2, 0, 2), col_fun = contCols, title = "Scaled\nAUC")
  } else {
    keep <- rowSums(mat) > 0 & rowSums(mat) < ncol(mat)   # drop constant rows
    message(sprintf("Regulones descartados por constantes: %d de %d", sum(!keep), length(keep)))
    mat  <- mat[keep, , drop = FALSE]
    reg_hc  <- hclust(dist(mat, method = "binary"), method = "complete")
    disp <- matrix(ifelse(mat > 0, "On", "Off"), nrow = nrow(mat), dimnames = dimnames(mat))
    fillCol <- binCols
    heat_legend <- ComplexHeatmap::Legend(at = c("Off", "On"), legend_gp = grid::gpar(fill = binCols), title = "Regulon\nactivity")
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
  if (orientation == "vertical") {          # regulons in rows, cells in columns
    ht <- ComplexHeatmap::Heatmap(
      disp, col = fillCol,
      cluster_rows = reg_hc, cluster_columns = FALSE,
      column_split = hab$Clusters, column_title = NULL, cluster_column_slices = FALSE,
      top_annotation = ComplexHeatmap::HeatmapAnnotation(df = hab, show_legend = FALSE, col = colAnnotColors),
      show_column_names = FALSE, show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = row_fontsize),
      show_heatmap_legend = FALSE, use_raster = use_raster)
  } else {                                  # transposed: cells in rows, regulons in columns
    ht <- ComplexHeatmap::Heatmap(
      t(disp), col = fillCol,
      cluster_rows = FALSE, row_split = hab$Clusters, row_title = NULL, cluster_row_slices = FALSE,
      cluster_columns = reg_hc,
      left_annotation = ComplexHeatmap::rowAnnotation(df = hab, show_legend = FALSE, col = colAnnotColors),
      show_row_names = FALSE, show_column_names = TRUE,
      column_names_gp = grid::gpar(fontsize = col_fontsize),
      show_heatmap_legend = FALSE, use_raster = use_raster)
  }
  
  ComplexHeatmap::draw(ht, annotation_legend_list = lgdList, use_raster = use_raster)
  invisible(ht)
}

# -----------------------------------------------------------------------------
# regulon_contrasts(): per-cluster (and All-cells) condition contrasts on regulon
# activity. contrastList: list where each TOP-LEVEL name is a metadata column and
# each entry is c(cond1, cond2) -> logFC of cond1 vs cond2.
# Caches (rds) and writes one xlsx per contrast. Returns the nested list.
# -----------------------------------------------------------------------------
regulon_contrasts <- function(seu,
                              contrastList,
                              clustering,
                              outputPath,
                              subsetName,
                              prefix,
                              assay        = "AUC",
                              testUse      = "wilcox",
                              minPct       = 0,
                              minPctAll    = 0,
                              logfcThresh  = 0,
                              minCells     = 3,
                              latvars      = c(),
                              cellSet      = "All",
                              eps          = 1e-4,   # pseudocount for the activity ratio
                              geneCardUrl  = "https://www.informatics.jax.org/quicksearch/summary?queryType=exactPhrase&query=",
                              force        = FALSE) {
  
  DefaultAssay(seu) <- assay
  Idents(seu) <- clustering
  contrastByCond <- list()
  
  addStats <- function(df, cond1, cond2, ident1, ident2, mAct, extra) {
    a1 <- rowMeans(mAct[rownames(df), Idents(seu) == ident1, drop = FALSE])   # mean act cond1
    a2 <- rowMeans(mAct[rownames(df), Idents(seu) == ident2, drop = FALSE])   # mean act cond2
    df %>%
      mutate(regulon = rownames(df), tf = regulon_to_tf(regulon)) %>%
      mutate("act_{cond1}"   := a1,
             "act_{cond2}"   := a2,
             log2_act_ratio  = log2((a1 + eps) / (a2 + eps)),   # log2(cond1 / cond2)
             "n_{cond1}"     := sum(Idents(seu) == ident1),
             "n_{cond2}"     := sum(Idents(seu) == ident2)) %>%
      rename("pct_{cond1}" := "pct.1", "pct_{cond2}" := "pct.2") %>%
      mutate(!!!extra, GeneCardLink = paste0(geneCardUrl, tf))
  }
  
  for (contrastFactor in names(contrastList)) {
    
    baseDir <- file.path(outputPath, paste0("ContrastBy", contrastFactor), subsetName)
    dir.create(baseDir, recursive = TRUE, showWarnings = FALSE)
    rdsFile <- file.path(baseDir, paste(prefix, "Regulons", paste0("ContrastBy", contrastFactor),
                                        subsetName, cellSet, clustering, testUse, "rds", sep = "."))
    
    if (file.exists(rdsFile) && !force) {
      message("Load Contrasts by ", contrastFactor, " from ", rdsFile)
      contrastByCond <- readRDS(rdsFile)
      next
    }
    
    mAct <- GetAssayData(seu, assay = assay, layer = "data")
    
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
        mc <- FindMarkers(seu, assay = assay, slot = "data",
                          ident.1 = ident1, ident.2 = ident2, latent.vars = latvars,
                          min.pct = minPct, logfc.threshold = logfcThresh, test.use = testUse) %>%
          addStats(cond1, cond2, ident1, ident2, mAct,
                   extra = list(contrastFactor = contrastFactor, contrast = contrast, cluster = cluster)) %>%
          dplyr::select(contrastFactor, contrast, cluster, regulon, tf, avg_log2FC, log2_act_ratio, p_val_adj, everything())
        class(mc$GeneCardLink) <- "hyperlink"
        contrastByCond[[contrastFactor]][[contrast]][[cluster]] <- mc
      }
      
      # ---- all cells ----
      cond <- factor(seu@meta.data[namesIdent, contrastFactor]); names(cond) <- namesIdent
      seu <- SetIdent(seu, value = cond)
      mcAll <- FindMarkers(seu, assay = assay, slot = "data",
                           ident.1 = cond1, ident.2 = cond2, latent.vars = latvars,
                           min.pct = minPctAll, logfc.threshold = logfcThresh, test.use = testUse, verbose = FALSE) %>%
        addStats(cond1, cond2, cond1, cond2, mAct,
                 extra = list(contrastFactor = contrastFactor, contrast = contrast, cluster = "All")) %>%
        dplyr::select(cluster, regulon, tf, avg_log2FC, log2_act_ratio, p_val_adj, everything())
      class(mcAll$GeneCardLink) <- "hyperlink"
      contrastByCond[[contrastFactor]][[contrast]][["All"]] <- mcAll
      
      Idents(seu) <- clustering
      toWrite <- contrastByCond[[contrastFactor]][[contrast]]
      names(toWrite) <- sanitize_sheet_names(names(toWrite))   # Excel sheet-name limits
      openxlsx::write.xlsx(toWrite,
                           file = file.path(baseDir, contrast,
                                            paste("Regulons", paste0("ContrastBy", contrastFactor), subsetName, cellSet,
                                                  clustering, contrast, testUse, "xlsx", sep = ".")),
                           overwrite = TRUE)
    }
    saveRDS(contrastByCond, rdsFile)
  }
  contrastByCond
}

# -----------------------------------------------------------------------------
# combine_contrasts(): flatten the nested contrast list into one tibble.
# -----------------------------------------------------------------------------
combine_contrasts <- function(contrastByCond) {
  contrastByCond %>%
    map(~ .x %>% map(~ bind_rows(.x)) %>% bind_rows()) %>%
    bind_rows() %>%
    mutate(cluster = factor(cluster, levels = gtools::mixedsort(unique(cluster))))
}

# -----------------------------------------------------------------------------
# volcano_regulons(): volcano per cluster for one contrast.
#   xmode = "logfc"  -> x = avg_log2FC (Seurat)
#   xmode = "ratio"  -> x = log2(act_cond1 / act_cond2), derived from contrastList
# -----------------------------------------------------------------------------
volcano_regulons <- function(cByConds, cont, contrastList,
                             xmode   = c("ratio", "logfc"),
                             padjCut = 0.01, lfc = 0.25, eps = 1e-4,
                             cols = c(down = "#3B4CC0", ns = "grey70", up = "#B40426"),
                             max.overlaps = 10) {
  xmode <- match.arg(xmode)
  d <- cByConds %>% filter(contrast == cont)
  
  cf     <- names(which(sapply(contrastList, function(x) cont %in% names(x))))
  conds  <- contrastList[[cf]][[cont]]
  refName <- conds[1]                       # <- referencia = c1
  
  if (xmode == "ratio") {
    c1 <- paste0("act_", conds[1]); c2 <- paste0("act_", conds[2])
    d <- d %>% mutate(x = log2((.data[[c1]] + eps) / (.data[[c2]] + eps)))
    xlab <- sprintf("log2(%s / %s)", conds[1], conds[2])
  } else {
    d <- d %>% mutate(x = avg_log2FC)
    xlab <- "avg_log2FC"
  }
  
  # up/down RELATIVO A c1: up = mas activo en c1 (x > 0); down = menos activo en c1 (x < 0)
  d <- d %>%
    mutate(sig = p_val_adj < padjCut & abs(x) > lfc,
           dir = factor(dplyr::case_when(sig & x > 0 ~ "up",
                                         sig & x < 0 ~ "down",
                                         TRUE        ~ "ns"),
                        levels = c("down", "ns", "up")))
  
  ggplot(d, aes(x, -log10(p_val_adj), label = regulon)) +
    geom_point(aes(color = dir)) +
    scale_color_manual(values = cols,
                       breaks = c("up", "down"),
                       labels = c(paste("Up in", refName), paste("Down in", refName)),
                       name = NULL) +
    ggrepel::geom_text_repel(data = dplyr::filter(d, sig), max.overlaps = max.overlaps) +
    geom_vline(xintercept = c(-lfc, lfc), lty = 3, color = "grey50") +
    geom_hline(yintercept = -log10(padjCut), lty = 2) +
    facet_wrap("cluster", scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(x = xlab, title = cont) +
    theme(plot.margin = margin(t = 12, r = 8, b = 6, l = 6))
}

# -----------------------------------------------------------------------------
# regulon_heatmap_bycluster(): cluster-level aggregated regulon heatmap.
# Columns are CLUSTERS (not cells) and are clustered by similarity.
#   mode = "binary"     -> fraction of cells "on" per cluster (0-1), sequential
#                          palette, no scaling.
#   mode = "continuous" -> mean AUC per cluster, z-scored per regulon, diverging
#                          palette.
# Draws the heatmap and invisibly returns the Heatmap object.
# -----------------------------------------------------------------------------
regulon_heatmap_bycluster <- function(seu,
                                      features,
                                      clustering,
                                      color.list  = NULL,    # colors for the cluster annotation bar
                                      mode        = c("binary", "continuous"),
                                      orientation = c("vertical", "horizontal"),
                                      assay       = if (mode[1] == "binary") "BIN" else "AUC",
                                      clust_clusters = TRUE, # cluster the CLUSTER axis
                                      clust_regulons = TRUE, # cluster the REGULON axis
                                      seqCols     = circlize::colorRamp2(c(0, 0.5, 1), c("#F7F7F7", "#6BAED6", "#08306B")),
                                      contCols    = circlize::colorRamp2(c(-2, 0, 2), c("#3B4CC0", "#F7F7F7", "#B40426")),
                                      row_fontsize = 7,
                                      col_fontsize = 10) {
  
  mode        <- match.arg(mode)
  orientation <- match.arg(orientation)
  dat  <- GetAssayData(seu, assay = assay, layer = "data")
  feat <- intersect(unique(sort(features)), rownames(dat))
  dat  <- dat[feat, , drop = FALSE]
  
  # aggregate per cluster: mean over the cluster's cells
  cl <- seu@meta.data[[clustering]]; names(cl) <- colnames(seu)
  agg <- sapply(split(colnames(seu), factor(cl)),
                function(cells) Matrix::rowMeans(dat[, cells, drop = FALSE]))
  # regulons x clusters (binary -> fraction on; continuous -> mean activity)
  
  agg <- agg[apply(agg, 1, sd) > 0, , drop = FALSE]   # drop flat regulons
  
  if (mode == "binary") {
    m   <- agg
    col <- seqCols
    legendTitle <- "Frac. cells\nactive"
  } else {
    m   <- t(scale(t(agg)))                           # z-score per regulon
    col <- contCols
    legendTitle <- "Scaled\nAUC"
  }
  
  # cluster color mapping (same style as regulon_heatmap)
  clusterColors <- NULL
  if (!is.null(color.list)) {
    lv <- colnames(m)   # cluster names
    clusterColors <- setNames(color.list[seq_along(lv)], lv)
  }
  
  if (orientation == "vertical") {           # regulons in rows, clusters in columns
    topAnn <- if (!is.null(clusterColors))
      ComplexHeatmap::HeatmapAnnotation(Cluster = colnames(m),
                                        col = list(Cluster = clusterColors),
                                        show_annotation_name = FALSE,
                                        annotation_legend_param = list(Cluster = list(title = clustering)))
    else NULL
    ht <- ComplexHeatmap::Heatmap(
      m, col = col, name = legendTitle,
      cluster_rows = clust_regulons, cluster_columns = clust_clusters,
      top_annotation = topAnn,
      row_names_gp = grid::gpar(fontsize = row_fontsize),
      column_names_gp = grid::gpar(fontsize = col_fontsize))
  } else {                                   # transposed: clusters in rows, regulons in columns
    leftAnn <- if (!is.null(clusterColors))
      ComplexHeatmap::rowAnnotation(Cluster = rownames(t(m)),
                                    col = list(Cluster = clusterColors),
                                    show_annotation_name = FALSE,
                                    annotation_legend_param = list(Cluster = list(title = clustering)))
    else NULL
    ht <- ComplexHeatmap::Heatmap(
      t(m), col = col, name = legendTitle,
      cluster_rows = clust_clusters, cluster_columns = clust_regulons,
      left_annotation = leftAnn,
      row_names_gp = grid::gpar(fontsize = col_fontsize),
      column_names_gp = grid::gpar(fontsize = row_fontsize))
  }
  
  ComplexHeatmap::draw(ht)
  invisible(ht)
}

# -----------------------------------------------------------------------------
# plot_grn(): draw a focused regulatory network from SCENIC edges.
#   edges : path to adj.tsv / regulon_edges.csv, OR a data.frame with columns
#           TF, target and a weight column ("importance" or "weight").
#   tfs   : TFs (hubs) to keep. topN: top targets per TF by weight.
# TF nodes are highlighted; targets shared by >=2 TFs get their own colour.
# Requires: igraph, ggraph, ggplot2, dplyr, readr.
# Returns a ggraph plot.
# -----------------------------------------------------------------------------
plot_grn <- function(edges, tfs, topN = 15,
                     layout = "fr", title = NULL,
                     tf_color = "firebrick", target_color = "grey70",
                     shared_color = "#F0A500") {
  
  if (is.character(edges)) {
    edges <- if (grepl("\\.tsv$", edges)) readr::read_tsv(edges, show_col_types = FALSE)
    else                         readr::read_csv(edges, show_col_types = FALSE)
  }
  
  wcol <- intersect(c("importance", "weight"), colnames(edges))[1]
  if (is.na(wcol)) stop("edges necesita una columna 'importance' o 'weight'")
  edges <- edges %>% dplyr::rename(w = dplyr::all_of(wcol))
  
  e <- edges %>%
    dplyr::filter(TF %in% tfs) %>%
    dplyr::group_by(TF) %>% dplyr::slice_max(w, n = topN, with_ties = FALSE) %>% dplyr::ungroup() %>%
    dplyr::select(TF, target, w)
  
  if (nrow(e) == 0) stop("Ningun edge tras filtrar por 'tfs' - revisa los nombres de TF")
  
  g <- igraph::graph_from_data_frame(e, directed = TRUE)
  
  # node role: TF hub, target shared by >=2 TFs, or single target
  indeg <- igraph::degree(g, mode = "in")
  igraph::V(g)$role <- ifelse(igraph::V(g)$name %in% tfs, "TF",
                              ifelse(indeg >= 2, "shared", "target"))
  
  ggraph::ggraph(g, layout = layout) +
    ggraph::geom_edge_link(ggplot2::aes(width = w), alpha = 0.3, colour = "grey60",
                           arrow = ggplot2::arrow(length = ggplot2::unit(2, "mm")),
                           end_cap = ggraph::circle(2, "mm")) +
    ggraph::scale_edge_width(range = c(0.2, 1.5), guide = "none") +
    ggraph::geom_node_point(ggplot2::aes(colour = role, size = role)) +
    ggplot2::scale_colour_manual(values = c(TF = tf_color, shared = shared_color, target = target_color),
                                 name = NULL) +
    ggplot2::scale_size_manual(values = c(TF = 5, shared = 3.5, target = 2), guide = "none") +
    ggraph::geom_node_text(ggplot2::aes(label = name), repel = TRUE, size = 3) +
    ggplot2::theme_void() +
    ggplot2::ggtitle(title)
}

# -----------------------------------------------------------------------------
# regulon_rss(): Regulon Specificity Score per cluster (Suo et al. 2018).
# RSS = 1 - Jensen-Shannon distance between the regulon's AUC distribution
# across cells and the cluster-membership distribution. High RSS = the regulon
# is specifically active in that cluster. Works directly on the AUC assay,
# no SCENIC package needed. Returns a matrix (regulons x clusters).
# -----------------------------------------------------------------------------
regulon_rss <- function(seu, clustering, assay = "AUC") {
  auc <- as.matrix(GetAssayData(seu, assay = assay, layer = "data"))   # regulons x cells
  auc <- auc[rowSums(auc) > 0, , drop = FALSE]                         # drop all-zero regulons
  ct  <- as.character(seu@meta.data[[clustering]])
  cts <- sort(unique(ct))
  
  P <- auc / rowSums(auc)                                              # each regulon -> prob dist
  
  js_dist <- function(p, q) {                                         # Jensen-Shannon distance
    m  <- 0.5 * (p + q)
    kl <- function(a, b) { i <- a > 0; sum(a[i] * log2(a[i] / b[i])) }
    sqrt(pmax(0, 0.5 * kl(p, m) + 0.5 * kl(q, m)))
  }
  
  rss <- sapply(cts, function(cc) {
    q <- as.numeric(ct == cc); q <- q / sum(q)                        # cluster membership dist
    apply(P, 1, function(p) 1 - js_dist(p, q))
  })
  rownames(rss) <- rownames(auc)
  rss                                                                  # regulons x clusters
}

# -----------------------------------------------------------------------------
# plot_rss(): ranking plot of RSS for one cluster (top regulons labelled).
#   rss      : matrix from regulon_rss()
#   celltype : column name (cluster) to plot
# -----------------------------------------------------------------------------
plot_rss <- function(rss, celltype, topN = 5, point_color = "firebrick") {
  d <- data.frame(regulon = rownames(rss), rss = rss[, celltype]) %>%
    dplyr::arrange(dplyr::desc(rss)) %>%
    dplyr::mutate(rank = dplyr::row_number())
  lab <- utils::head(d, topN)
  
  ggplot2::ggplot(d, ggplot2::aes(rank, rss)) +
    ggplot2::geom_point(colour = "grey65", size = 1) +
    ggplot2::geom_point(data = lab, colour = point_color, size = 2) +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = regulon), size = 3, max.overlaps = Inf) +
    ggplot2::labs(x = "Regulon rank", y = "RSS", title = celltype) +
    ggplot2::theme_bw()
}

# -----------------------------------------------------------------------------
# plot_tf_network(): core TF-TF regulatory network (targets that are also TFs).
#   edges   : path to adj.tsv / regulon_edges.csv, or a data.frame (TF, target, w).
#   tf_list : the TF universe used to decide which targets count as TFs.
#             Give a path to allTFs_mm.txt, a character vector, or leave NULL to
#             use the TFs that appear as regulators in `edges`.
#   tfs     : optional subset to focus on (keeps only edges touching them).
#   topN    : optional top targets per regulator (declutter).
# Node size = total degree; colour = out-degree (how many TFs it regulates).
# Returns a ggraph plot.
# -----------------------------------------------------------------------------
plot_tf_network <- function(edges, tf_list = NULL, tfs = NULL, topN = NULL,
                            layout = "fr", title = NULL) {
  
  if (is.character(edges)) {
    edges <- if (grepl("\\.tsv$", edges)) readr::read_tsv(edges, show_col_types = FALSE)
    else                         readr::read_csv(edges, show_col_types = FALSE)
  }
  wcol <- intersect(c("importance", "weight"), colnames(edges))[1]
  if (is.na(wcol)) stop("edges necesita una columna 'importance' o 'weight'")
  edges <- edges %>% dplyr::rename(w = dplyr::all_of(wcol))
  
  # TF universe
  if (is.null(tf_list)) {
    tfSet <- unique(edges$TF)
  } else if (length(tf_list) == 1 && file.exists(tf_list)) {
    tfSet <- readLines(tf_list)
  } else {
    tfSet <- tf_list
  }
  
  # keep only TF -> TF edges, drop self-loops
  e <- edges %>% dplyr::filter(TF %in% tfSet, target %in% tfSet, TF != target)
  
  if (!is.null(tfs))  e <- dplyr::filter(e, TF %in% tfs | target %in% tfs)   # focus subgraph
  if (!is.null(topN)) e <- e %>% dplyr::group_by(TF) %>%
    dplyr::slice_max(w, n = topN, with_ties = FALSE) %>% dplyr::ungroup()
  
  if (nrow(e) == 0) stop("Ningun edge TF->TF tras filtrar")
  
  g <- igraph::graph_from_data_frame(dplyr::select(e, TF, target, w), directed = TRUE)
  igraph::V(g)$deg    <- igraph::degree(g, mode = "all")
  igraph::V(g)$outdeg <- igraph::degree(g, mode = "out")   # regulators of many TFs = hubs
  
  ggraph::ggraph(g, layout = layout) +
    ggraph::geom_edge_fan(ggplot2::aes(width = w), alpha = 0.3, colour = "grey55",
                          arrow = ggplot2::arrow(length = ggplot2::unit(2, "mm")),
                          end_cap = ggraph::circle(3, "mm")) +
    ggraph::scale_edge_width(range = c(0.2, 1.5), guide = "none") +
    ggraph::geom_node_point(ggplot2::aes(size = deg, colour = outdeg)) +
    ggplot2::scale_size(range = c(2, 8), guide = "none") +
    viridis::scale_colour_viridis(option = "magma", name = "TFs\nregulated") +
    ggraph::geom_node_text(ggplot2::aes(label = name), repel = TRUE, size = 3) +
    ggplot2::theme_void() +
    ggplot2::ggtitle(title)
}

# -----------------------------------------------------------------------------
# pick_top_rss(): union of the top-n most specific regulons (by RSS) per cluster.
# -----------------------------------------------------------------------------
pick_top_rss <- function(rss, ntop = 5) {
  unique(unlist(lapply(colnames(rss), function(cc)
    names(sort(rss[, cc], decreasing = TRUE))[seq_len(min(ntop, nrow(rss)))])))
}

# -----------------------------------------------------------------------------
# rss_heatmap(): heatmap of the RSS matrix for a set of regulons (e.g. the top
# per cluster). RSS in [0,1] -> sequential palette, no scaling.
# -----------------------------------------------------------------------------
rss_heatmap <- function(rss, features = rownames(rss),
                        cluster_rows = TRUE, cluster_columns = TRUE,
                        col = circlize::colorRamp2(c(0, 0.5, 1), c("#F7F7F7", "#6BAED6", "#08306B")),
                        row_fontsize = 7) {
  feat <- intersect(features, rownames(rss))
  ComplexHeatmap::Heatmap(
    rss[feat, , drop = FALSE], col = col, name = "RSS",
    cluster_rows = cluster_rows, cluster_columns = cluster_columns,
    row_names_gp = grid::gpar(fontsize = row_fontsize))
}