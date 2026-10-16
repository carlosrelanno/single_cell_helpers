# =============================================================================
# trajectory_analysis_functions.R
# Common steps of the slingshot / tradeSeq trajectory analysis.
#
#   tra   <- run_slingshot(seu, start.clus = "C4", outputPath, cellset)
#   plot_trajectories(seu, tra, color.list)                 # + facet_grid("Genotype")
#   plot_pseudotime(seu, tra, y = "Condition")                              # jitter, coloured by pseudotime
#   plot_pseudotime(seu, tra, color.by = "annotation", color.list = color.list)
#   plot_pseudotime(seu, tra, y = "Genotype", type = "density")
#
#   sce          <- fit_gam(seu, tra, start.clus = "C4", outputPath, cellset)
#   pseudo_assoc <- pseudotime_assoc(sce)
#   gene_exp_pseudotime(seu, tra, "Hey2")
#   lapply(names(pseudo_assoc), function(l) pseudo_heatmap(seu, tra, pseudo_assoc, l, color.list, n.genes = 50))
#
# Cached files keep the names the notebook already used:
#   <outputPath>/<cellset>.start.<start.clus>.slingshot.rds
#   <outputPath>/<cellset>.start.<start.clus>.GAM.model.rds
#
# Required packages (load in the notebook):
#   Seurat, slingshot, tradeSeq, dplyr, tidyr, tibble, ggplot2, ggrepel,
#   patchwork, ComplexHeatmap, circlize, Matrix
# =============================================================================

# internal: one layer of an assay as a single matrix (joins split layers, e.g.
# after splitting by sample for integration)
.traj_layer <- function(seu, assay, layer) {
  a <- seu[[assay]]
  if (inherits(a, "Assay5")) a <- SeuratObject::JoinLayers(a)
  SeuratObject::GetAssayData(a, layer = layer)
}

# internal: named colours for the levels present in a metadata column
.traj_colors <- function(seu, group.by, color.list) {
  lv <- levels(factor(seu@meta.data[[group.by]]))
  setNames(color.list[seq_along(lv)], lv)
}

# internal: cell embedding (x, y) + slingshot curves embedded in that reduction
.sling_curves <- function(seu, tra, reduction) {
  emb  <- Embeddings(seu, reduction)[rownames(slingshot::slingPseudotime(tra)), 1:2]
  axes <- colnames(emb)
  colnames(emb) <- c("x", "y")
  curves <- slingshot::embedCurves(tra, newDimRed = emb, approx_points = 300) %>%
    slingshot::slingCurves(as.df = TRUE) %>%
    mutate(Trajectory = paste0("T", Lineage)) %>%
    arrange(Trajectory, Order)
  list(emb = as.data.frame(emb), curves = curves, axes = axes)
}

# -----------------------------------------------------------------------------
# run_slingshot(): slingshot on a dimensional reduction of the Seurat object,
# starting at start.clus. Caches the result (rds). Returns the slingshot object.
#   reduction / dims : e.g. "pca", 1:7  or  "integrated.rpca", 1:10
# -----------------------------------------------------------------------------
run_slingshot <- function(seu,
                          start.clus,
                          outputPath,
                          cellset,
                          clustering = "res.Final",
                          reduction  = "pca",
                          dims       = 1:7,
                          force      = FALSE) {

  outRds <- file.path(outputPath, paste0(cellset, ".start.", start.clus, ".slingshot.rds"))
  if (file.exists(outRds) && !force) {
    message("reading slingshot from ", outRds)
    return(readRDS(outRds))
  }

  message("Slingshot: ", cellset, " / start ", start.clus)
  tra <- slingshot::slingshot(data          = Embeddings(seu, reduction)[, dims],
                              clusterLabels = as.character(seu@meta.data[[clustering]]),
                              start.clus    = start.clus)
  saveRDS(tra, outRds)
  tra
}

# -----------------------------------------------------------------------------
# fit_gam(): tradeSeq fitGAM on the raw counts of the variable features, along
# the trajectories of `tra`. Caches the result (rds). Returns the fitted sce.
#   ... : passed to tradeSeq::fitGAM (e.g. nknots)
# -----------------------------------------------------------------------------
fit_gam <- function(seu,
                    tra,
                    start.clus,
                    outputPath,
                    cellset,
                    assay = "RNA",
                    force = FALSE,
                    ...) {

  outRds <- file.path(outputPath, paste0(cellset, ".start.", start.clus, ".GAM.model.rds"))
  if (file.exists(outRds) && !force) {
    message("reading GAM model from ", outRds)
    return(readRDS(outRds))
  }

  message("fitGAM: ", cellset, " / start ", start.clus)
  cells  <- rownames(slingshot::slingPseudotime(tra))
  counts <- as.matrix(.traj_layer(seu, assay, "counts")[VariableFeatures(seu[[assay]]), cells])
  sce <- tradeSeq::fitGAM(counts = counts, sds = tra, ...)
  saveRDS(sce, outRds)
  sce
}

# -----------------------------------------------------------------------------
# pseudotime_assoc(): genes associated with pseudotime in each lineage
# (tradeSeq associationTest). Returns a named list (Lineage1, Lineage2, ...) of
# tibbles with feature_id, waldStat, df, pvalue, fdr; only genes with fdr < `fdr`,
# sorted by pvalue.
# -----------------------------------------------------------------------------
pseudotime_assoc <- function(sce, fdr = 0.05) {
  at <- tradeSeq::associationTest(sce, lineages = TRUE)
  n  <- sub("pvalue_", "", grep("^pvalue_\\d+$", colnames(at), value = TRUE))

  lapply(setNames(n, paste0("Lineage", n)), function(i) {
    at %>%
      dplyr::select(ends_with(paste0("_", i))) %>%
      rename_with(~ sub(paste0("_", i, "$"), "", .x)) %>%
      rownames_to_column("feature_id") %>%
      as_tibble() %>%
      filter(!is.na(pvalue)) %>%
      mutate(fdr = p.adjust(pvalue, method = "fdr")) %>%
      filter(.data$fdr < .env$fdr) %>%
      arrange(pvalue)
  })
}

# -----------------------------------------------------------------------------
# plot_trajectories(): cells in a 2D reduction coloured by a metadata column,
# with the slingshot curves (arrows) and a label at the end of each trajectory.
# All the cell metadata is kept in the plot data, so it can be faceted:
#   plot_trajectories(seu, tra, color.list) + facet_grid("Genotype")
# -----------------------------------------------------------------------------
plot_trajectories <- function(seu,
                              tra,
                              color.list,
                              group.by  = "annotation",
                              reduction = "umap",
                              title     = NULL) {

  cv   <- .sling_curves(seu, tra, reduction)
  d    <- cbind(cv$emb, seu@meta.data[rownames(cv$emb), , drop = FALSE])
  ends <- cv$curves %>% group_by(Trajectory) %>% slice_max(Order, n = 1, with_ties = FALSE) %>% ungroup()

  ggplot(d, aes(x, y)) +
    geom_point(aes(color = .data[[group.by]])) +
    # line (legend) + arrow
    geom_path(data = cv$curves, aes(group = Trajectory, lty = Trajectory),
              linewidth = 1, color = "black") +
    geom_path(data = cv$curves, aes(group = Trajectory, lty = Trajectory),
              arrow = arrow(length = unit(0.2, "cm")),
              linewidth = 1, color = "black", show.legend = FALSE) +
    ggrepel::geom_label_repel(data = ends, aes(label = Trajectory), color = "black") +
    scale_color_manual(values = .traj_colors(seu, group.by, color.list)) +
    labs(x = cv$axes[1], y = cv$axes[2], color = group.by, title = title) +
    theme_bw()
}

# -----------------------------------------------------------------------------
# plot_pseudotime(): distribution of the cells along pseudotime, one panel per
# trajectory.
#   type = "jitter"  -> pseudotime (x) vs metadata column `y`; points coloured
#                       by `color.by` (metadata column) or, if NULL, by pseudotime
#   type = "density" -> density of pseudotime, filled by `y`
#   color.list : optional colours for the discrete colour / fill
# -----------------------------------------------------------------------------
plot_pseudotime <- function(seu,
                            tra,
                            y          = "Sample.simp",
                            color.by   = NULL,
                            type       = c("jitter", "density"),
                            color.list = NULL) {

  type <- match.arg(type)
  pt <- slingshot::slingPseudotime(tra)
  d  <- cbind(seu@meta.data[rownames(pt), , drop = FALSE], pt) %>%
    pivot_longer(all_of(colnames(pt)), names_to = "Trajectory", values_to = "Pseudotime") %>%
    filter(!is.na(Pseudotime))

  if (type == "density") {
    p <- ggplot(d, aes(Pseudotime, fill = .data[[y]])) +
      geom_density(alpha = 0.5)
    if (!is.null(color.list)) p <- p + scale_fill_manual(values = color.list)
  } else if (is.null(color.by)) {
    p <- ggplot(d, aes(Pseudotime, .data[[y]], color = Pseudotime)) +
      geom_jitter() +
      scale_color_viridis_c() +
      ylab(NULL) +
      theme(legend.position = "none")
  } else {
    p <- ggplot(d, aes(Pseudotime, .data[[y]], color = .data[[color.by]])) +
      geom_jitter() +
      ylab(NULL)
    if (!is.null(color.list)) p <- p + scale_color_manual(values = color.list)
  }

  p + facet_grid(rows = vars(Trajectory))
}

# -----------------------------------------------------------------------------
# gene_exp_pseudotime(): for one gene, left: cells in the 2D reduction coloured
# by expression, with the trajectories; right: expression along pseudotime with
# a GAM smooth per trajectory. Returns a patchwork.
# -----------------------------------------------------------------------------
gene_exp_pseudotime <- function(seu,
                                tra,
                                gene,
                                reduction = "umap",
                                assay     = "RNA") {

  cv <- .sling_curves(seu, tra, reduction)
  pt <- slingshot::slingPseudotime(tra)
  d  <- cbind(cv$emb, exp = .traj_layer(seu, assay, "data")[gene, rownames(cv$emb)])

  plUmap <- ggplot(d, aes(x, y)) +
    geom_point(aes(color = exp)) +
    scale_color_gradientn(colors = c("#104E8B", "#FFFF00", "firebrick4")) +
    geom_path(data = cv$curves, aes(group = Trajectory, lty = Trajectory),
              arrow = arrow(length = unit(0.2, "cm")),
              linewidth = 1, color = "black", show.legend = FALSE) +
    labs(x = cv$axes[1], y = cv$axes[2], color = "Norm\ncounts")

  plPseudo <- cbind(d, pt[rownames(d), , drop = FALSE]) %>%
    pivot_longer(all_of(colnames(pt)), names_to = "Trajectory", values_to = "Pseudotime") %>%
    filter(!is.na(Pseudotime)) %>%
    mutate(Trajectory = sub("Lineage", "T", Trajectory)) %>%
    ggplot(aes(Pseudotime, exp, color = Trajectory, lty = Trajectory)) +
    geom_point(alpha = 0.5, show.legend = FALSE) +
    geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), linewidth = 1.2, color = "black") +
    ylab("Norm counts")

  plUmap + plPseudo +
    patchwork::plot_annotation(title = gene,
                               theme = theme(plot.title = element_text(hjust = 0.5, face = "bold")))
}

# -----------------------------------------------------------------------------
# pseudo_heatmap(): heatmap of the top `n.genes` pseudotime-associated genes of
# one lineage (lowest fdr in pseudo_assoc). Cells are grouped in `n.bins`
# pseudotime bins (columns, ordered by pseudotime); values are the mean
# log-normalised expression per bin, z-scored per gene. Top annotation: mean
# pseudotime of the bin and its most frequent `group.by` cluster.
# Returns the Heatmap object.
# -----------------------------------------------------------------------------
pseudo_heatmap <- function(seu,
                           tra,
                           pseudo_assoc,
                           lineage,
                           color.list,
                           group.by = "annotation",
                           n.bins   = 40,
                           n.genes  = 30,
                           assay    = "RNA") {

  genes <- pseudo_assoc[[lineage]] %>%
    slice_min(fdr, n = n.genes, with_ties = FALSE) %>%
    pull(feature_id)

  pt  <- slingshot::slingPseudotime(tra)[, lineage]
  pt  <- pt[!is.na(pt)]
  bin <- droplevels(cut(pt, breaks = n.bins))          # empty bins are dropped

  # genes x bins: mean expression per bin, z-scored per gene
  expr <- .traj_layer(seu, assay, "data")[genes, names(pt), drop = FALSE]
  mat  <- do.call(cbind, lapply(split(names(pt), bin),
                                function(cells) Matrix::rowMeans(expr[, cells, drop = FALSE])))
  mat  <- mat[apply(mat, 1, sd) > 0, , drop = FALSE]   # drop flat genes (scale -> NaN)
  mat  <- t(scale(t(mat)))

  binPt  <- as.numeric(tapply(pt, bin, mean))
  maxCl  <- as.character(tapply(as.character(seu@meta.data[names(pt), group.by]), bin,
                                function(x) names(which.max(table(x)))))

  ha <- ComplexHeatmap::HeatmapAnnotation(
    Pseudotime    = binPt,
    `Max cluster` = maxCl,
    col = list(Pseudotime    = circlize::colorRamp2(range(binPt), c("white", "slateblue4")),
               `Max cluster` = .traj_colors(seu, group.by, color.list)))

  ComplexHeatmap::Heatmap(mat,
                          name = "Scaled gene\nexpression",
                          cluster_columns = FALSE,
                          show_row_dend = FALSE,
                          show_column_names = FALSE,
                          column_title = lineage,
                          top_annotation = ha)
}
