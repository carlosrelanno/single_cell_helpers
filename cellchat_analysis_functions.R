# =============================================================================
# cellchat_helpers.R
# Helper functions for CellChat analyses (embryonic heart scRNA-seq)
#
# Usage in the Rmd:
#   source("/path/to/cellchat_helpers.R")
#
# Required packages (already loaded in the Rmd setup chunk):
#   CellChat, Seurat, tidyverse (dplyr, tidyr, purrr, stringr, ggplot2, tibble),
#   ComplexHeatmap, circlize, ggrepel, patchwork, openxlsx
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Small utilities
# -----------------------------------------------------------------------------

#' Create (if needed) and return an output directory.
#' cc_dir(outputPath, contrast)                          -> .../contrast
#' cc_dir(outputPath, contrast, "communication_by_pairs") -> .../contrast/communication_by_pairs
cc_dir <- function(...) {
  d <- file.path(...)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

#' Cell group levels of a CellChat object (single or merged).
cc_levels <- function(cellchat) {
  if (is.list(cellchat@idents)) levels(cellchat@idents$joint) else levels(cellchat@idents)
}

#' Translate cell-type names into the numeric indices CellChat expects.
#' Accepts names or numbers, so you can write cc_idx(cellchat, c("Endocardial", "Myocardial"))
#' instead of hard-coding c(1, 4), which silently changes meaning if the levels change.
cc_idx <- function(cellchat, groups) {
  if (is.null(groups)) return(NULL)
  if (is.numeric(groups)) return(groups)
  lv  <- cc_levels(cellchat)
  idx <- match(groups, lv)
  if (anyNA(idx)) {
    stop("Unknown cell groups: ", paste(groups[is.na(idx)], collapse = ", "),
         "\nAvailable: ", paste(lv, collapse = ", "))
  }
  idx
}

#' Remove the "C<number>_" prefix from cluster labels.
#' Unlike str_remove(x, "C[0-9]_"), this also works for C10_, C11_, ...
simplify_cluster_labels <- function(x) {
  stringr::str_remove(as.character(x), "^C[0-9]+_")
}

#' Replace Seurat feature names with gene symbols from a metadata table.
#' Warns if any feature has no match (otherwise they would silently become "NA", "NA.1", ...).
rename_features <- function(seurat, genes.meta,
                            from = "uniq_name", to = "mgi_symbol") {
  new <- genes.meta[[to]][match(rownames(seurat), genes.meta[[from]])]
  n.na <- sum(is.na(new) | new == "")
  if (n.na > 0) {
    warning(n.na, " features without a symbol; keeping their original name.")
    new[is.na(new) | new == ""] <- rownames(seurat)[is.na(new) | new == ""]
  }
  rownames(seurat) <- make.unique(new)
  seurat
}

#' Save a plot (ggplot, patchwork, ComplexHeatmap or a base-graphics function)
#' as PDF and/or PNG. `file.base` is the path without extension.
#' For base-graphics plots, pass a function: save_plot(function() netVisual_circle(...), ...)
save_plot <- function(p, file.base, width = 8, height = 8,
                      formats = c("pdf", "png"), res = 300, ...) {
  for (fmt in formats) {
    f <- paste0(file.base, ".", fmt)
    if (fmt == "pdf") {
      pdf(f, width = width, height = height)
    } else {
      png(f, width = width, height = height, units = "in", res = res)
    }
    tryCatch({
      if (is.function(p)) {
        p()
      } else if (inherits(p, c("Heatmap", "HeatmapList"))) {
        ComplexHeatmap::draw(p, ...)
      } else {
        print(p)
      }
    }, finally = dev.off())
  }
  invisible(file.base)
}


# -----------------------------------------------------------------------------
# 1. Running CellChat per sample (with cache)
# -----------------------------------------------------------------------------

#' Run the standard CellChat pipeline on one sample of a Seurat object.
#'
#' @param type,trim   Passed to computeCommunProb(). NOTE: truncatedMean with trim = 0
#'                    is the plain mean, much more permissive than triMean.
#' @param smooth      TRUE = "diffusion" version (smooths expression over a PPI network,
#'                    then raw.use = FALSE). Requires `ppi` (e.g. PPI.mouse).
#' @param min.cells   If not NULL, runs filterCommunication(min.cells = ...).
#' @param do.DE       FALSE = do not filter candidate genes by DE against the other groups
#'                    (CellChat v2). Use a different out.dir so it does not mix with the default caches.
#' @param file        .rds cache path. If it exists and overwrite = FALSE, it is loaded.
#'
#' The parameters used are stored in cc@options$run.params, so merge_contrast()
#' can warn if you try to compare objects computed in different ways.
run_cellchat_sample <- function(seurat, sample,
                                sample.col     = "Sample.simp",
                                group.by       = "res.Final.simple",
                                exclude.groups = "Multipot_progenitors",
                                db             = CellChatDB.mouse,
                                type           = "triMean",
                                trim           = 0.1,
                                smooth         = FALSE,
                                ppi            = NULL,
                                min.cells      = NULL,
                                do.DE          = TRUE,
                                file           = NULL,
                                overwrite      = FALSE) {
  
  if (!is.null(file) && file.exists(file) && !overwrite) {
    message(sample, ": loading from cache (", basename(file), ")")
    return(readRDS(file))
  }
  message(sample, ": processing")
  
  md   <- seurat@meta.data
  keep <- md[[sample.col]] == sample
  if (length(exclude.groups) > 0) {
    keep <- keep & !(md[[group.by]] %in% exclude.groups)
  }
  if (!any(keep)) stop("No cells for sample '", sample, "' in column ", sample.col)
  
  obj <- subset(seurat, cells = colnames(seurat)[keep])
  # Drop empty levels so CellChat does not create zero-cell groups
  obj@meta.data[[group.by]] <- droplevels(factor(obj@meta.data[[group.by]]))
  # CellChat v2 expects a "samples" column in meta; each object here is a single sample
  obj$samples <- factor(sample)
  
  cc <- createCellChat(object = obj, group.by = group.by, assay = "RNA")
  cc@DB <- db
  
  cc <- subsetData(cc)
  # do.DE = FALSE (CellChat v2): candidates = genes expressed in >= 10 cells, with no DE
  # against the other groups. Avoids interactions "disappearing" in one condition just
  # because they fell out of the DE filter; specificity is then left to the permutation.
  if (!do.DE && "do.DE" %in% names(formals(identifyOverExpressedGenes))) {
    cc <- identifyOverExpressedGenes(cc, do.DE = FALSE, min.cells = 10)
  } else {
    if (!do.DE) warning("This CellChat version does not have do.DE; using the standard DE.")
    cc <- identifyOverExpressedGenes(cc)
  }
  cc <- identifyOverExpressedInteractions(cc)
  
  raw.use <- TRUE
  if (smooth) {
    if (is.null(ppi)) stop("smooth = TRUE requires a PPI network (e.g. ppi = PPI.mouse)")
    # CellChat v2 renamed projectData() -> smoothData()
    if (exists("smoothData", envir = asNamespace("CellChat"), inherits = FALSE)) {
      cc <- CellChat::smoothData(cc, adj = ppi)
    } else {
      cc <- CellChat::projectData(cc, adjMatrix = ppi)
    }
    raw.use <- FALSE
  }
  
  cc <- computeCommunProb(cc, type = type, trim = trim, raw.use = raw.use)
  if (!is.null(min.cells)) cc <- filterCommunication(cc, min.cells = min.cells)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  
  cc@options$run.params <- list(
    sample = sample, group.by = group.by,
    exclude.groups = exclude.groups, type = type,
    trim = if (type == "truncatedMean") trim else NA,
    smooth = smooth, min.cells = min.cells, do.DE = do.DE
  )
  
  if (!is.null(file)) saveRDS(cc, file)
  cc
}


#' Run run_cellchat_sample() over several samples and return a named list.
#' Each sample is cached in <out.dir>/<sample>.cellchat.rds
run_cellchat_samples <- function(seurat, samples = NULL, out.dir,
                                 sample.col = "", ...) {
  if (is.null(samples)) samples <- unique(as.character(seurat@meta.data[[sample.col]]))
  dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
  chats <- lapply(samples, function(s) {
    run_cellchat_sample(seurat, s, sample.col = sample.col,
                        file = file.path(out.dir, paste0(s, ".cellchat.rds")), ...)
  })
  setNames(chats, samples)
}


# -----------------------------------------------------------------------------
# 2. Building comparisons (merge)
# -----------------------------------------------------------------------------

#' Warn if the objects were computed with different parameters.
check_run_params <- function(object.list) {
  params <- lapply(object.list, function(x) {
    p <- x@options$run.params
    if (is.null(p)) return(NULL)
    p$sample <- NULL
    p
  })
  if (any(vapply(params, is.null, logical(1)))) {
    message("Note: some objects have no run.params (computed outside run_cellchat_sample); ",
            "cannot verify they were run with the same method.")
    return(invisible(FALSE))
  }
  same <- all(vapply(params[-1], identical, logical(1), params[[1]]))
  if (!same) {
    fmt <- vapply(params, function(p) {
      vals <- vapply(p, function(v) if (is.null(v)) "NULL" else paste(v, collapse = "+"), character(1))
      paste(names(p), vals, sep = "=", collapse = ", ")
    }, character(1))
    warning("The objects to compare were computed with DIFFERENT parameters:\n",
            paste(names(fmt), fmt, sep = ": ", collapse = "\n"))
  }
  invisible(same)
}

#' Build object.list + merged cellchat for a comparison.
#'
#' @param chats   Named list of per-sample CellChat objects (from run_cellchat_samples).
#' @param groups  Named vector: names = labels for the plots, values = names in `chats`.
#'                e.g. c(Control = "Control1", Dll4floxTie2cre = "Dll4flox_Tie2cre")
#'                The FIRST one is the reference (for up/down).
#' @param file    .rds cache. Saves object.list AND cellchat together so they cannot get out of sync.
#'
#' @return list(object.list = ..., cellchat = ...)
merge_contrast <- function(chats, groups, file = NULL, overwrite = FALSE,
                           centrality = TRUE) {
  if (is.null(names(groups)) || any(names(groups) == "")) {
    stop("`groups` must be a named vector, e.g. c(Control = 'Control1', Mut = 'X')")
  }
  missing <- setdiff(groups, names(chats))
  if (length(missing) > 0) stop("Not found in `chats`: ", paste(missing, collapse = ", "))
  
  if (!is.null(file) && file.exists(file) && !overwrite) {
    cached <- readRDS(file)
    if (is.list(cached) && all(c("object.list", "cellchat") %in% names(cached))) {
      message("Loading comparison from cache (", basename(file), ")")
      return(cached)
    }
    message("The cache is in the old format (merged object only); rebuilding to keep it in sync with object.list.")
  }
  
  object.list <- setNames(chats[groups], names(groups))
  check_run_params(object.list)
  
  # Same cell groups in all objects (needed to compare)
  lv <- lapply(object.list, function(x) levels(x@idents))
  if (!all(vapply(lv[-1], identical, logical(1), lv[[1]]))) {
    all.lv <- unique(unlist(lv))
    message("Cell groups differ between objects; applying liftCellChat() with: ",
            paste(all.lv, collapse = ", "))
    object.list <- lapply(object.list, liftCellChat, group.new = all.lv)
  }
  
  if (centrality) object.list <- lapply(object.list, netAnalysis_computeCentrality)
  
  cellchat <- mergeCellChat(object.list, add.names = names(object.list))
  res <- list(object.list = object.list, cellchat = cellchat)
  
  if (!is.null(file)) saveRDS(res, file)
  res
}


# -----------------------------------------------------------------------------
# 3. Overview plots
# -----------------------------------------------------------------------------

#' Circle plots of number (count) or strength (weight) of interactions per object,
#' on a common scale.
plot_interaction_circles <- function(object.list, measure = c("count", "weight"),
                                     edge.width.max = 12, ncol = 2) {
  measure <- match.arg(measure)
  weight.max <- getMaxWeight(object.list, attribute = c("idents", measure))
  n  <- length(object.list)
  op <- par(mfrow = c(ceiling(n / ncol), min(n, ncol)), xpd = TRUE)
  on.exit(par(op))
  title <- if (measure == "count") "Number of interactions" else "Interaction strength"
  for (i in seq_len(n)) {
    netVisual_circle(object.list[[i]]@net[[measure]],
                     weight.scale   = TRUE,
                     label.edge     = FALSE,
                     edge.weight.max = weight.max[2],
                     edge.width.max = edge.width.max,
                     title.name     = paste0(title, " - ", names(object.list)[i]))
  }
  invisible(NULL)
}

#' Outgoing vs incoming strength scatter with both datasets overlaid and arrows
#' from the reference dataset (first in object.list) to the second.
#' Labels are placed on the `label.dataset` points.
plot_signaling_role_shift <- function(object.list, title = NULL, label.dataset = 1) {
  num.link <- sapply(object.list, function(x) {
    rowSums(x@net$count) + colSums(x@net$count) - diag(x@net$count)
  })
  weight.MinMax <- c(min(num.link), max(num.link))
  
  data <- purrr::imap_dfr(object.list, function(obj, nm) {
    g <- netAnalysis_signalingRole_scatter(obj, title = nm, weight.MinMax = weight.MinMax)
    g$data %>% dplyr::mutate(Sample = nm)
  }) %>%
    dplyr::mutate(Sample = factor(Sample, levels = names(object.list))) %>%
    dplyr::arrange(labels, Sample)   # geom_path follows row order: reference -> mutant
  
  lab.name <- names(object.list)[label.dataset]
  
  ggplot(data, aes(x, y, color = labels, shape = Sample, label = labels)) +
    geom_path(aes(group = labels), lty = 2, color = "grey34",
              arrow = arrow(type = "closed", length = unit(0.15, "cm"))) +
    geom_point(aes(size = Count)) +
    ggrepel::geom_text_repel(data = dplyr::filter(data, Sample == lab.name),
                             color = "black", show.legend = FALSE) +
    scale_shape_manual(values = c(16, 15, 17, 18)[seq_along(object.list)]) +
    scale_size_continuous(range = c(2, 6)) +
    labs(x = "Outgoing interaction strength", y = "Incoming interaction strength",
         color = "Cluster", title = title) +
    theme_classic()
}

#' netAnalysis_signalingChanges_scatter for every cell group. Returns a named list.
plot_signaling_changes <- function(cellchat, comparison = c(1, 2)) {
  types <- cc_levels(cellchat)
  lapply(types, function(x) {
    tryCatch(netAnalysis_signalingChanges_scatter(cellchat, idents.use = x,
                                                  comparison = comparison),
             error = function(e) { message(x, ": ", conditionMessage(e)); NULL })
  }) %>% setNames(types)
}

#' rankNet (stacked + unstacked) between the given groups, saved as PDF + PNG.
save_ranknet <- function(cellchat, groups, out.dir, prefix,
                         comparison = c(1, 2), width = 10, height = 13) {
  idx <- cc_idx(cellchat, groups)
  gg1 <- rankNet(cellchat, mode = "comparison", measure = "weight", comparison = comparison,
                 sources.use = idx, targets.use = idx, stacked = TRUE,  do.stat = TRUE)
  gg2 <- rankNet(cellchat, mode = "comparison", measure = "weight", comparison = comparison,
                 sources.use = idx, targets.use = idx, stacked = FALSE, do.stat = TRUE)
  p <- patchwork::wrap_plots(gg1, gg2)
  lv <- cc_levels(cellchat)
  save_plot(p, file.path(out.dir, paste(prefix, paste(lv[idx], collapse = "_"), "rankNet", sep = ".")),
            width = width, height = height)
  invisible(p)
}


# -----------------------------------------------------------------------------
# 4. Interaction heatmaps (L-R x cell pair x sample)
# -----------------------------------------------------------------------------

#' L-R interaction heatmap from a merged object.
#'
#' @param title        Plot title (before it used the global `contrast` variable).
#' @param comp         "all", "up" or "down". up = higher prob in comparison[2] than in comparison[1].
#' @param comparison   Indices (or names) of the datasets for up/down. Default c(1, 2).
#'                     IMPORTANT with >2 datasets: choose which ones you compare.
#' @param select.by    "interaction": keeps an L-R if it goes up/down in ANY cell pair
#'                                    (original behaviour; the same L-R can appear in UP and DOWN).
#'                     "pair": keeps only the specific (source, target, L-R) combinations
#'                             that actually go up/down.
#' @param datasets     Datasets to show as columns (default: all).
#' @param sources.use,targets.use  Names or indices of cell groups.
#' @param genes        Gene vector: keeps only interactions whose ligand and/or receptor
#'                     (complexes broken down into subunits) contain any of these genes.
#'                     Not case-sensitive.
#' @param genes.in     "any" (ligand or receptor), "ligand" or "receptor".
#' @param db           CellChat DB used to break complexes into subunits.
#' @param ...          Other arguments for subsetCommunication() (e.g. signaling, thresh).
#'
#' @return Heatmap object, or NULL if there are no interactions.
cellchat_heatmap <- function(cellchat,
                             title        = NULL,
                             comp         = c("all", "up", "down"),
                             comparison   = c(1, 2),
                             select.by    = c("interaction", "pair"),
                             remove.auto  = FALSE,
                             datasets     = NULL,
                             sources.use  = NULL,
                             targets.use  = NULL,
                             sample.colors = NULL,
                             genes        = NULL,
                             genes.in     = c("any", "ligand", "receptor"),
                             db           = CellChatDB.mouse,
                             ...) {
  comp      <- match.arg(comp)
  select.by <- match.arg(select.by)
  genes.in  <- match.arg(genes.in)
  
  ds.names <- names(cellchat@net)
  if (is.null(ds.names) || length(ds.names) < 2) {
    stop("cellchat_heatmap needs a merged object (mergeCellChat).")
  }
  if (is.null(datasets)) datasets <- ds.names
  if (is.numeric(comparison)) comparison <- ds.names[comparison]
  
  df.net <- subsetCommunication(cellchat,
                                sources.use = cc_idx(cellchat, sources.use),
                                targets.use = cc_idx(cellchat, targets.use),
                                ...)
  
  data <- purrr::map_dfr(datasets, function(s) {
    d <- df.net[[s]]
    if (is.null(d) || nrow(d) == 0) return(NULL)
    dplyr::mutate(d, sample = s)
  })
  
  plot.name <- if (is.null(title)) "" else title
  
  # --- Filter by gene list -------------------------------------------------
  if (!is.null(genes) && nrow(data) > 0) {
    keep <- filter_lr_by_genes(data$ligand, data$receptor, genes, genes.in, db)
    data <- data[keep, , drop = FALSE]
  }
  
  if (nrow(data) == 0) {
    message("[", plot.name, "] no interactions.")
    return(NULL)
  }
  
  data <- data %>%
    dplyr::mutate(types_sample = paste0(source, " -> ", target, " (", sample, ")"),
                  types        = paste(source, target, sep = "_"))
  
  # --- Up / down selection -------------------------------------------------
  if (comp != "all") {
    ref  <- comparison[1]
    test <- comparison[2]
    
    wide <- data %>%
      dplyr::filter(sample %in% c(ref, test)) %>%
      dplyr::select(source, target, interaction_name, sample, prob) %>%
      tidyr::pivot_wider(names_from = sample, values_from = prob, values_fill = 0)
    for (s in c(ref, test)) if (!s %in% names(wide)) wide[[s]] <- 0
    wide <- dplyr::mutate(wide, diff = .data[[test]] - .data[[ref]])
    
    wide <- if (comp == "up") dplyr::filter(wide, diff > 0) else dplyr::filter(wide, diff < 0)
    
    if (select.by == "interaction") {
      data <- dplyr::filter(data, interaction_name %in% unique(as.character(wide$interaction_name)))
    } else {
      data <- dplyr::semi_join(data, dplyr::select(wide, source, target, interaction_name),
                               by = c("source", "target", "interaction_name"))
    }
    plot.name <- paste0(plot.name, if (nchar(plot.name)) "\n" else "",
                        toupper(comp), " in ", test, " vs ", ref)
  }
  
  if (remove.auto) data <- dplyr::filter(data, source != target)
  
  if (nrow(data) == 0) {
    message("[", gsub("\n", " ", plot.name), "] no interactions after filtering.")
    return(NULL)
  }
  
  # --- Matrix ----------------------------------------------------------------
  mat <- data %>%
    dplyr::select(types_sample, interaction_name_2, prob) %>%
    tidyr::pivot_wider(values_from = prob, names_from = types_sample, values_fill = 0) %>%
    tibble::column_to_rownames("interaction_name_2") %>%
    as.matrix()
  
  colmeta <- data %>%
    dplyr::select(source, target, sample, types, types_sample) %>%
    dplyr::mutate(sample = factor(sample, levels = ds.names)) %>%
    unique() %>%
    dplyr::arrange(source, target, sample)
  
  rowmeta <- data %>%
    dplyr::select(interaction_name_2, pathway_name, annotation) %>%
    unique() %>%
    dplyr::arrange(pathway_name, annotation)
  
  mat <- mat[rowmeta$interaction_name_2, colmeta$types_sample, drop = FALSE]
  
  # Colour scale robust to constant matrices
  mx <- max(mat)
  mn <- mean(mat)
  col_fun <- if (mx <= 0) {
    circlize::colorRamp2(c(0, 1), c("gray", "red"))
  } else if (mn >= mx || mn <= 0) {
    circlize::colorRamp2(c(0, mx), c("gray", "red"))
  } else {
    circlize::colorRamp2(c(0, mn, mx), c("gray", "yellow", "red"))
  }
  
  row.ann <- ComplexHeatmap::rowAnnotation(
    `Interaction type` = rowmeta$annotation,
    col = list(`Interaction type` = c("Secreted Signaling"    = "#3CB371",
                                      "ECM-Receptor"          = "#C71585",
                                      "Cell-Cell Contact"     = "#7B68EE",
                                      "Non-protein Signaling" = "#191970"))
  )
  
  if (is.null(sample.colors)) {
    sample.colors <- c("black", "firebrick3", "dodgerblue3", "green4",
                       "darkorange2", "purple3", "goldenrod4", "deeppink3")
  }
  if (length(ds.names) > length(sample.colors)) {
    stop("More datasets (", length(ds.names), ") than colours in sample.colors.")
  }
  text_col <- sample.colors[as.integer(colmeta$sample)]
  
  ComplexHeatmap::Heatmap(
    mat,
    cluster_columns   = FALSE,
    cluster_rows      = FALSE,
    column_split      = colmeta$types,
    row_split         = rowmeta$pathway_name,
    row_title_rot     = 0,
    column_title      = plot.name,
    name              = "Interaction\nprobability",
    col               = col_fun,
    right_annotation  = row.ann,
    column_names_gp   = grid::gpar(col = text_col),
    column_names_rot  = 45
  )
}

#' Genes of a ligand/receptor (breaks complexes down into subunits using the DB).
lr_subunits <- function(x, db = CellChatDB.mouse) {
  cx <- db$complex
  if (!is.null(cx) && x %in% rownames(cx)) {
    g <- unlist(cx[x, , drop = TRUE])
    g <- g[!is.na(g) & g != ""]
    return(unname(as.character(g)))
  }
  x
}

#' Logical: does each (ligand, receptor) contain any of the genes? Complexes are broken
#' down into subunits with the DB. Not case-sensitive.
filter_lr_by_genes <- function(ligand, receptor, genes,
                               genes.in = c("any", "ligand", "receptor"),
                               db = CellChatDB.mouse) {
  genes.in <- match.arg(genes.in)
  g <- tolower(genes)
  hit <- function(x) {
    x <- as.character(x)
    u <- unique(x)
    res <- vapply(u, function(v) any(tolower(lr_subunits(v, db)) %in% g), logical(1))
    unname(res[x])
  }
  switch(genes.in,
         any      = hit(ligand) | hit(receptor),
         ligand   = hit(ligand),
         receptor = hit(receptor))
}

#' Save a cellchat_heatmap sized according to its content.
save_cellchat_heatmap <- function(ht, file,
                                  scale.int = 0.3, scale.type = 1,
                                  extra.width = 2, extra.height = 0,
                                  min.height = 4, min.width = 5,
                                  padding = grid::unit(c(3, 4, 1, 1), "cm")) {
  if (is.null(ht)) return(invisible(NULL))
  h <- max(scale.int * nrow(ht@matrix) + extra.height, min.height)
  w <- max(scale.type * ncol(ht@matrix) + extra.width, min.width)
  pdf(file, height = h, width = w)
  tryCatch(ComplexHeatmap::draw(ht, padding = padding), finally = dev.off())
  invisible(file)
}

#' all / UP / DOWN heatmaps for a set of cell groups.
#' Produces <prefix>.comms.pdf, <prefix>.UP.comms.pdf, <prefix>.DOWN.comms.pdf
#'
#' @param extra.height Named vector with the extra height per type.
heatmap_set <- function(cellchat, out.dir, prefix,
                        comps = c("all", "up", "down"),
                        title = prefix,
                        extra.width = 2,
                        extra.height = c(all = 0, up = 0, down = 0),
                        scale.int = 0.3, scale.type = 1,
                        ...) {
  suffix <- c(all = "", up = ".UP", down = ".DOWN")
  out <- lapply(comps, function(cp) {
    ht <- cellchat_heatmap(cellchat, title = title, comp = cp, ...)
    save_cellchat_heatmap(ht,
                          file.path(out.dir, paste0(prefix, suffix[[cp]], ".comms.pdf")),
                          scale.int = scale.int, scale.type = scale.type,
                          extra.width = extra.width, extra.height = extra.height[[cp]])
    ht
  })
  invisible(setNames(out, comps))
}

#' Heatmaps for every pair of cell groups (including each group with itself).
#' Each pair goes to <out.dir>/<A>--<B>/. A pair without interactions does not stop the loop.
pairwise_heatmaps <- function(cellchat, out.dir,
                              comps = c("all", "up", "down"),
                              groups = NULL,
                              title.prefix = NULL,
                              extra.width = 5.5,
                              extra.height = c(all = 0, up = 4, down = 4),
                              ...) {
  lv <- if (is.null(groups)) cc_levels(cellchat) else groups
  pairs <- rbind(cbind(lv, lv), if (length(lv) > 1) t(utils::combn(lv, 2)))
  pairs <- t(apply(pairs, 1, sort))
  pairs <- unique(pairs)
  
  for (i in seq_len(nrow(pairs))) {
    t1 <- pairs[i, 1]; t2 <- pairs[i, 2]
    comb <- paste(t1, t2, sep = "--")
    message(comb)
    d <- cc_dir(out.dir, comb)
    tryCatch(
      heatmap_set(cellchat, d, prefix = comb, comps = comps,
                  title = paste(c(title.prefix, comb), collapse = "\n"),
                  sources.use = unique(c(t1, t2)),
                  targets.use = unique(c(t1, t2)),
                  remove.auto = t1 != t2,
                  extra.width = extra.width, extra.height = extra.height, ...),
      error = function(e) message("  ", comb, " failed: ", conditionMessage(e))
    )
  }
  invisible(NULL)
}


# -----------------------------------------------------------------------------
# 5. Pathways
# -----------------------------------------------------------------------------

#' Circle plot of a pathway in each dataset, on a common scale.
#' Skips datasets where the pathway is not significant (instead of failing).
plot_pathway_circles <- function(object.list, pathway, layout = "circle",
                                 edge.width.max = 10, ncol = 2) {
  has <- vapply(object.list, function(x) pathway %in% x@netP$pathways, logical(1))
  if (!any(has)) {
    message(pathway, ": not significant in any dataset.")
    return(invisible(NULL))
  }
  if (!all(has)) message(pathway, ": absent in ", paste(names(object.list)[!has], collapse = ", "))
  
  weight.max <- getMaxWeight(object.list[has], slot.name = "netP", attribute = pathway)
  n  <- length(object.list)
  op <- par(mfrow = c(ceiling(n / ncol), min(n, ncol)), xpd = TRUE)
  on.exit(par(op))
  for (i in seq_len(n)) {
    if (!has[i]) { plot.new(); title(paste(pathway, names(object.list)[i], "(n.s.)")); next }
    netVisual_aggregate(object.list[[i]],
                        signaling       = pathway,
                        layout          = layout,
                        edge.weight.max = weight.max[1],
                        edge.width.max  = edge.width.max,
                        signaling.name  = paste(pathway, names(object.list)[i]))
  }
  invisible(NULL)
}

#' Violin plots of a pathway's genes split by condition.
plot_pathway_genes <- function(cellchat, pathway, enriched.only = FALSE, pt.size = 0.01) {
  plotGeneExpression(cellchat, signaling = pathway, split.by = "datasets",
                     colors.ggplot = TRUE, type = "violin",
                     pt.size = pt.size, enriched.only = enriched.only) +
    ggtitle(paste(pathway, "pathway genes by condition"))
}

#' Bubble plot restricted to the L-R pairs of one (or more) pathways.
pathway_bubble <- function(cellchat, pathway, sources.use, targets.use,
                           comparison = seq_along(cellchat@net),
                           db = CellChatDB.mouse, angle.x = 90) {
  pairs <- db$interaction %>%
    dplyr::filter(pathway_name %in% pathway) %>%
    dplyr::select(interaction_name)
  netVisual_bubble(cellchat, pairLR.use = pairs,
                   sources.use = cc_idx(cellchat, sources.use),
                   targets.use = cc_idx(cellchat, targets.use),
                   comparison  = comparison, angle.x = angle.x) +
    ggtitle(paste("Interactions from", paste(pathway, collapse = "/"), "pathway"))
}


# -----------------------------------------------------------------------------
# 6. Tables
# -----------------------------------------------------------------------------

#' Wide table of significant interactions: one row per (cell pair, L-R) with
#' slot.name = "net", or per (cell pair, pathway) with slot.name = "netP".
#' prob.<dataset> / pval.<dataset> for every dataset; prob missing -> 0
#' (= not significant in that dataset). Writes .xlsx or .tsv(.gz) according to `file`.
communication_table <- function(cellchat, file = NULL, slot.name = "net", ...) {
  df.net <- subsetCommunication(cellchat, slot.name = slot.name, ...)
  keys <- c("source", "target", "celltypes",
            if (slot.name == "net") c("interaction_name_2", "annotation"),
            "pathway_name")
  
  tabs <- lapply(names(df.net), function(x) {
    df.net[[x]] %>%
      dplyr::mutate(source = as.character(source), target = as.character(target),
                    celltypes = paste(source, target, sep = "_")) %>%
      dplyr::select(dplyr::all_of(keys), prob, pval) %>%
      dplyr::rename(!!paste0("prob.", x) := prob, !!paste0("pval.", x) := pval)
  })
  
  tab <- purrr::reduce(tabs, dplyr::full_join, by = keys) %>%
    dplyr::mutate(dplyr::across(dplyr::starts_with("prob."), ~ tidyr::replace_na(.x, 0))) %>%
    dplyr::arrange(dplyr::across(dplyr::any_of(c("celltypes", "pathway_name", "interaction_name_2"))))
  
  if (!is.null(file)) {
    if (grepl("\\.xlsx$", file)) openxlsx::write.xlsx(tab, file, overwrite = TRUE, firstRow = TRUE)
    else readr::write_tsv(tab, file)
  }
  tab
}

# -----------------------------------------------------------------------------
# 7. Interactive HTML of the differential communication
# -----------------------------------------------------------------------------

#' One self-contained HTML (no internet, no Rmd) with every contrast:
#'   - Δ matrix sender x receiver (strength / number), click a cell or a name to filter
#'   - pathways ranked by Σ Δ prob for the current selection, click to filter
#'   - L-R table (sortable, searchable, DEG filter, CSV download of what is shown)
#'
#' @param res   Named list (one element per contrast) of
#'              list(object.list = cmp$object.list,   # reference first
#'                   lr = <LR table with diff + ligand/receptor logFC>,
#'                   pathways = <pathway table with diff>,
#'                   up = net.up, down = net.down)
#' @param file  Output .html
diff_communication_html <- function(res, file, title = "CellChat · differential communication") {
  key <- function(d) paste(d$source, d$target, d$interaction_name_2, sep = "|")
  
  data <- lapply(res, function(x) {
    ol  <- x$object.list
    ref <- names(ol)[1]; pos <- names(ol)[2]
    mats <- function(m) {
      r <- ol[[ref]]@net[[m]]; p <- ol[[pos]]@net[[m]]
      list(ref = unname(r), pos = unname(p), diff = unname(p - r))
    }
    ren <- function(d) dplyr::rename(d, p_ref = !!paste0("prob.", ref), p_pos = !!paste0("prob.", pos),
                                     dplyr::any_of(setNames(paste0("pval.", c(ref, pos)), c("pv_ref", "pv_pos"))))
    k  <- key(x$lr)
    lr <- ren(x$lr) %>%
      dplyr::mutate(deg = ifelse(k %in% key(x$up), "up", ifelse(k %in% key(x$down), "down", ""))) %>%
      dplyr::select(source, target, interaction_name_2, pathway_name, annotation,
                    p_ref, p_pos, dplyr::any_of(c("pv_ref", "pv_pos")), diff,
                    dplyr::any_of(c("ligand.logFC", "ligand.pvalues", "receptor.logFC", "receptor.pvalues")), deg)
    pw <- ren(x$pathways) %>% dplyr::select(source, target, pathway_name, p_ref, p_pos, diff)
    list(ref = ref, pos = pos, levels = rownames(ol[[ref]]@net$count),
         count = mats("count"), weight = mats("weight"), lr = lr, pathways = pw)
  })
  
  json <- jsonlite::toJSON(data, dataframe = "columns", digits = I(4), na = "null", auto_unbox = TRUE)
  json <- paste(strsplit(json, "<", fixed = TRUE)[[1]], collapse = "\\u003c")   # safe inside <script>
  html <- strsplit(.cc_html_template, "__CC_DATA__", fixed = TRUE)[[1]]
  html <- paste0(html[1], json, html[2])
  html <- paste(strsplit(html, "__CC_TITLE__", fixed = TRUE)[[1]], collapse = title)
  writeLines(html, file, useBytes = TRUE)
  message("Written ", file, " (", round(file.size(file) / 1e6, 1), " MB)")
  invisible(file)
}

.cc_html_template <- r"---(<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__CC_TITLE__</title>
<style>
:root{--bg:#fafaf9;--panel:#fff;--ink:#1c1917;--muted:#78716c;--line:#e7e5e4;--hl:#f5f5f4;--neg:#3B4CC0;--pos:#B40426}
@media (prefers-color-scheme: dark){:root{--bg:#131313;--panel:#1c1c1c;--ink:#ececec;--muted:#9a9a9a;--line:#303030;--hl:#262626;--neg:#7f8cf0;--pos:#f0627a}}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:13px/1.45 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
header{padding:18px 24px 14px;border-bottom:1px solid var(--line);display:flex;flex-wrap:wrap;gap:12px 28px;align-items:flex-end;background:var(--panel)}
h1{font-size:17px;margin:0 0 2px;font-weight:600;letter-spacing:-.01em}
h2{font-size:13px;margin:0;font-weight:600}
.sub{color:var(--muted);font-size:12px}
.ctl{display:flex;flex-direction:column;gap:4px}
.ctl label{font-size:11px;color:var(--muted);text-transform:uppercase;letter-spacing:.04em}
.seg{display:inline-flex;border:1px solid var(--line);border-radius:6px;overflow:hidden}
.seg button{border:0;background:transparent;color:var(--ink);padding:6px 12px;font:inherit;cursor:pointer}
.seg button+button{border-left:1px solid var(--line)}
.seg button.on{background:var(--ink);color:var(--bg)}
main{padding:18px 24px 40px;display:grid;grid-template-columns:minmax(0,1.25fr) minmax(0,1fr);gap:18px}
@media (max-width:1000px){main{grid-template-columns:1fr}}
.card{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:14px 16px;min-width:0}
.card.full{grid-column:1/-1}
.cardh{display:flex;justify-content:space-between;align-items:baseline;gap:12px;margin-bottom:10px;flex-wrap:wrap}
.chips{display:flex;gap:6px;flex-wrap:wrap;align-items:center;min-height:24px}
.chip{background:var(--hl);border:1px solid var(--line);border-radius:12px;padding:2px 4px 2px 10px;font-size:12px;display:inline-flex;gap:4px;align-items:center}
.chip button{border:0;background:transparent;color:var(--muted);cursor:pointer;font-size:14px;line-height:1;padding:0 4px}
.scroll{overflow:auto}
table.mx{border-collapse:separate;border-spacing:2px;font-variant-numeric:tabular-nums}
.mx th{font-weight:500;font-size:12px;white-space:nowrap;cursor:pointer;color:var(--muted)}
.mx th.sel{color:var(--ink);font-weight:700}
.mx th.rh{text-align:right;padding-right:6px}
.mx th.ch{vertical-align:bottom;height:120px;padding:0}
.mx th.ch span{writing-mode:vertical-rl;transform:rotate(180deg);display:inline-block;padding:4px 0}
.mx th.corner{font-size:10px;text-align:right;vertical-align:bottom;cursor:default;padding:0 6px 6px 0}
.mx td{width:46px;min-width:46px;height:30px;text-align:center;font-size:11px;border-radius:3px;cursor:pointer;outline:2px solid transparent}
.mx td.c:hover{outline-color:var(--muted)}
.mx td.on{outline:2px solid var(--ink)}
.mx td.dim{opacity:.35}
.mx .tot{cursor:default;font-weight:600}
.mx th.tot{color:var(--muted);font-size:11px}
.legend{display:flex;align-items:center;gap:8px;margin-top:10px;font-size:11px;color:var(--muted)}
.legend .grad{height:10px;width:180px;border-radius:2px}
.pwr{display:grid;grid-template-columns:minmax(90px,150px) 1fr 64px;gap:8px;align-items:center;padding:3px 4px;border-radius:4px;cursor:pointer}
.pwr:hover{background:var(--hl)}
.pwr.on{background:var(--hl);outline:1px solid var(--ink)}
.pwn{white-space:nowrap;overflow:hidden;text-overflow:ellipsis;font-size:12px}
.bar{display:grid;grid-template-columns:1fr 1fr;height:12px}
.bar .n{display:flex;justify-content:flex-end;border-right:1px solid var(--line)}
.bar i{display:block;height:100%}
.bar .n i{background:var(--neg);border-radius:2px 0 0 2px}
.bar .p i{background:var(--pos);border-radius:0 2px 2px 0}
.pwv{text-align:right;font-variant-numeric:tabular-nums;font-size:12px}
.lnk{border:0;background:transparent;color:var(--muted);cursor:pointer;font:inherit;text-decoration:underline;padding:0}
.tools{display:flex;gap:10px;align-items:center;flex-wrap:wrap}
input[type=search],select{font:inherit;color:var(--ink);background:var(--panel);border:1px solid var(--line);border-radius:6px;padding:5px 8px}
input[type=search]{width:220px}
.btn{font:inherit;border:1px solid var(--line);background:var(--panel);color:var(--ink);border-radius:6px;padding:5px 10px;cursor:pointer}
table.lr{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}
.lr th{position:sticky;top:0;background:var(--panel);text-align:left;font-weight:600;font-size:11px;color:var(--muted);padding:6px 8px;border-bottom:1px solid var(--line);cursor:pointer;white-space:nowrap;user-select:none}
.lr th.num,.lr td.num{text-align:right}
.lr td{padding:5px 8px;border-bottom:1px solid var(--line);white-space:nowrap}
.lr tr:hover td{background:var(--hl)}
.lr td.d{font-weight:600}
.sig{font-weight:700}
.up{color:var(--pos)}.down{color:var(--neg)}
.badge{font-size:10px;font-weight:700;padding:1px 6px;border-radius:8px;border:1px solid currentColor}
.tblwrap{max-height:70vh;overflow:auto;border:1px solid var(--line);border-radius:6px}
.pager{display:flex;gap:10px;align-items:center;justify-content:flex-end;margin-top:8px;color:var(--muted);font-size:12px}
.empty{color:var(--muted);padding:20px;text-align:center}
.note{color:var(--muted);font-size:11px;margin-top:10px}
</style>
</head>
<body>
<header>
  <div><h1>__CC_TITLE__</h1><div class="sub" id="summary"></div></div>
  <div class="ctl"><label>Contrast</label><div class="seg" id="ctSeg"></div></div>
  <div class="ctl"><label>Measure</label><div class="seg" id="mSeg">
    <button data-m="weight">Strength</button><button data-m="count">Number of interactions</button></div></div>
</header>
<main>
  <section class="card">
    <div class="cardh"><h2 id="mxTitle"></h2><span class="sub">click a cell = that pair · click a name = whole sender / receiver</span></div>
    <div class="scroll" id="matrix"></div>
    <div class="legend" id="legend"></div>
  </section>
  <section class="card">
    <div class="cardh"><h2 id="pwTitle">Pathways</h2><span class="sub">Σ Δ prob · click to filter</span></div>
    <div id="pathways"></div>
  </section>
  <section class="card full">
    <div class="cardh">
      <div class="chips" id="chips"></div>
      <div class="tools">
        <input type="search" id="q" placeholder="Search ligand, receptor, pathway…">
        <select id="deg">
          <option value="all">All interactions</option>
          <option value="any">Ligand DEG only</option>
          <option value="up">DEG UP</option>
          <option value="down">DEG DOWN</option>
        </select>
        <button class="btn" id="csv">Download CSV</button>
      </div>
    </div>
    <div class="tblwrap" id="table"></div>
    <div class="pager" id="pager"></div>
    <div class="note" id="note"></div>
  </section>
</main>
<script type="application/json" id="cc-data">__CC_DATA__</script>
<script>
(function () {
  "use strict";
  var DATA = JSON.parse(document.getElementById("cc-data").textContent);
  var CTS = Object.keys(DATA);
  var PAGE = 100;

  function $(id) { return document.getElementById(id); }
  function esc(s) {
    return String(s == null ? "" : s).replace(/[&<>"]/g, function (c) {
      return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c];
    });
  }
  function toRows(cols) {
    var k = Object.keys(cols || {}), n = k.length ? cols[k[0]].length : 0, out = new Array(n);
    for (var i = 0; i < n; i++) { var r = {}; for (var j = 0; j < k.length; j++) r[k[j]] = cols[k[j]][i]; out[i] = r; }
    return out;
  }
  function num(x) { return typeof x === "number" && isFinite(x); }
  CTS.forEach(function (ct) {
    var d = DATA[ct];
    d.levels = [].concat(d.levels);
    d.lrRows = toRows(d.lr);
    d.pwRows = toRows(d.pathways);
    d.maxDiff = d.lrRows.reduce(function (m, r) { return num(r.diff) ? Math.max(m, Math.abs(r.diff)) : m; }, 0);
  });

  // ---- colours (diverging, same ends as the R plots) ----
  var dark = window.matchMedia && matchMedia("(prefers-color-scheme: dark)").matches;
  var NEG = [59, 76, 192], POS = [180, 4, 38], MID = dark ? [44, 44, 44] : [247, 247, 247];
  function frac(v, max) { return num(v) && max > 0 ? Math.max(-1, Math.min(1, v / max)) : 0; }
  function col(v, max) {
    var t = frac(v, max), a = t < 0 ? NEG : POS, f = Math.abs(t);
    return "rgb(" + MID.map(function (m, i) { return Math.round(m + (a[i] - m) * f); }).join(",") + ")";
  }
  function cellStyle(v, max) {
    return "background:" + col(v, max) + (Math.abs(frac(v, max)) > 0.55 ? ";color:#fff" : "");
  }

  // ---- formatting ----
  function fmtN(x, d) {
    if (!num(x)) return "";
    if (x === 0) return "0";
    return Math.abs(x) >= 1e-3 ? String(+x.toPrecision(d || 3)) : x.toExponential(1);
  }
  function fmtP(x) {
    if (!num(x)) return "";
    if (x === 0) return "0";
    return x < 1e-3 ? x.toExponential(1) : String(+x.toPrecision(2));
  }
  function signed(s, x) { return num(x) && x > 0 ? "+" + s : s; }
  function fmtCell(v) {
    if (!num(v)) return "";
    if (v === 0) return "·";
    return signed(S.m === "count" ? String(Math.round(v)) : fmtN(v, 2), v);
  }
  var ANN = { "Secreted Signaling": "Secreted", "Cell-Cell Contact": "Contact",
              "ECM-Receptor": "ECM", "Non-protein Signaling": "Non-protein" };

  // ---- state ----
  var S = { ct: CTS[0], m: "weight", s: null, t: null, pw: null, q: "", deg: "all",
            key: "absdiff", dir: -1, page: 0, pwAll: false };
  function D() { return DATA[S.ct]; }

  // ---- header ----
  $("ctSeg").innerHTML = CTS.map(function (ct) { return '<button data-ct="' + esc(ct) + '">' + esc(ct) + "</button>"; }).join("");
  function renderHeader() {
    var d = D();
    [].forEach.call(document.querySelectorAll("#ctSeg button"), function (b) { b.classList.toggle("on", b.dataset.ct === S.ct); });
    [].forEach.call(document.querySelectorAll("#mSeg button"), function (b) { b.classList.toggle("on", b.dataset.m === S.m); });
    var nR = 0, nP = 0, nU = 0, nD = 0;
    d.lrRows.forEach(function (r) { if (r.p_ref > 0) nR++; if (r.p_pos > 0) nP++; if (r.deg === "up") nU++; if (r.deg === "down") nD++; });
    $("summary").innerHTML = esc(d.pos) + " vs " + esc(d.ref) + " &nbsp;·&nbsp; significant L-R interactions: " +
      nR + " in " + esc(d.ref) + ", " + nP + " in " + esc(d.pos) +
      ' &nbsp;·&nbsp; Ligand DEG: <span class="up">' + nU + ' ↑</span> <span class="down">' + nD + " ↓</span>";
  }

  // ---- matrix ----
  function renderMatrix() {
    var d = D(), M = d[S.m], lv = d.levels, max = 0;
    M.diff.forEach(function (r) { r.forEach(function (v) { if (num(v)) max = Math.max(max, Math.abs(v)); }); });
    var rs = M.diff.map(function (r) { return r.reduce(function (a, b) { return a + (num(b) ? b : 0); }, 0); });
    var cs = lv.map(function (_, j) { return M.diff.reduce(function (a, r) { return a + (num(r[j]) ? r[j] : 0); }, 0); });
    var maxS = Math.max.apply(null, rs.concat(cs).map(Math.abs).concat([0]));

    var h = '<table class="mx"><thead><tr><th class="corner">sender ↓ · receiver →</th>';
    lv.forEach(function (l) { h += '<th class="ch' + (S.t === l ? " sel" : "") + '" data-t="' + esc(l) + '"><span>' + esc(l) + "</span></th>"; });
    h += '<th class="tot">Σ sent</th></tr></thead><tbody>';
    lv.forEach(function (s, i) {
      h += '<tr><th class="rh' + (S.s === s ? " sel" : "") + '" data-s="' + esc(s) + '">' + esc(s) + "</th>";
      lv.forEach(function (t, j) {
        var v = M.diff[i][j], on = S.s === s && S.t === t, dim = (S.s && S.s !== s) || (S.t && S.t !== t);
        var tip = s + " → " + t + "\n" + d.ref + ": " + fmtN(M.ref[i][j]) + "\n" + d.pos + ": " + fmtN(M.pos[i][j]) + "\nΔ: " + fmtN(v);
        h += '<td class="c' + (on ? " on" : "") + (dim ? " dim" : "") + '" style="' + cellStyle(v, max) +
             '" data-s="' + esc(s) + '" data-t="' + esc(t) + '" title="' + esc(tip) + '">' + fmtCell(v) + "</td>";
      });
      h += '<td class="tot" style="' + cellStyle(rs[i], maxS) + '" title="Total change in signalling sent by ' + esc(s) + '">' + fmtCell(rs[i]) + "</td></tr>";
    });
    h += '<tr><th class="tot rh">Σ received</th>';
    cs.forEach(function (v, j) { h += '<td class="tot" style="' + cellStyle(v, maxS) + '" title="Total change in signalling received by ' + esc(lv[j]) + '">' + fmtCell(v) + "</td>"; });
    h += "<td></td></tr></tbody></table>";
    $("matrix").innerHTML = h;
    $("mxTitle").textContent = (S.m === "weight" ? "Δ interaction strength" : "Δ number of interactions") + " (" + d.pos + " − " + d.ref + ")";
    var g = "linear-gradient(90deg," + col(-1, 1) + "," + col(0, 1) + "," + col(1, 1) + ")";
    $("legend").innerHTML = "<span>higher in " + esc(d.ref) + '</span><span class="grad" style="background:' + g + '"></span><span>higher in ' + esc(d.pos) +
      "</span><span>&nbsp;·&nbsp; scale ±" + fmtN(max, 2) + "</span>";
  }

  // ---- pathways ----
  function renderPathways() {
    var d = D(), agg = {}, list = [];
    d.pwRows.forEach(function (r) {
      if ((S.s && r.source !== S.s) || (S.t && r.target !== S.t)) return;
      var a = agg[r.pathway_name];
      if (!a) { a = agg[r.pathway_name] = { pw: r.pathway_name, ref: 0, pos: 0, diff: 0 }; list.push(a); }
      a.ref += num(r.p_ref) ? r.p_ref : 0; a.pos += num(r.p_pos) ? r.p_pos : 0; a.diff += num(r.diff) ? r.diff : 0;
    });
    list.sort(function (a, b) { return Math.abs(b.diff) - Math.abs(a.diff); });
    var total = list.length, shown = S.pwAll ? list : list.slice(0, 25);
    if (S.pw && shown.indexOf(agg[S.pw]) < 0 && agg[S.pw]) shown = shown.concat([agg[S.pw]]);
    var max = Math.max.apply(null, shown.map(function (a) { return Math.abs(a.diff); }).concat([0]));
    $("pwTitle").textContent = "Pathways" + (S.s || S.t ? " · " + (S.s || "all") + " → " + (S.t || "all") : "");
    if (!total) { $("pathways").innerHTML = '<div class="empty">No significant pathways for this selection</div>'; return; }
    var h = "";
    shown.forEach(function (a) {
      var w = max > 0 ? Math.abs(a.diff) / max * 100 : 0;
      var tip = a.pw + "\n" + d.ref + ": " + fmtN(a.ref) + "\n" + d.pos + ": " + fmtN(a.pos) + "\nΔ: " + fmtN(a.diff);
      h += '<div class="pwr' + (S.pw === a.pw ? " on" : "") + '" data-pw="' + esc(a.pw) + '" title="' + esc(tip) + '">' +
           '<span class="pwn">' + esc(a.pw) + '</span><span class="bar"><span class="n">' + (a.diff < 0 ? '<i style="width:' + w + '%"></i>' : "") +
           '</span><span class="p">' + (a.diff > 0 ? '<i style="width:' + w + '%"></i>' : "") + "</span></span>" +
           '<span class="pwv ' + (a.diff > 0 ? "up" : a.diff < 0 ? "down" : "") + '">' + signed(fmtN(a.diff, 2), a.diff) + "</span></div>";
    });
    if (total > 25) h += '<div style="margin-top:8px"><button class="lnk" id="pwMore">' + (S.pwAll ? "show top 25 only" : "show all " + total) + "</button></div>";
    $("pathways").innerHTML = h;
  }

  // ---- table ----
  function cols() {
    var d = D();
    return [
      { k: "source", l: "Sender" }, { k: "target", l: "Receiver" },
      { k: "interaction_name_2", l: "Ligand – receptor" }, { k: "pathway_name", l: "Pathway" },
      { k: "annotation", l: "Type" },
      { k: "p_ref", l: "prob " + d.ref, n: 1 }, { k: "p_pos", l: "prob " + d.pos, n: 1 },
      { k: "diff", l: "Δ prob", n: 1 },
      { k: "ligand.logFC", l: "logFC lig.", n: 1 }, { k: "ligand.pvalues", l: "p lig.", n: 1 },
      { k: "receptor.logFC", l: "logFC rec.", n: 1 }, { k: "receptor.pvalues", l: "p rec.", n: 1 },
      { k: "deg", l: "DEG" }
    ];
  }
  function filtered() {
    var d = D(), q = S.q.trim().toLowerCase();
    var rows = d.lrRows.filter(function (r) {
      if (S.s && r.source !== S.s) return false;
      if (S.t && r.target !== S.t) return false;
      if (S.pw && r.pathway_name !== S.pw) return false;
      if (S.deg === "any" && !r.deg) return false;
      if ((S.deg === "up" || S.deg === "down") && r.deg !== S.deg) return false;
      if (q && (r.interaction_name_2 + " " + r.pathway_name + " " + r.source + " " + r.target).toLowerCase().indexOf(q) < 0) return false;
      return true;
    });
    var k = S.key, dir = S.dir;
    rows.sort(function (a, b) {
      var x = k === "absdiff" ? Math.abs(a.diff) : a[k], y = k === "absdiff" ? Math.abs(b.diff) : b[k];
      var nx = x == null || x === "" || (typeof x === "number" && !isFinite(x));
      var ny = y == null || y === "" || (typeof y === "number" && !isFinite(y));
      if (nx && ny) return 0; if (nx) return 1; if (ny) return -1;   // empty values always last
      return (typeof x === "number" ? x - y : String(x).localeCompare(String(y))) * dir;
    });
    return rows;
  }
  function fcCell(fc, p) {
    if (!num(fc)) return '<td class="num"></td>';
    var cls = num(p) && p < 0.05 ? " sig " + (fc > 0 ? "up" : "down") : "";
    return '<td class="num' + cls + '">' + signed(fmtN(fc, 2), fc) + "</td>";
  }
  function renderTable() {
    var d = D(), C = cols(), rows = filtered(), n = rows.length;
    var pages = Math.max(1, Math.ceil(n / PAGE));
    if (S.page >= pages) S.page = pages - 1;
    var slice = rows.slice(S.page * PAGE, (S.page + 1) * PAGE);
    var h = '<table class="lr"><thead><tr>';
    C.forEach(function (c) {
      var on = S.key === c.k || (S.key === "absdiff" && c.k === "diff");
      var arrow = on ? (S.key === "absdiff" ? " |↓|" : S.dir < 0 ? " ↓" : " ↑") : "";
      h += '<th data-k="' + c.k + '"' + (c.n ? ' class="num"' : "") + ">" + esc(c.l) + arrow + "</th>";
    });
    h += "</tr></thead><tbody>";
    if (!n) h += '<tr><td colspan="' + C.length + '" class="empty">No interactions match these filters</td></tr>';
    slice.forEach(function (r) {
      h += "<tr><td>" + esc(r.source) + "</td><td>" + esc(r.target) + "</td><td>" + esc(r.interaction_name_2) + "</td><td>" +
           esc(r.pathway_name) + "</td><td>" + esc(ANN[r.annotation] || r.annotation) + "</td>" +
           '<td class="num" title="p = ' + fmtP(r.pv_ref) + '">' + fmtN(r.p_ref) + "</td>" +
           '<td class="num" title="p = ' + fmtP(r.pv_pos) + '">' + fmtN(r.p_pos) + "</td>" +
           '<td class="num d" style="' + cellStyle(r.diff, d.maxDiff) + '">' + signed(fmtN(r.diff), r.diff) + "</td>" +
           fcCell(r["ligand.logFC"], r["ligand.pvalues"]) + '<td class="num">' + fmtP(r["ligand.pvalues"]) + "</td>" +
           fcCell(r["receptor.logFC"], r["receptor.pvalues"]) + '<td class="num">' + fmtP(r["receptor.pvalues"]) + "</td>" +
           "<td>" + (r.deg === "up" ? '<span class="badge up">▲ UP</span>' : r.deg === "down" ? '<span class="badge down">▼ DOWN</span>' : "") + "</td></tr>";
    });
    h += "</tbody></table>";
    $("table").innerHTML = h;
    $("pager").innerHTML = n + " interactions" + (pages > 1 ?
      ' &nbsp;<button class="btn" data-pg="-1"' + (S.page === 0 ? " disabled" : "") + ">‹</button> " + (S.page + 1) + " / " + pages +
      ' <button class="btn" data-pg="1"' + (S.page === pages - 1 ? " disabled" : "") + ">›</button>" : "");
    $("note").textContent = "prob = 0: not significant in that condition (hover over a value to see its p-value). logFC: " +
      d.pos + " vs " + d.ref + "; ligand in the sender, receptor in the receiver; bold and coloured if p < 0.05. DEG = ligand significantly " +
      "higher (UP) or lower (DOWN) in " + d.pos + ".";
    var ch = [];
    if (S.s) ch.push(["s", "Sender: " + S.s]);
    if (S.t) ch.push(["t", "Receiver: " + S.t]);
    if (S.pw) ch.push(["pw", "Pathway: " + S.pw]);
    $("chips").innerHTML = ch.length ? ch.map(function (c) { return '<span class="chip">' + esc(c[1]) + '<button data-clear="' + c[0] + '" title="Remove">×</button></span>'; }).join("") +
      (ch.length > 1 ? ' <button class="lnk" data-clear="all">clear all</button>' : "") : '<span class="sub">All cell-type pairs</span>';
  }

  function render() { renderHeader(); renderMatrix(); renderPathways(); renderTable(); }

  // ---- events ----
  document.addEventListener("click", function (e) {
    var el = e.target.closest("[data-ct],[data-m],[data-s],[data-t],[data-pw],[data-k],[data-pg],[data-clear],#pwMore,#csv");
    if (!el) return;
    var ds = el.dataset;
    if (ds.ct) { S.ct = ds.ct; S.s = S.t = S.pw = null; S.page = 0; }
    else if (ds.m) { S.m = ds.m; }
    else if (el.tagName === "TD" && ds.s && ds.t) {
      if (S.s === ds.s && S.t === ds.t) S.s = S.t = null; else { S.s = ds.s; S.t = ds.t; }
      S.page = 0;
    }
    else if (el.tagName === "TH" && ds.s) { S.s = S.s === ds.s && !S.t ? null : ds.s; S.t = null; S.page = 0; }
    else if (el.tagName === "TH" && ds.t) { S.t = S.t === ds.t && !S.s ? null : ds.t; S.s = null; S.page = 0; }
    else if (ds.pw) { S.pw = S.pw === ds.pw ? null : ds.pw; S.page = 0; }
    else if (ds.k) {
      var k = ds.k;
      if (k === "diff" && S.key === "absdiff") { S.key = "diff"; S.dir = -1; }
      else if (S.key === k) S.dir = -S.dir;
      else { S.key = k; S.dir = /logFC|diff|p_ref|p_pos/.test(k) ? -1 : 1; }
      S.page = 0;
    }
    else if (ds.pg) { S.page += +ds.pg; }
    else if (ds.clear) { if (ds.clear === "all") S.s = S.t = S.pw = null; else S[ds.clear] = null; S.page = 0; }
    else if (el.id === "pwMore") { S.pwAll = !S.pwAll; }
    else if (el.id === "csv") { downloadCSV(); return; }
    else return;
    render();
  });
  $("q").addEventListener("input", function (e) { S.q = e.target.value; S.page = 0; renderTable(); });
  $("deg").addEventListener("change", function (e) { S.deg = e.target.value; S.page = 0; renderTable(); });

  function downloadCSV() {
    var d = D(), rows = filtered();
    var keys = ["source", "target", "interaction_name_2", "pathway_name", "annotation", "p_ref", "pv_ref", "p_pos", "pv_pos", "diff",
                "ligand.logFC", "ligand.pvalues", "receptor.logFC", "receptor.pvalues", "deg"];
    var head = keys.map(function (k) {
      return { p_ref: "prob." + d.ref, pv_ref: "pval." + d.ref, p_pos: "prob." + d.pos, pv_pos: "pval." + d.pos }[k] || k;
    });
    var q = function (v) { v = v == null ? "" : String(v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
    var csv = [head.join(",")].concat(rows.map(function (r) { return keys.map(function (k) { return q(r[k]); }).join(","); })).join("\n");
    var name = [S.ct, S.s, S.t, S.pw].filter(Boolean).join("_").replace(/[^\w.-]+/g, "-") + ".csv";
    var a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([csv], { type: "text/csv" }));
    a.download = name;
    document.body.appendChild(a); a.click(); a.remove();
  }

  render();
})();
</script>
</body>
</html>
)---"