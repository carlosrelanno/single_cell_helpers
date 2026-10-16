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
#'   - "Compare contrasts" view (with >= 2 contrasts): Δ of A and B side by side in the
#'     matrix and pathways, scatter Δ_A vs Δ_B per L-R, and a merged table classifying
#'     each interaction as up/down in both, opposite, or only in one contrast
#'   - Cell-type panel shared by all views: several senders / receivers at once, and
#'     hiding cell types (removed from matrices, totals, pathways and tables)
#'   - "Overview" view: pick any subset of contrasts; pathway x contrast heatmap of
#'     Σ Δ prob and an L-R x contrast table (Δ per contrast, n up / n down, pattern)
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
main[hidden]{display:none!important}
.ab{display:flex;gap:6px;align-items:center}
.mx td.c2{padding:0;width:76px;min-width:76px;overflow:hidden;white-space:nowrap}
.mx td.c2 .h{display:inline-block;width:50%;height:30px;line-height:30px;font-size:10px;vertical-align:top}
.cpwr{display:grid;grid-template-columns:minmax(90px,150px) 1fr 96px;gap:8px;align-items:center;padding:4px;border-radius:4px;cursor:pointer}
.cpwr:hover{background:var(--hl)}
.cpwr.on{background:var(--hl);outline:1px solid var(--ink)}
.twobar{display:flex;flex-direction:column;gap:2px}
.twobar .bar{height:7px}
.pat{font-size:11px;font-weight:600;text-align:right;white-space:nowrap}
.pwkey{display:flex;gap:14px;font-size:11px;color:var(--muted);margin-bottom:6px}
#scatter svg{display:block;width:100%}
#scatter text{fill:var(--muted);font-size:11px}
#scatter .ax{stroke:var(--line)}
#scatter .zero{stroke:var(--muted);stroke-dasharray:4 3;opacity:.6}
#scatter .diag{stroke:var(--muted);stroke-dasharray:1 3;opacity:.7}
#scatter circle{stroke:var(--panel);stroke-width:.5;opacity:.8}
.sckey{display:flex;gap:14px;flex-wrap:wrap;font-size:11px;color:var(--muted);margin-top:6px}
.sckey i{display:inline-block;width:9px;height:9px;border-radius:50%;margin-right:4px;vertical-align:-1px}
.tog{font:inherit;font-size:12px;border:1px solid var(--line);background:var(--panel);color:var(--muted);border-radius:14px;padding:4px 12px;cursor:pointer}
.tog.on{background:var(--ink);color:var(--bg);border-color:var(--ink)}
.mtools{display:flex;gap:8px;align-items:center;flex-wrap:wrap;margin-top:12px}
.mx td.mc{width:auto;min-width:64px;padding:0 6px;cursor:pointer}
.mx td.cnt{cursor:default;font-weight:600;min-width:34px;width:34px}
.mx tr.on th,.mx tr.on td{outline:1px solid var(--ink)}
.mx th.pwh{text-align:left;padding-right:10px;max-width:220px;overflow:hidden;text-overflow:ellipsis}
.lr td .mk{font-size:9px;margin-left:3px}
.ctp{background:var(--panel);border-bottom:1px solid var(--line);padding:0 24px}
.ctp summary{cursor:pointer;padding:9px 0;font-size:12px;color:var(--muted);user-select:none}
.ctp summary b{color:var(--ink);font-weight:600}
.ctrow{display:grid;grid-template-columns:86px 1fr auto;gap:10px;align-items:start;padding:5px 0}
.ctrow:last-child{padding-bottom:12px}
.ctrow>span{font-size:11px;color:var(--muted);text-transform:uppercase;letter-spacing:.04em;padding-top:5px}
.ctrow .chips{gap:5px}
.tog.sm{font-size:11px;padding:3px 9px}
.tog.hid{text-decoration:line-through}
</style>
</head>
<body>
<header>
  <div><h1>__CC_TITLE__</h1><div class="sub" id="summary"></div></div>
  <div class="ctl" id="modeCtl"><label>View</label><div class="seg" id="modeSeg">
    <button data-mode="single">Single contrast</button><button data-mode="compare">Compare two</button><button data-mode="multi">Overview</button></div></div>
  <div class="ctl" id="ctCtl"><label>Contrast</label><div class="seg" id="ctSeg"></div></div>
  <div class="ctl" id="abCtl"><label>Compare A vs B</label><div class="ab">
    <select id="selA"></select><button class="btn" id="swap" title="Swap A and B">⇄</button><select id="selB"></select></div></div>
  <div class="ctl" id="mCtl"><label>Measure</label><div class="seg" id="mSeg">
    <button data-m="weight">Strength</button><button data-m="count">Number of interactions</button></div></div>
</header>
<details class="ctp" id="ctp">
  <summary><b>Cell types</b> · <span id="ctsum"></span></summary>
  <div class="ctrow"><span>Senders</span><div class="chips" id="gSnd"></div><button class="lnk" data-gclr="snd">all</button></div>
  <div class="ctrow"><span>Receivers</span><div class="chips" id="gRcv"></div><button class="lnk" data-gclr="rcv">all</button></div>
  <div class="ctrow"><span>Hide</span><div class="chips" id="gHide"></div><button class="lnk" data-gclr="hide">show all</button></div>
</details>
<main id="single">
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
<main id="cmp" hidden>
  <section class="card">
    <div class="cardh"><h2 id="cmxTitle"></h2><span class="sub">each cell: left = A, right = B · click a cell or a name to filter</span></div>
    <div class="scroll" id="cmatrix"></div>
    <div class="legend" id="clegend"></div>
  </section>
  <section class="card">
    <div class="cardh"><h2 id="cpwTitle">Pathways</h2><span class="sub">Σ Δ prob in each contrast · click to filter</span></div>
    <div id="cpathways"></div>
  </section>
  <section class="card full">
    <div class="cardh"><h2 id="scTitle"></h2><span class="sub">one point per sender → receiver L-R pair (current filters) · dotted line = same change in both</span></div>
    <div id="scatter"></div>
    <div class="sckey" id="sckey"></div>
  </section>
  <section class="card full">
    <div class="cardh">
      <div class="chips" id="cchips"></div>
      <div class="tools">
        <input type="search" id="cq" placeholder="Search ligand, receptor, pathway…">
        <select id="cpat"></select>
        <button class="btn" id="ccsv">Download CSV</button>
      </div>
    </div>
    <div class="tblwrap" id="ctable"></div>
    <div class="pager" id="cpager"></div>
    <div class="note" id="cnote"></div>
  </section>
</main>
<main id="multi" hidden>
  <section class="card full">
    <div class="cardh"><h2>Contrasts to compare</h2>
      <span class="sub"><button class="lnk" data-mcall="all">select all</button> · <button class="lnk" data-mcall="none">none</button></span></div>
    <div class="chips" id="mcts"></div>
  </section>
  <section class="card full">
    <div class="cardh"><h2 id="mpwTitle">Pathways × contrast</h2><span class="sub">Σ Δ prob (mutant − control) for the selected senders / receivers · — = not significant · click a row to filter</span></div>
    <div class="scroll" id="mpw"></div>
    <div class="legend" id="mlegend"></div>
  </section>
  <section class="card full">
    <div class="cardh">
      <div class="chips" id="mchips"></div>
      <div class="tools">
        <input type="search" id="mq" placeholder="Search ligand, receptor, pathway…">
        <select id="mpat">
          <option value="all">All patterns</option>
          <option value="up">Up in all selected</option>
          <option value="down">Down in all selected</option>
          <option value="cons">Same direction wherever significant (≥ 2)</option>
          <option value="mixed">Mixed (up in some, down in others)</option>
          <option value="one">Only in one contrast</option>
        </select>
        <button class="btn" id="mcsv">Download CSV</button>
      </div>
    </div>
    <div class="tblwrap" id="mtable"></div>
    <div class="pager" id="mpager"></div>
    <div class="note" id="mnote"></div>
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
  S.mode = "single";
  var C = { a: CTS[0], b: CTS[1] || CTS[0], s: null, t: null, pw: null, q: "", pat: "all",
            key: "absmax", dir: -1, page: 0, pwAll: false };
  var M = { sel: CTS.slice(), s: null, t: null, pw: null, q: "", pat: "all",
            key: "absmax", dir: -1, page: 0, pwAll: false };
  var G = { snd: [], rcv: [], hide: [] };
  function has(a, x) { return a.indexOf(x) >= 0; }
  function toggle(a, x) { var i = a.indexOf(x); if (i >= 0) a.splice(i, 1); else a.push(x); }
  function visible(s, t) { return !has(G.hide, s) && !has(G.hide, t); }
  function okPair(s, t) {
    return visible(s, t) && (!G.snd.length || has(G.snd, s)) && (!G.rcv.length || has(G.rcv, t));
  }
  function selDim(s, t) { return (G.snd.length && !has(G.snd, s)) || (G.rcv.length && !has(G.rcv, t)); }
  function visLv(lv) { return lv.filter(function (l) { return !has(G.hide, l); }); }
  function allLevels() {
    var lv = [];
    CTS.forEach(function (ct) { DATA[ct].levels.forEach(function (l) { if (lv.indexOf(l) < 0) lv.push(l); }); });
    return lv;
  }
  function selLabel() {
    function f(a) { return !a.length ? "all" : a.length <= 3 ? a.join(", ") : a.length + " types"; }
    return G.snd.length || G.rcv.length ? " · " + f(G.snd) + " → " + f(G.rcv) : "";
  }
  function selTokens() { return [G.snd.length ? "from-" + G.snd.join("+") : "", G.rcv.length ? "to-" + G.rcv.join("+") : ""]; }
  function chipsHtml(pw) {
    var ch = [];
    if (G.snd.length) ch.push(["snd", "Senders: " + G.snd.join(", ")]);
    if (G.rcv.length) ch.push(["rcv", "Receivers: " + G.rcv.join(", ")]);
    if (G.hide.length) ch.push(["hide", "Hidden: " + G.hide.join(", ")]);
    if (pw) ch.push(["pw", "Pathway: " + pw]);
    return ch.length ? ch.map(function (c) { return '<span class="chip">' + esc(c[1]) + '<button data-clear="' + c[0] + '" title="Remove">×</button></span>'; }).join("") +
      (ch.length > 1 ? ' <button class="lnk" data-clear="all">clear all</button>' : "") : '<span class="sub">All cell-type pairs</span>';
  }
  function renderCtPanel() {
    var lv = allLevels();
    function tog(set, key, l, cls) {
      var on = has(G[key], l);
      return '<button class="tog sm' + (on ? " on" : "") + (cls && on ? " " + cls : "") + '" data-g="' + key + '|' + esc(l) + '">' + esc(l) + "</button>";
    }
    $("gSnd").innerHTML = lv.map(function (l) { return has(G.hide, l) ? "" : tog(G.snd, "snd", l); }).join("");
    $("gRcv").innerHTML = lv.map(function (l) { return has(G.hide, l) ? "" : tog(G.rcv, "rcv", l); }).join("");
    $("gHide").innerHTML = lv.map(function (l) { return tog(G.hide, "hide", l, "hid"); }).join("");
    function f(a, none) { return a.length ? a.join(", ") : none; }
    $("ctsum").textContent = "senders: " + f(G.snd, "all") + " · receivers: " + f(G.rcv, "all") + (G.hide.length ? " · hidden: " + G.hide.join(", ") : "") +
      " · click names in the matrix to select several; shift/ctrl-click a cell to add it";
  }
  function X() { return S.mode === "compare" ? C : S.mode === "multi" ? M : S; }

  // ---- header ----
  $("ctSeg").innerHTML = CTS.map(function (ct) { return '<button data-ct="' + esc(ct) + '">' + esc(ct) + "</button>"; }).join("");
  function renderHeader() {
    [].forEach.call(document.querySelectorAll("#modeSeg button"), function (b) { b.classList.toggle("on", b.dataset.mode === S.mode); });
    $("modeCtl").style.display = CTS.length > 1 ? "" : "none";
    $("ctCtl").style.display = S.mode === "single" ? "" : "none";
    $("abCtl").style.display = S.mode === "compare" ? "" : "none";
    $("single").hidden = S.mode !== "single";
    $("cmp").hidden = S.mode !== "compare";
    $("multi").hidden = S.mode !== "multi";
    $("mCtl").style.display = S.mode === "multi" ? "none" : "";
    [].forEach.call(document.querySelectorAll("#mSeg button"), function (b) { b.classList.toggle("on", b.dataset.m === S.m); });
    if (S.mode === "compare") { renderCmpHeader(); return; }
    if (S.mode === "multi") { renderMultiHeader(); return; }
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
    var d = D(), M = d[S.m], all = d.levels, max = 0;
    var ix = all.map(function (l, i) { return i; }).filter(function (i) { return !has(G.hide, all[i]); });
    ix.forEach(function (i) { ix.forEach(function (j) { var v = M.diff[i][j]; if (num(v)) max = Math.max(max, Math.abs(v)); }); });
    var rs = ix.map(function (i) { return ix.reduce(function (a, j) { var v = M.diff[i][j]; return a + (num(v) ? v : 0); }, 0); });
    var cs = ix.map(function (j) { return ix.reduce(function (a, i) { var v = M.diff[i][j]; return a + (num(v) ? v : 0); }, 0); });
    var maxS = Math.max.apply(null, rs.concat(cs).map(Math.abs).concat([0]));

    var h = '<table class="mx"><thead><tr><th class="corner">sender ↓ · receiver →</th>';
    ix.forEach(function (j) { var l = all[j]; h += '<th class="ch' + (has(G.rcv, l) ? " sel" : "") + '" data-t="' + esc(l) + '"><span>' + esc(l) + "</span></th>"; });
    h += '<th class="tot">Σ sent</th></tr></thead><tbody>';
    ix.forEach(function (i, a) {
      var s = all[i];
      h += '<tr><th class="rh' + (has(G.snd, s) ? " sel" : "") + '" data-s="' + esc(s) + '">' + esc(s) + "</th>";
      ix.forEach(function (j) {
        var t = all[j], v = M.diff[i][j], dim = selDim(s, t), on = !dim && G.snd.length && G.rcv.length;
        var tip = s + " → " + t + "\n" + d.ref + ": " + fmtN(M.ref[i][j]) + "\n" + d.pos + ": " + fmtN(M.pos[i][j]) + "\nΔ: " + fmtN(v);
        h += '<td class="c' + (on ? " on" : "") + (dim ? " dim" : "") + '" style="' + cellStyle(v, max) +
             '" data-s="' + esc(s) + '" data-t="' + esc(t) + '" title="' + esc(tip) + '">' + fmtCell(v) + "</td>";
      });
      h += '<td class="tot" style="' + cellStyle(rs[a], maxS) + '" title="Total change in signalling sent by ' + esc(s) + ' (visible cell types)">' + fmtCell(rs[a]) + "</td></tr>";
    });
    h += '<tr><th class="tot rh">Σ received</th>';
    cs.forEach(function (v, b) { h += '<td class="tot" style="' + cellStyle(v, maxS) + '" title="Total change in signalling received by ' + esc(all[ix[b]]) + ' (visible cell types)">' + fmtCell(v) + "</td>"; });
    h += "<td></td></tr></tbody></table>";
    $("matrix").innerHTML = ix.length ? h : '<div class="empty">All cell types are hidden</div>';
    $("mxTitle").textContent = (S.m === "weight" ? "Δ interaction strength" : "Δ number of interactions") + " (" + d.pos + " − " + d.ref + ")";
    var g = "linear-gradient(90deg," + col(-1, 1) + "," + col(0, 1) + "," + col(1, 1) + ")";
    $("legend").innerHTML = "<span>higher in " + esc(d.ref) + '</span><span class="grad" style="background:' + g + '"></span><span>higher in ' + esc(d.pos) +
      "</span><span>&nbsp;·&nbsp; scale ±" + fmtN(max, 2) + "</span>";
  }

  // ---- pathways ----
  function renderPathways() {
    var d = D(), agg = {}, list = [];
    d.pwRows.forEach(function (r) {
      if (!okPair(r.source, r.target)) return;
      var a = agg[r.pathway_name];
      if (!a) { a = agg[r.pathway_name] = { pw: r.pathway_name, ref: 0, pos: 0, diff: 0 }; list.push(a); }
      a.ref += num(r.p_ref) ? r.p_ref : 0; a.pos += num(r.p_pos) ? r.p_pos : 0; a.diff += num(r.diff) ? r.diff : 0;
    });
    list.sort(function (a, b) { return Math.abs(b.diff) - Math.abs(a.diff); });
    var total = list.length, shown = S.pwAll ? list : list.slice(0, 25);
    if (S.pw && shown.indexOf(agg[S.pw]) < 0 && agg[S.pw]) shown = shown.concat([agg[S.pw]]);
    var max = Math.max.apply(null, shown.map(function (a) { return Math.abs(a.diff); }).concat([0]));
    $("pwTitle").textContent = "Pathways" + selLabel();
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
      if (!okPair(r.source, r.target)) return false;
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
    $("chips").innerHTML = chipsHtml(S.pw);
  }

  // =========================== compare contrasts ===========================
  var PATS = ["up", "down", "opp", "a", "b"];
  var PATCOL = { up: "#B40426", down: "#3B4CC0", opp: "#c08a00", a: "#9a9a9a", b: "#5f5f5f", "": "#9a9a9a" };
  function patLabel(p) {
    return { up: "Up in both", down: "Down in both", opp: "Opposite", a: "Only in " + C.a, b: "Only in " + C.b }[p] || "";
  }
  function patOf(da, db) {
    var ia = num(da) && da !== 0, ib = num(db) && db !== 0;
    if (ia && ib) return da > 0 && db > 0 ? "up" : da < 0 && db < 0 ? "down" : "opp";
    return ia ? "a" : ib ? "b" : "";
  }
  var mcache = {};
  function merged() {
    var key = C.a + "\u0001" + C.b;
    if (mcache[key]) return mcache[key];
    var idx = {}, out = [];
    function add(r, side) {
      var k = r.source + "|" + r.target + "|" + r.interaction_name_2, o = idx[k];
      if (!o) {
        o = idx[k] = { source: r.source, target: r.target, interaction_name_2: r.interaction_name_2,
                       pathway_name: r.pathway_name, annotation: r.annotation,
                       dA: null, dB: null, fcA: null, fcB: null, pA: null, pB: null, degA: "", degB: "" };
        out.push(o);
      }
      o["d" + side] = r.diff; o["fc" + side] = r["ligand.logFC"]; o["p" + side] = r["ligand.pvalues"]; o["deg" + side] = r.deg || "";
    }
    DATA[C.a].lrRows.forEach(function (r) { add(r, "A"); });
    DATA[C.b].lrRows.forEach(function (r) { add(r, "B"); });
    out.forEach(function (o) {
      o.pat = patOf(o.dA, o.dB);
      o.absmax = Math.max(num(o.dA) ? Math.abs(o.dA) : 0, num(o.dB) ? Math.abs(o.dB) : 0);
    });
    return (mcache[key] = out);
  }
  function cfiltered() {
    var q = C.q.trim().toLowerCase();
    var rows = merged().filter(function (r) {
      if (!okPair(r.source, r.target)) return false;
      if (C.pw && r.pathway_name !== C.pw) return false;
      if (C.pat === "deg2") { if (!(r.degA && r.degB)) return false; }
      else if (C.pat !== "all" && r.pat !== C.pat) return false;
      if (q && (r.interaction_name_2 + " " + r.pathway_name + " " + r.source + " " + r.target).toLowerCase().indexOf(q) < 0) return false;
      return true;
    });
    var k = C.key, dir = C.dir;
    rows.sort(function (a, b) {
      var x = a[k], y = b[k];
      var nx = x == null || x === "" || (typeof x === "number" && !isFinite(x));
      var ny = y == null || y === "" || (typeof y === "number" && !isFinite(y));
      if (nx && ny) return 0; if (nx) return 1; if (ny) return -1;
      return (typeof x === "number" ? x - y : String(x).localeCompare(String(y))) * dir;
    });
    return rows;
  }

  function renderCmpHeader() {
    var rows = merged(), n = {};
    rows.forEach(function (r) { n[r.pat] = (n[r.pat] || 0) + 1; });
    $("summary").innerHTML = "A = " + esc(C.a) + " · B = " + esc(C.b) + " &nbsp;·&nbsp; " + rows.length + " L-R pairs in either &nbsp;·&nbsp; " +
      PATS.map(function (p) { return '<span style="color:' + PATCOL[p] + '">' + esc(patLabel(p)) + ": " + (n[p] || 0) + "</span>"; }).join(" · ");
  }

  function cLevels() {
    var lv = DATA[C.a].levels.slice();
    DATA[C.b].levels.forEach(function (l) { if (lv.indexOf(l) < 0) lv.push(l); });
    return visLv(lv);
  }
  function mval(d, part, s, t) {
    var i = d.levels.indexOf(s), j = d.levels.indexOf(t);
    return i < 0 || j < 0 ? null : d[S.m][part][i][j];
  }
  function renderCmpMatrix() {
    var A = DATA[C.a], B = DATA[C.b], lv = cLevels(), max = 0, maxS = 0;
    var va = {}, vb = {}, rsA = {}, rsB = {}, csA = {}, csB = {};
    lv.forEach(function (s) {
      lv.forEach(function (t) {
        var a = mval(A, "diff", s, t), b = mval(B, "diff", s, t), k = s + "\u0001" + t;
        va[k] = a; vb[k] = b;
        [a, b].forEach(function (v) { if (num(v)) max = Math.max(max, Math.abs(v)); });
        rsA[s] = (rsA[s] || 0) + (num(a) ? a : 0); rsB[s] = (rsB[s] || 0) + (num(b) ? b : 0);
        csA[t] = (csA[t] || 0) + (num(a) ? a : 0); csB[t] = (csB[t] || 0) + (num(b) ? b : 0);
      });
    });
    lv.forEach(function (l) { [rsA[l], rsB[l], csA[l], csB[l]].forEach(function (v) { maxS = Math.max(maxS, Math.abs(v)); }); });
    function two(a, b, mx, tip, attrs, cls) {
      return '<td class="c2' + (cls || "") + '"' + (attrs || "") + ' title="' + esc(tip) + '"><div class="h" style="' + cellStyle(a, mx) + '">' + fmtCell(a) +
             '</div><div class="h" style="' + cellStyle(b, mx) + '">' + fmtCell(b) + "</div></td>";
    }
    var h = '<table class="mx"><thead><tr><th class="corner">sender ↓ · receiver →</th>';
    lv.forEach(function (l) { h += '<th class="ch' + (has(G.rcv, l) ? " sel" : "") + '" data-t="' + esc(l) + '"><span>' + esc(l) + "</span></th>"; });
    h += '<th class="tot">Σ sent</th></tr></thead><tbody>';
    lv.forEach(function (s) {
      h += '<tr><th class="rh' + (has(G.snd, s) ? " sel" : "") + '" data-s="' + esc(s) + '">' + esc(s) + "</th>";
      lv.forEach(function (t) {
        var k = s + "\u0001" + t, dim = selDim(s, t), on = !dim && G.snd.length && G.rcv.length;
        var tip = s + " → " + t + "\nΔ " + C.a + ": " + fmtN(va[k]) + "\nΔ " + C.b + ": " + fmtN(vb[k]);
        h += two(va[k], vb[k], max, tip, ' data-s="' + esc(s) + '" data-t="' + esc(t) + '"', (on ? " on" : "") + (dim ? " dim" : ""));
      });
      h += two(rsA[s], rsB[s], maxS, "Total change sent by " + s + "\n" + C.a + ": " + fmtN(rsA[s]) + "\n" + C.b + ": " + fmtN(rsB[s]), "", " tot") + "</tr>";
    });
    h += '<tr><th class="tot rh">Σ received</th>';
    lv.forEach(function (t) {
      h += two(csA[t], csB[t], maxS, "Total change received by " + t + "\n" + C.a + ": " + fmtN(csA[t]) + "\n" + C.b + ": " + fmtN(csB[t]), "", " tot");
    });
    h += "<td></td></tr></tbody></table>";
    $("cmatrix").innerHTML = lv.length ? h : '<div class="empty">All cell types are hidden</div>';
    $("cmxTitle").textContent = (S.m === "weight" ? "Δ interaction strength" : "Δ number of interactions") + " · A (left) vs B (right)";
    var g = "linear-gradient(90deg," + col(-1, 1) + "," + col(0, 1) + "," + col(1, 1) + ")";
    $("clegend").innerHTML = "<span>higher in control</span><span class=\"grad\" style=\"background:" + g + "\"></span><span>higher in mutant</span>" +
      "<span>&nbsp;·&nbsp; common scale ±" + fmtN(max, 2) + " · A = " + esc(C.a) + ", B = " + esc(C.b) + "</span>";
  }

  function renderCmpPathways() {
    function agg(d) {
      var o = {};
      d.pwRows.forEach(function (r) {
        if (!okPair(r.source, r.target)) return;
        o[r.pathway_name] = (o[r.pathway_name] || 0) + (num(r.diff) ? r.diff : 0);
      });
      return o;
    }
    var ga = agg(DATA[C.a]), gb = agg(DATA[C.b]), names = {}, list = [];
    Object.keys(ga).concat(Object.keys(gb)).forEach(function (n) {
      if (names[n]) return; names[n] = 1;
      var a = n in ga ? ga[n] : null, b = n in gb ? gb[n] : null;
      list.push({ pw: n, a: a, b: b, pat: patOf(a, b), m: Math.max(Math.abs(a || 0), Math.abs(b || 0)) });
    });
    list.sort(function (x, y) { return y.m - x.m; });
    var total = list.length, shown = C.pwAll ? list : list.slice(0, 25);
    var sel = list.filter(function (x) { return x.pw === C.pw; })[0];
    if (sel && shown.indexOf(sel) < 0) shown = shown.concat([sel]);
    var max = Math.max.apply(null, shown.map(function (x) { return x.m; }).concat([0]));
    $("cpwTitle").textContent = "Pathways" + selLabel();
    if (!total) { $("cpathways").innerHTML = '<div class="empty">No significant pathways for this selection</div>'; return; }
    function bar(v) {
      var w = max > 0 && num(v) ? Math.abs(v) / max * 100 : 0;
      return '<span class="bar"><span class="n">' + (v < 0 ? '<i style="width:' + w + '%"></i>' : "") + '</span><span class="p">' +
             (v > 0 ? '<i style="width:' + w + '%"></i>' : "") + "</span></span>";
    }
    var h = '<div class="pwkey"><span>upper bar = A (' + esc(C.a) + ")</span><span>lower bar = B (" + esc(C.b) + ")</span></div>";
    shown.forEach(function (x) {
      var tip = x.pw + "\nΔ " + C.a + ": " + (x.a == null ? "not significant" : fmtN(x.a)) + "\nΔ " + C.b + ": " + (x.b == null ? "not significant" : fmtN(x.b));
      h += '<div class="cpwr' + (C.pw === x.pw ? " on" : "") + '" data-pw="' + esc(x.pw) + '" title="' + esc(tip) + '"><span class="pwn">' + esc(x.pw) +
           '</span><span class="twobar">' + bar(x.a) + bar(x.b) + '</span><span class="pat" style="color:' + PATCOL[x.pat] + '">' + esc(patLabel(x.pat)) + "</span></div>";
    });
    if (total > 25) h += '<div style="margin-top:8px"><button class="lnk" data-more="1">' + (C.pwAll ? "show top 25 only" : "show all " + total) + "</button></div>";
    $("cpathways").innerHTML = h;
  }

  function renderScatter(rows) {
    var el = $("scatter"), W = Math.max(320, el.clientWidth || 900), H = 380, m = { l: 64, r: 18, t: 14, b: 46 };
    var lim = 0;
    rows.forEach(function (r) { lim = Math.max(lim, num(r.dA) ? Math.abs(r.dA) : 0, num(r.dB) ? Math.abs(r.dB) : 0); });
    lim = lim > 0 ? lim * 1.05 : 1;
    var pw = W - m.l - m.r, ph = H - m.t - m.b;
    function X_(v) { return m.l + (v + lim) / (2 * lim) * pw; }
    function Y_(v) { return m.t + (1 - (v + lim) / (2 * lim)) * ph; }
    var s = '<svg viewBox="0 0 ' + W + " " + H + '" height="' + H + '" role="img" aria-label="Delta prob A vs B">';
    s += '<rect class="ax" fill="none" x="' + m.l + '" y="' + m.t + '" width="' + pw + '" height="' + ph + '"/>';
    [-1, -0.5, 0, 0.5, 1].forEach(function (f) {
      var v = f * lim;
      s += '<text x="' + X_(v) + '" y="' + (H - m.b + 16) + '" text-anchor="middle">' + fmtN(v, 2) + "</text>";
      s += '<text x="' + (m.l - 6) + '" y="' + (Y_(v) + 4) + '" text-anchor="end">' + fmtN(v, 2) + "</text>";
    });
    s += '<line class="zero" x1="' + X_(0) + '" x2="' + X_(0) + '" y1="' + m.t + '" y2="' + (m.t + ph) + '"/>';
    s += '<line class="zero" y1="' + Y_(0) + '" y2="' + Y_(0) + '" x1="' + m.l + '" x2="' + (m.l + pw) + '"/>';
    s += '<line class="diag" x1="' + X_(-lim) + '" y1="' + Y_(-lim) + '" x2="' + X_(lim) + '" y2="' + Y_(lim) + '"/>';
    s += '<text x="' + (m.l + pw / 2) + '" y="' + (H - 8) + '" text-anchor="middle">Δ prob ' + esc(C.a) + " (A)</text>";
    s += '<text transform="translate(16,' + (m.t + ph / 2) + ') rotate(-90)" text-anchor="middle">Δ prob ' + esc(C.b) + " (B)</text>";
    var maxPts = 6000;
    rows.slice(0, maxPts).forEach(function (r) {
      var a = num(r.dA) ? r.dA : 0, b = num(r.dB) ? r.dB : 0;
      var tip = r.source + " → " + r.target + "\n" + r.interaction_name_2 + " (" + r.pathway_name + ")\nΔ " + C.a + ": " +
                (r.dA == null ? "n.s." : fmtN(r.dA)) + "\nΔ " + C.b + ": " + (r.dB == null ? "n.s." : fmtN(r.dB));
      s += '<circle cx="' + X_(a).toFixed(1) + '" cy="' + Y_(b).toFixed(1) + '" r="3.4" fill="' + PATCOL[r.pat] + '"><title>' + esc(tip) + "</title></circle>";
    });
    s += "</svg>";
    el.innerHTML = s;
    $("scTitle").textContent = "L-R changes: A vs B";
    var n = {};
    rows.forEach(function (r) { n[r.pat] = (n[r.pat] || 0) + 1; });
    $("sckey").innerHTML = PATS.map(function (p) { return '<span><i style="background:' + PATCOL[p] + '"></i>' + esc(patLabel(p)) + " (" + (n[p] || 0) + ")</span>"; }).join("") +
      (rows.length > maxPts ? "<span>showing the " + maxPts + " largest changes</span>" : "") +
      "<span>n.s. in a contrast = plotted at 0 on that axis</span>";
  }

  function ccols() {
    return [
      { k: "source", l: "Sender" }, { k: "target", l: "Receiver" },
      { k: "interaction_name_2", l: "Ligand – receptor" }, { k: "pathway_name", l: "Pathway" },
      { k: "dA", l: "Δ prob " + C.a, n: 1 }, { k: "dB", l: "Δ prob " + C.b, n: 1 },
      { k: "fcA", l: "logFC lig. " + C.a, n: 1 }, { k: "fcB", l: "logFC lig. " + C.b, n: 1 },
      { k: "degA", l: "DEG " + C.a }, { k: "degB", l: "DEG " + C.b }, { k: "pat", l: "Pattern" }
    ];
  }
  function degBadge(d) {
    return d === "up" ? '<span class="badge up">▲ UP</span>' : d === "down" ? '<span class="badge down">▼ DOWN</span>' : "";
  }
  function renderCmpTable(rows) {
    var Cc = ccols(), n = rows.length, pages = Math.max(1, Math.ceil(n / PAGE));
    if (C.page >= pages) C.page = pages - 1;
    var mx = Math.max(DATA[C.a].maxDiff, DATA[C.b].maxDiff);
    var h = '<table class="lr"><thead><tr>';
    Cc.forEach(function (c) {
      var arrow = C.key === c.k ? (C.dir < 0 ? " ↓" : " ↑") : "";
      h += '<th data-k="' + c.k + '"' + (c.n ? ' class="num"' : "") + ">" + esc(c.l) + arrow + "</th>";
    });
    h += "</tr></thead><tbody>";
    if (!n) h += '<tr><td colspan="' + Cc.length + '" class="empty">No interactions match these filters</td></tr>';
    rows.slice(C.page * PAGE, (C.page + 1) * PAGE).forEach(function (r) {
      function dcell(v) {
        return v == null ? '<td class="num" title="not significant in either condition">—</td>'
                         : '<td class="num d" style="' + cellStyle(v, mx) + '">' + signed(fmtN(v), v) + "</td>";
      }
      h += "<tr><td>" + esc(r.source) + "</td><td>" + esc(r.target) + "</td><td>" + esc(r.interaction_name_2) + "</td><td>" + esc(r.pathway_name) + "</td>" +
           dcell(r.dA) + dcell(r.dB) + fcCell(r.fcA, r.pA) + fcCell(r.fcB, r.pB) +
           "<td>" + degBadge(r.degA) + "</td><td>" + degBadge(r.degB) + "</td>" +
           '<td><span class="pat" style="color:' + PATCOL[r.pat] + '">' + esc(patLabel(r.pat)) + "</span></td></tr>";
    });
    h += "</tbody></table>";
    $("ctable").innerHTML = h;
    $("cpager").innerHTML = n + " interactions" + (C.key === "absmax" ? " · sorted by largest |Δ| in either contrast" : "") + (pages > 1 ?
      ' &nbsp;<button class="btn" data-pg="-1"' + (C.page === 0 ? " disabled" : "") + ">‹</button> " + (C.page + 1) + " / " + pages +
      ' <button class="btn" data-pg="1"' + (C.page === pages - 1 ? " disabled" : "") + ">›</button>" : "");
    $("cnote").textContent = "Δ prob = mutant − control within each contrast; — = not significant in either condition of that contrast. " +
      "Pattern compares the sign of Δ between contrasts. logFC lig. = ligand in the sender, mutant vs control (bold if p < 0.05).";
    $("cchips").innerHTML = chipsHtml(C.pw);
  }

  function fillCmpControls() {
    var opts = CTS.map(function (ct) { return '<option value="' + esc(ct) + '">' + esc(ct) + "</option>"; }).join("");
    $("selA").innerHTML = opts; $("selB").innerHTML = opts;
  }
  function renderCompare() {
    $("selA").value = C.a; $("selB").value = C.b;
    var pv = C.pat;
    $("cpat").innerHTML = [["all", "All patterns"]].concat(PATS.map(function (p) { return [p, patLabel(p)]; }))
      .concat([["deg2", "Ligand DEG in both"]]).map(function (o) { return '<option value="' + o[0] + '">' + esc(o[1]) + "</option>"; }).join("");
    $("cpat").value = pv;
    renderCmpMatrix(); renderCmpPathways();
    var rows = cfiltered();
    renderScatter(rows); renderCmpTable(rows);
  }
  function renderCmpData() { var rows = cfiltered(); renderScatter(rows); renderCmpTable(rows); }

  // =========================== overview of N contrasts ===========================
  var MPAT = { up: ["Up in all", "#B40426"], down: ["Down in all", "#3B4CC0"], same: ["Same direction", "#8c6bb1"],
               mixed: ["Mixed", "#c08a00"], one: ["Only in one", "#9a9a9a"], "": ["", "#9a9a9a"] };
  var mrows = null;
  function mmerged() {
    if (mrows) return mrows;
    var idx = {}; mrows = [];
    CTS.forEach(function (ct, i) {
      DATA[ct].lrRows.forEach(function (r) {
        var k = r.source + "|" + r.target + "|" + r.interaction_name_2, o = idx[k];
        if (!o) {
          o = idx[k] = { source: r.source, target: r.target, interaction_name_2: r.interaction_name_2,
                         pathway_name: r.pathway_name, annotation: r.annotation };
          mrows.push(o);
        }
        o["d" + i] = r.diff; o["f" + i] = r["ligand.logFC"]; o["p" + i] = r["ligand.pvalues"]; o["g" + i] = r.deg || "";
      });
    });
    return mrows;
  }
  function selIdx() { return CTS.map(function (c, i) { return i; }).filter(function (i) { return M.sel.indexOf(CTS[i]) >= 0; }); }
  function mstats(r, ids) {
    var u = 0, dn = 0, mx = 0, pres = 0;
    ids.forEach(function (i) {
      var v = r["d" + i];
      if (v != null) pres++;
      if (num(v)) { if (v > 0) u++; else if (v < 0) dn++; mx = Math.max(mx, Math.abs(v)); }
    });
    var k = ids.length, p = u + dn;
    r.nUp = u; r.nDown = dn; r.nPres = pres; r.absmax = mx;
    r.mpat = p === 0 ? "" : u === k ? "up" : dn === k ? "down" : u && dn ? "mixed" : p === 1 ? "one" : "same";
  }
  function mfiltered() {
    var ids = selIdx(), q = M.q.trim().toLowerCase();
    var rows = mmerged().filter(function (r) {
      mstats(r, ids);
      if (!r.nPres) return false;
      if (!okPair(r.source, r.target)) return false;
      if (M.pw && r.pathway_name !== M.pw) return false;
      if (M.pat === "cons") { if (!(r.mpat === "up" || r.mpat === "down" || r.mpat === "same") || r.nUp + r.nDown < 2) return false; }
      else if (M.pat !== "all" && r.mpat !== M.pat) return false;
      if (q && (r.interaction_name_2 + " " + r.pathway_name + " " + r.source + " " + r.target).toLowerCase().indexOf(q) < 0) return false;
      return true;
    });
    var k = M.key, dir = M.dir;
    rows.sort(function (a, b) {
      var x = a[k], y = b[k];
      var nx = x == null || x === "" || (typeof x === "number" && !isFinite(x));
      var ny = y == null || y === "" || (typeof y === "number" && !isFinite(y));
      if (nx && ny) return 0; if (nx) return 1; if (ny) return -1;
      return (typeof x === "number" ? x - y : String(x).localeCompare(String(y))) * dir;
    });
    return rows;
  }
  function renderMultiHeader() {
    var ids = selIdx(), n = {}, tot = 0;
    mmerged().forEach(function (r) { mstats(r, ids); if (r.nPres) { tot++; n[r.mpat] = (n[r.mpat] || 0) + 1; } });
    $("summary").innerHTML = ids.length + " of " + CTS.length + " contrasts selected &nbsp;·&nbsp; " + tot + " L-R pairs" +
      (ids.length > 1 ? " &nbsp;·&nbsp; " + ["up", "down", "same", "mixed", "one"].map(function (p) {
        return '<span style="color:' + MPAT[p][1] + '">' + MPAT[p][0] + ": " + (n[p] || 0) + "</span>"; }).join(" · ") : "");
  }
  function renderMultiPathways() {
    var ids = selIdx(), aggs = ids.map(function (i) {
      var o = {};
      DATA[CTS[i]].pwRows.forEach(function (r) {
        if (!okPair(r.source, r.target)) return;
        o[r.pathway_name] = (o[r.pathway_name] || 0) + (num(r.diff) ? r.diff : 0);
      });
      return o;
    });
    var names = {}, list = [];
    aggs.forEach(function (a) { Object.keys(a).forEach(function (n) {
      if (names[n]) return; names[n] = 1;
      var v = aggs.map(function (g) { return n in g ? g[n] : null; });
      list.push({ pw: n, v: v,
                  up: v.filter(function (x) { return x > 0; }).length, dn: v.filter(function (x) { return x < 0; }).length,
                  m: Math.max.apply(null, v.map(function (x) { return Math.abs(x || 0); })) });
    }); });
    list.sort(function (a, b) { return b.m - a.m; });
    var total = list.length, shown = M.pwAll ? list : list.slice(0, 30);
    var sel = list.filter(function (x) { return x.pw === M.pw; })[0];
    if (sel && shown.indexOf(sel) < 0) shown = shown.concat([sel]);
    var max = Math.max.apply(null, shown.map(function (x) { return x.m; }).concat([0]));
    $("mpwTitle").textContent = "Pathways × contrast" + selLabel();
    if (!ids.length) { $("mpw").innerHTML = '<div class="empty">Select at least one contrast</div>'; $("mlegend").innerHTML = ""; return; }
    if (!total) { $("mpw").innerHTML = '<div class="empty">No significant pathways for this selection</div>'; $("mlegend").innerHTML = ""; return; }
    var h = '<table class="mx"><thead><tr><th class="corner"></th>';
    ids.forEach(function (i) { h += '<th class="ch" style="cursor:default"><span>' + esc(CTS[i]) + "</span></th>"; });
    h += '<th class="ch" style="cursor:default"><span>n ↑</span></th><th class="ch" style="cursor:default"><span>n ↓</span></th></tr></thead><tbody>';
    shown.forEach(function (x) {
      h += '<tr class="' + (M.pw === x.pw ? "on" : "") + '"><th class="pwh" data-pw="' + esc(x.pw) + '" title="' + esc(x.pw) + '">' + esc(x.pw) + "</th>";
      x.v.forEach(function (v, j) {
        h += '<td class="mc" data-pw="' + esc(x.pw) + '" style="' + (v == null ? "" : cellStyle(v, max)) + '" title="' +
             esc(x.pw + "\n" + CTS[ids[j]] + ": " + (v == null ? "not significant" : fmtN(v))) + '">' + (v == null ? "—" : signed(fmtN(v, 2), v)) + "</td>";
      });
      h += '<td class="cnt up">' + (x.up || "") + '</td><td class="cnt down">' + (x.dn || "") + "</td></tr>";
    });
    h += "</tbody></table>";
    if (total > 30) h += '<div style="margin-top:8px"><button class="lnk" data-more="1">' + (M.pwAll ? "show top 30 only" : "show all " + total) + "</button></div>";
    $("mpw").innerHTML = h;
    var g = "linear-gradient(90deg," + col(-1, 1) + "," + col(0, 1) + "," + col(1, 1) + ")";
    $("mlegend").innerHTML = '<span>higher in control</span><span class="grad" style="background:' + g + '"></span><span>higher in mutant</span><span>&nbsp;·&nbsp; common scale ±' + fmtN(max, 2) + "</span>";
  }
  function renderMultiTable(rows) {
    var ids = selIdx(), n = rows.length, pages = Math.max(1, Math.ceil(n / PAGE));
    if (M.page >= pages) M.page = pages - 1;
    var mx = Math.max.apply(null, ids.map(function (i) { return DATA[CTS[i]].maxDiff; }).concat([0]));
    var Cc = [{ k: "source", l: "Sender" }, { k: "target", l: "Receiver" }, { k: "interaction_name_2", l: "Ligand – receptor" },
              { k: "pathway_name", l: "Pathway" }]
      .concat(ids.map(function (i) { return { k: "d" + i, l: "Δ " + CTS[i], n: 1 }; }))
      .concat([{ k: "nUp", l: "n ↑", n: 1 }, { k: "nDown", l: "n ↓", n: 1 }, { k: "mpat", l: "Pattern" }]);
    var h = '<table class="lr"><thead><tr>';
    Cc.forEach(function (c) {
      var arrow = M.key === c.k ? (M.dir < 0 ? " ↓" : " ↑") : "";
      h += '<th data-k="' + c.k + '"' + (c.n ? ' class="num"' : "") + ">" + esc(c.l) + arrow + "</th>";
    });
    h += "</tr></thead><tbody>";
    if (!ids.length) h += '<tr><td colspan="' + Cc.length + '" class="empty">Select at least one contrast</td></tr>';
    else if (!n) h += '<tr><td colspan="' + Cc.length + '" class="empty">No interactions match these filters</td></tr>';
    rows.slice(M.page * PAGE, (M.page + 1) * PAGE).forEach(function (r) {
      h += "<tr><td>" + esc(r.source) + "</td><td>" + esc(r.target) + "</td><td>" + esc(r.interaction_name_2) + "</td><td>" + esc(r.pathway_name) + "</td>";
      ids.forEach(function (i) {
        var v = r["d" + i], g = r["g" + i];
        if (v == null) { h += '<td class="num" title="not significant in either condition">—</td>'; return; }
        var tip = CTS[i] + "\nΔ prob: " + fmtN(v) + "\nligand logFC: " + (num(r["f" + i]) ? fmtN(r["f" + i], 2) + " (p = " + fmtP(r["p" + i]) + ")" : "n.t.") +
                  (g ? "\nligand DEG: " + g.toUpperCase() : "");
        h += '<td class="num d" style="' + cellStyle(v, mx) + '" title="' + esc(tip) + '">' + signed(fmtN(v), v) +
             (g === "up" ? '<span class="mk">▲</span>' : g === "down" ? '<span class="mk">▼</span>' : "") + "</td>";
      });
      h += '<td class="num up">' + (r.nUp || "") + '</td><td class="num down">' + (r.nDown || "") + "</td>" +
           '<td><span class="pat" style="color:' + MPAT[r.mpat][1] + '">' + MPAT[r.mpat][0] + "</span></td></tr>";
    });
    h += "</tbody></table>";
    $("mtable").innerHTML = h;
    $("mpager").innerHTML = n + " interactions" + (M.key === "absmax" ? " · sorted by largest |Δ| in any selected contrast" : "") + (pages > 1 ?
      ' &nbsp;<button class="btn" data-pg="-1"' + (M.page === 0 ? " disabled" : "") + ">‹</button> " + (M.page + 1) + " / " + pages +
      ' <button class="btn" data-pg="1"' + (M.page === pages - 1 ? " disabled" : "") + ">›</button>" : "");
    $("mnote").textContent = "Δ prob = mutant − control within each contrast; — = not significant in either condition of that contrast. " +
      "▲/▼ = ligand significantly up/down in the sender (DEG); hover a value for the ligand logFC. Pattern uses only the selected contrasts.";
    $("mchips").innerHTML = chipsHtml(M.pw);
  }
  function renderMulti() {
    $("mcts").innerHTML = CTS.map(function (ct) {
      var on = M.sel.indexOf(ct) >= 0;
      return '<button class="tog' + (on ? " on" : "") + '" data-mc="' + esc(ct) + '">' + (on ? "✓ " : "") + esc(ct) + "</button>";
    }).join("");
    $("mpat").value = M.pat;
    if (M.key.charAt(0) === "d" && M.key !== "absmax" && M.sel.indexOf(CTS[+M.key.slice(1)]) < 0) { M.key = "absmax"; M.dir = -1; }
    renderMultiPathways();
    renderMultiTable(mfiltered());
  }
  function downloadMultiCSV() {
    var ids = selIdx();
    var keys = ["source", "target", "interaction_name_2", "pathway_name", "annotation"], head = keys.slice();
    ids.forEach(function (i) {
      keys.push("d" + i, "f" + i, "p" + i, "g" + i);
      head.push("diff." + CTS[i], "ligand.logFC." + CTS[i], "ligand.pvalues." + CTS[i], "deg." + CTS[i]);
    });
    keys.push("nUp", "nDown", "mpatl"); head.push("n_up", "n_down", "pattern");
    var rows = mfiltered().map(function (r) { var o = Object.assign({}, r); o.mpatl = MPAT[r.mpat][0]; return o; });
    saveCSV(rows, keys, head, ["overview"].concat(ids.map(function (i) { return CTS[i]; }), selTokens(), [M.pw]).filter(Boolean).join("_"));
  }

  function render() {
    renderHeader();
    renderCtPanel();
    if (S.mode === "multi") renderMulti();
    else if (S.mode === "compare") renderCompare();
    else { renderMatrix(); renderPathways(); renderTable(); }
  }

  // ---- events ----
  document.addEventListener("click", function (e) {
    var el = e.target.closest("[data-g],[data-gclr],[data-mc],[data-mcall],#mcsv,[data-mode],[data-ct],[data-m],[data-s],[data-t],[data-pw],[data-k],[data-pg],[data-clear],[data-more],#pwMore,#csv,#ccsv,#swap");
    if (!el) return;
    var ds = el.dataset, Z = X();
    function resetPages() { S.page = C.page = M.page = 0; }
    if (ds.g) { var gi = ds.g.indexOf("|"), p = [ds.g.slice(0, gi), ds.g.slice(gi + 1)]; toggle(G[p[0]], p[1]); if (p[0] === "hide") { G.snd = G.snd.filter(function (x) { return x !== p[1]; }); G.rcv = G.rcv.filter(function (x) { return x !== p[1]; }); } resetPages(); }
    else if (ds.gclr) { G[ds.gclr] = []; resetPages(); }
    else if (ds.mode) { S.mode = ds.mode; }
    else if (ds.mc) {
      var i = M.sel.indexOf(ds.mc);
      if (i >= 0) M.sel.splice(i, 1); else M.sel = CTS.filter(function (c) { return c === ds.mc || M.sel.indexOf(c) >= 0; });
      M.page = 0;
    }
    else if (ds.mcall) { M.sel = ds.mcall === "all" ? CTS.slice() : []; M.page = 0; }
    else if (el.id === "mcsv") { downloadMultiCSV(); return; }
    else if (ds.ct) { S.ct = ds.ct; S.pw = null; S.page = 0; }
    else if (ds.m) { S.m = ds.m; }
    else if (el.tagName === "TD" && ds.s && ds.t) {
      if (e.shiftKey || e.ctrlKey || e.metaKey) {
        if (!has(G.snd, ds.s)) G.snd.push(ds.s);
        if (!has(G.rcv, ds.t)) G.rcv.push(ds.t);
      } else if (G.snd.length === 1 && G.rcv.length === 1 && G.snd[0] === ds.s && G.rcv[0] === ds.t) { G.snd = []; G.rcv = []; }
      else { G.snd = [ds.s]; G.rcv = [ds.t]; }
      resetPages();
    }
    else if (el.tagName === "TH" && ds.s) { toggle(G.snd, ds.s); resetPages(); }
    else if (el.tagName === "TH" && ds.t) { toggle(G.rcv, ds.t); resetPages(); }
    else if (ds.pw) { Z.pw = Z.pw === ds.pw ? null : ds.pw; Z.page = 0; }
    else if (ds.k) {
      var k = ds.k;
      if (Z === S && k === "diff" && S.key === "absdiff") { S.key = "diff"; S.dir = -1; }
      else if (Z.key === k) Z.dir = -Z.dir;
      else { Z.key = k; Z.dir = /logFC|diff|p_ref|p_pos|^d[A-Z0-9]|^fc|^nUp$|^nDown$/.test(k) ? -1 : 1; }
      Z.page = 0;
    }
    else if (ds.pg) { Z.page += +ds.pg; }
    else if (ds.clear) {
      if (ds.clear === "all") { G.snd = []; G.rcv = []; G.hide = []; Z.pw = null; }
      else if (ds.clear === "pw") Z.pw = null; else G[ds.clear] = [];
      resetPages();
    }
    else if (ds.more || el.id === "pwMore") { Z.pwAll = !Z.pwAll; }
    else if (el.id === "csv") { downloadCSV(); return; }
    else if (el.id === "ccsv") { downloadCmpCSV(); return; }
    else if (el.id === "swap") { var tmp = C.a; C.a = C.b; C.b = tmp; C.page = 0; }
    else return;
    render();
  });
  $("q").addEventListener("input", function (e) { S.q = e.target.value; S.page = 0; renderTable(); });
  $("deg").addEventListener("change", function (e) { S.deg = e.target.value; S.page = 0; renderTable(); });
  $("cq").addEventListener("input", function (e) { C.q = e.target.value; C.page = 0; renderCmpData(); });
  $("cpat").addEventListener("change", function (e) { C.pat = e.target.value; C.page = 0; renderCmpData(); });
  $("selA").addEventListener("change", function (e) { C.a = e.target.value; C.pw = null; C.page = 0; render(); });
  $("selB").addEventListener("change", function (e) { C.b = e.target.value; C.pw = null; C.page = 0; render(); });
  $("mq").addEventListener("input", function (e) { M.q = e.target.value; M.page = 0; renderMultiTable(mfiltered()); });
  $("mpat").addEventListener("change", function (e) { M.pat = e.target.value; M.page = 0; renderMultiTable(mfiltered()); });
  var rz;
  window.addEventListener("resize", function () {
    clearTimeout(rz); rz = setTimeout(function () { if (S.mode === "compare") renderScatter(cfiltered()); }, 150);
  });

  function saveCSV(rows, keys, head, name) {
    var q = function (v) { v = v == null ? "" : String(v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
    var csv = [head.join(",")].concat(rows.map(function (r) { return keys.map(function (k) { return q(r[k]); }).join(","); })).join("\n");
    var a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([csv], { type: "text/csv" }));
    a.download = name.replace(/[^\w.-]+/g, "-") + ".csv";
    document.body.appendChild(a); a.click(); a.remove();
  }
  function downloadCmpCSV() {
    var keys = ["source", "target", "interaction_name_2", "pathway_name", "annotation", "dA", "dB", "fcA", "pA", "fcB", "pB", "degA", "degB", "pat"];
    var head = ["source", "target", "interaction_name_2", "pathway_name", "annotation", "diff." + C.a, "diff." + C.b,
                "ligand.logFC." + C.a, "ligand.pvalues." + C.a, "ligand.logFC." + C.b, "ligand.pvalues." + C.b,
                "deg." + C.a, "deg." + C.b, "pattern"];
    var rows = cfiltered().map(function (r) { var o = Object.assign({}, r); o.pat = patLabel(r.pat); return o; });
    saveCSV(rows, keys, head, ["compare", C.a, "vs", C.b].concat(selTokens(), [C.pw]).filter(Boolean).join("_"));
  }

  function downloadCSV() {
    var d = D(), rows = filtered();
    var keys = ["source", "target", "interaction_name_2", "pathway_name", "annotation", "p_ref", "pv_ref", "p_pos", "pv_pos", "diff",
                "ligand.logFC", "ligand.pvalues", "receptor.logFC", "receptor.pvalues", "deg"];
    var head = keys.map(function (k) {
      return { p_ref: "prob." + d.ref, pv_ref: "pval." + d.ref, p_pos: "prob." + d.pos, pv_pos: "pval." + d.pos }[k] || k;
    });
    var q = function (v) { v = v == null ? "" : String(v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
    var csv = [head.join(",")].concat(rows.map(function (r) { return keys.map(function (k) { return q(r[k]); }).join(","); })).join("\n");
    var name = [S.ct].concat(selTokens(), [S.pw]).filter(Boolean).join("_").replace(/[^\w.-]+/g, "-") + ".csv";
    var a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([csv], { type: "text/csv" }));
    a.download = name;
    document.body.appendChild(a); a.click(); a.remove();
  }

  fillCmpControls();
  render();
})();
</script>
</body>
</html>
)---"
