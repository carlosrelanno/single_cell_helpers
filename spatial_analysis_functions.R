# =============================================================================
# spatial_analysis_functions.R
# Map scRNA-seq clusters onto Visium spots (RCTD deconvolution) and plot them.
# source() this file from the notebook.
#
# Packages: Seurat (v5), spacexr (RCTD), ggplot2, patchwork
#   devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
#   (classic GitHub API: Reference / SpatialRNA / create.RCTD / run.RCTD)
#
# Functions
#   rctd_deconv()        run RCTD (cached), weights stored as assay "RCTD" in the spatial object
#   label_transfer_sp()  Seurat label transfer, scores stored as assay "LT" (quick check)
#   plot_deconv()        one spatial panel per cluster, common 0-1 scale
#   plot_deconv_top()    spots coloured by their dominant cluster
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

# Raw counts of an assay, joining layers if the object is split (e.g. after integration)
.get_counts <- function(seu, assay) {
  a <- seu[[assay]]
  if (inherits(a, "Assay5") && length(SeuratObject::Layers(a, search = "counts")) > 1)
    a <- SeuratObject::JoinLayers(a)
  SeuratObject::GetAssayData(a, layer = "counts")
}

# Spot coordinates (x, y) of every image of a Visium object
.spot_coords <- function(sp) {
  co <- do.call(rbind, lapply(Images(sp), function(im) {
    d <- GetTissueCoordinates(sp, image = im)
    d <- d[, vapply(d, is.numeric, logical(1)), drop = FALSE][, 1:2]
    setNames(d, c("x", "y"))
  }))
  co[intersect(colnames(sp), rownames(co)), ]
}

# -----------------------------------------------------------------------------
# rctd_deconv
# -----------------------------------------------------------------------------
# sc         : scRNA-seq Seurat object (reference). Must contain ALL the cell
#              types present in the tissue, not only the subset of interest.
# sp         : Visium Seurat object.
# clustering : metadata column of `sc` with the clusters to map.
# mode       : "full" (any number of types per spot; Visium), "doublet", "multi".
# Caches the weights (rds). Returns `sp` with a new assay "RCTD" (clusters x spots,
# weights summing 1 per spot). Spots discarded by RCTD (low UMI) get 0.
rctd_deconv <- function(sc, sp, clustering, outputPath, name,
                        assay    = "RNA",
                        spAssay  = "Spatial",
                        mode     = "full",
                        minCells = 25,      # clusters with fewer cells are dropped
                        umiMin   = 100,     # spots with fewer UMIs are not fitted
                        cores    = 8,
                        force    = FALSE) {
  
  baseDir <- file.path(outputPath, "spatialDeconv", name)
  dir.create(baseDir, recursive = TRUE, showWarnings = FALSE)
  rdsFile <- file.path(baseDir, paste("RCTD", name, clustering, mode, "rds", sep = "."))
  
  if (file.exists(rdsFile) && !force) {
    message("Load RCTD weights from ", rdsFile)
    w <- readRDS(rdsFile)
  } else {
    # reference: RCTD does not accept "/" in names nor clusters with few cells
    ct <- droplevels(as.factor(sc[[clustering, drop = TRUE]]))
    levels(ct) <- gsub("/", "-", levels(ct))
    names(ct) <- colnames(sc)
    small <- names(which(table(ct) < minCells))
    if (length(small)) message("Dropped clusters (< ", minCells, " cells): ", paste(small, collapse = ", "))
    ct <- droplevels(ct[!ct %in% small & !is.na(ct)])
    scCounts <- .get_counts(sc, assay)[, names(ct)]
    ref <- spacexr::Reference(scCounts, ct, colSums(scCounts))
    
    spCounts <- .get_counts(sp, spAssay)
    coords   <- .spot_coords(sp)
    puck <- spacexr::SpatialRNA(coords, spCounts[, rownames(coords)],
                                colSums(spCounts[, rownames(coords)]))
    
    rctd <- spacexr::create.RCTD(puck, ref, max_cores = cores,
                                 CELL_MIN_INSTANCE = minCells, UMI_min = umiMin)
    rctd <- spacexr::run.RCTD(rctd, doublet_mode = mode)
    
    w <- if (mode == "full") rctd@results$weights else
      if (mode == "doublet") rctd@results$weights_doublet else
        stop("mode 'multi': weights are per spot in rctd@results, not handled here")
    w <- as.matrix(spacexr::normalize_weights(w))
    saveRDS(w, rdsFile)
    saveRDS(rctd, sub("\\.rds$", ".fullObject.rds", rdsFile))
  }
  
  # weights -> assay (all spots; 0 for those not fitted)
  m <- matrix(0, nrow = ncol(w), ncol = ncol(sp), dimnames = list(colnames(w), colnames(sp)))
  m[, rownames(w)] <- t(w)
  if (nrow(w) < ncol(sp)) message(ncol(sp) - nrow(w), " spots not fitted by RCTD (set to 0)")
  sp[["RCTD"]] <- CreateAssayObject(data = m)
  sp
}

# -----------------------------------------------------------------------------
# label_transfer_sp
# -----------------------------------------------------------------------------
# Quick alternative / sanity check: Seurat anchors + TransferData.
# Both objects must be normalised the same way (LogNormalize here).
# Returns `sp` with a new assay "LT" (prediction score per cluster and spot).
label_transfer_sp <- function(sc, sp, clustering, assay = "RNA", spAssay = "Spatial", dims = 1:30) {
  DefaultAssay(sc) <- assay
  DefaultAssay(sp) <- spAssay
  if (inherits(sc[[assay]], "Assay5")) sc[[assay]] <- SeuratObject::JoinLayers(sc[[assay]])
  sc <- sc |> NormalizeData(verbose = FALSE) |> FindVariableFeatures(verbose = FALSE) |>
    ScaleData(verbose = FALSE) |> RunPCA(verbose = FALSE)
  sp <- sp |> NormalizeData(verbose = FALSE) |> FindVariableFeatures(verbose = FALSE) |>
    ScaleData(verbose = FALSE) |> RunPCA(verbose = FALSE)
  anchors <- FindTransferAnchors(reference = sc, query = sp, dims = dims, verbose = FALSE)
  pred <- TransferData(anchors, refdata = as.character(sc[[clustering, drop = TRUE]]),
                       prediction.assay = TRUE, weight.reduction = sp[["pca"]], dims = dims,
                       verbose = FALSE)
  m <- GetAssayData(pred, layer = "data")
  sp[["LT"]] <- CreateAssayObject(data = m[rownames(m) != "max", , drop = FALSE])
  sp
}

# Spot coordinates ready for ggplot (x = image column, y = -image row)
.spot_xy <- function(sp, image = Images(sp)[1]) {
  d <- GetTissueCoordinates(sp, image = image)
  d <- d[, vapply(d, is.numeric, logical(1)), drop = FALSE]
  data.frame(x = d[[2]], y = -d[[1]], row.names = rownames(d))[intersect(colnames(sp), rownames(d)), ]
}

.spatial_theme <- function() list(coord_fixed(), theme_void(),
                                  theme(plot.title = element_text(hjust = 0.5, size = 11)))

# -----------------------------------------------------------------------------
# plot_deconv
# -----------------------------------------------------------------------------
# One spatial panel per cluster, drawn with ggplot from the spot coordinates
# (no tissue image). Colour goes from white to dark blue.
# max = 1 (or any number): common scale 0-max, one shared legend.
# max = NULL: each panel uses its own scale (better for rare clusters).
plot_deconv <- function(sp, clusters = NULL, assay = "RCTD", max = 1, ncol = 4,
                        pt.size = 1.5, cols = c("white", "#c6dbef", "#4292c6", "#08306b"),
                        image = Images(sp)[1]) {
  m  <- GetAssayData(sp, assay = assay, layer = "data")
  clusters <- if (is.null(clusters)) rownames(m) else gsub("_", "-", clusters)
  xy <- .spot_xy(sp, image)
  p <- lapply(clusters, function(cl) {
    d <- cbind(xy, w = m[cl, rownames(xy)])
    ggplot(d[order(d$w), ], aes(x, y, fill = w)) +
      geom_point(shape = 21, size = pt.size, stroke = 0.1, colour = "grey70") +
      scale_fill_gradientn(colours = cols, name = NULL,
                           limits = if (is.null(max)) c(0, NA) else c(0, max), oob = scales::squish) +
      ggtitle(cl) + .spatial_theme()
  })
  patchwork::wrap_plots(p, ncol = min(ncol, length(p)), guides = if (is.null(max)) "keep" else "collect")
}

# -----------------------------------------------------------------------------
# plot_deconv_top
# -----------------------------------------------------------------------------
# Spots coloured by the cluster with the highest weight (ggplot, no image).
# `minWeight` leaves ambiguous spots in grey.
plot_deconv_top <- function(sp, cols = NULL, assay = "RCTD", minWeight = 0,
                            pt.size = 1.5, image = Images(sp)[1]) {
  m  <- GetAssayData(sp, assay = assay, layer = "data")
  xy <- .spot_xy(sp, image)
  m  <- m[, rownames(xy), drop = FALSE]
  top <- rownames(m)[apply(m, 2, which.max)]
  top[apply(m, 2, max) <= minWeight] <- NA
  xy$cluster <- factor(top, levels = rownames(m))
  g <- ggplot(xy, aes(x, y, fill = cluster)) +
    geom_point(shape = 21, size = pt.size, stroke = 0.1, colour = "grey70") +
    guides(fill = guide_legend(override.aes = list(size = 4))) + .spatial_theme()
  if (!is.null(color.list)) {
    g <- g + scale_fill_manual(values = cols, na.value = "grey90")
  }
  g
}

# -----------------------------------------------------------------------------
# rotate_spatial180
# -----------------------------------------------------------------------------
# Rotates the image(s) and the spot coordinates 180 degrees. Returns the object
# with the rotation stored (save it with saveRDS to keep it). Run it ONCE:
# a second call rotates back. Works with VisiumV1 and VisiumV2 images.
# Spot coordinates are stored in full-resolution pixels, so the scale factor of
# the stored image is needed. `scale = NULL` picks it automatically (the largest
# of lowres/hires for which every spot falls inside the image); set it by hand
# ("lowres", "hires" or a number) if the result is misaligned.
rotate_spatial180 <- function(sp, images = Images(sp), scale = NULL) {
  for (im in images) {
    img <- sp@images[[im]]
    nr <- dim(img@image)[1]; nc <- dim(img@image)[2]
    v1 <- .hasSlot(img, "coordinates")
    xy <- if (v1) as.matrix(img@coordinates[, c("imagerow", "imagecol")]) else
      img@boundaries$centroids@coords
    mx <- apply(xy, 2, max)
    
    # candidate scale factors and which coordinate column runs along image rows
    sfs <- if (is.numeric(scale)) scale else
      sort(unlist(img@scale.factors[if (is.null(scale)) c("lowres", "hires") else scale]),
           decreasing = TRUE)
    fit <- NULL
    for (sf in sfs) for (rowCol in 1:2) if (is.null(fit)) {
      lim <- if (rowCol == 1) c(nr, nc) else c(nc, nr)
      if (all(mx * sf <= lim)) fit <- list(sf = sf, lim = lim / sf, rowCol = rowCol)
    }
    if (is.null(fit)) stop("Spots do not fit in the image of '", im, "' with any scale factor; set `scale`")
    message(im, ": image ", nr, "x", nc, ", scale factor ", signif(fit$sf, 4),
            ", rows = coordinate column ", fit$rowCol)
    
    img@image <- img@image[nr:1, nc:1, , drop = FALSE]
    xy[, 1] <- fit$lim[1] - xy[, 1]
    xy[, 2] <- fit$lim[2] - xy[, 2]
    if (v1) {
      img@coordinates[, c("imagerow", "imagecol")] <- xy
    } else {
      img@boundaries$centroids@coords[] <- xy
      img@boundaries$centroids@bbox[]   <- t(apply(xy, 2, range))
    }
    sp@images[[im]] <- img
  }
  sp
}

# -----------------------------------------------------------------------------
# rot90_mirror_spatial
# -----------------------------------------------------------------------------
# Rotates image(s) and spot coordinates 90 degrees clockwise and then mirrors
# them. Returns the object with the change stored. Run it ONCE (a second call
# undoes it).
#   mirror = "horizontal": mirror left-right after rotating (= transposing: what
#                          was top-right ends bottom-left; top-left stays).
#   mirror = "vertical"  : mirror top-bottom after rotating (top-left ends
#                          bottom-right; top-right stays).
rot90_mirror_spatial <- function(sp, mirror = c("horizontal", "vertical"), images = Images(sp)) {
  mirror <- match.arg(mirror)
  for (im in images) {
    img <- sp@images[[im]]
    img@image <- aperm(img@image, c(2, 1, 3))
    if (.hasSlot(img, "coordinates")) {       # VisiumV1
      img@coordinates[, c("imagerow", "imagecol")] <- img@coordinates[, c("imagecol", "imagerow")]
    } else {                                  # VisiumV2
      xy <- img@boundaries$centroids@coords[, 2:1]
      img@boundaries$centroids@coords[] <- xy
      img@boundaries$centroids@bbox[]   <- t(apply(xy, 2, range))
    }
    sp@images[[im]] <- img
  }
  if (mirror == "vertical") sp <- rotate_spatial180(sp, images)
  sp
}