# single_cell_helpers

Reusable R helper functions for single-cell RNA-seq analysis with **Seurat (v5)**: marker detection and condition contrasts (gene expression and SCENIC regulons), functional enrichment, cell–cell communication (CellChat), trajectories (slingshot / tradeSeq) and spatial mapping of clusters onto Visium (RCTD).

They were written for the analysis of embryonic mouse heart scRNA-seq data, but all functions are generic: they take a Seurat object plus the name of a metadata column (clustering, condition, sample) and write their results to an output folder.

## Files

| File | Contents |
|---|---|
| `gex_analysis_functions.R` | Gene-expression markers, condition contrasts, heatmaps, volcanos, enrichR and GSEA (fgsea), cluster proportions |
| `regulon_analysis_functions.R` | SCENIC regulon analysis: import AUC/binary matrices, regulon markers and contrasts, heatmaps, RSS, GRN plots |
| `cellchat_analysis_functions.R` | CellChat pipeline per sample, merged contrasts, circle / heatmap / bubble plots, tables and an interactive HTML report |
| `trajectory_analysis_functions.R` | slingshot trajectories, tradeSeq GAM fitting, pseudotime plots and heatmaps |
| `spatial_analysis_functions.R` | RCTD deconvolution of Visium spots, Seurat label transfer, spatial plots, image rotation / mirroring |
| `helperFunctions.V5.R` | Older general utilities (colour palettes, QC plots, gene-set scores, differential abundance, overlap tables) |

## Usage

The files are not a package. Load the packages you need in your notebook and `source()` the files:

```r
library(Seurat)
library(tidyverse)
library(ComplexHeatmap)

source("single_cell_helpers/gex_analysis_functions.R")
source("single_cell_helpers/regulon_analysis_functions.R")
```

`gex_analysis_functions.R` and `regulon_analysis_functions.R` can be sourced together: the shared functions (`marker_count_table()`, `pick_top()`, `combine_contrasts()`, `sanitize_sheet_names()`) are identical in both.

### Conventions

- **Seurat object in, not `meta.data`.** Functions take the Seurat object and the *name* of a metadata column (`clustering = "res.Final"`, `group.by = "annotation"`, ...).
- **Caching.** Slow steps (markers, contrasts, enrichment, CellChat, slingshot, GAM, RCTD) save an `.rds` under `outputPath` and reuse it on the next run. Use `force = TRUE` (or `overwrite = TRUE` in the CellChat functions) to recompute.
- **Outputs.** Tables are written as `.xlsx` (one sheet per cluster) and/or `.tsv`. Plotting functions return ggplot / patchwork / ComplexHeatmap objects; heatmap functions draw the plot and return it invisibly.
- **Contrasts.** `contrastList` is a named list whose top-level names are metadata columns and whose entries are `c(cond1, cond2)`; log fold changes are `cond1` vs `cond2`.
- **Same interface for genes and regulons.** A notebook section written for regulons works for gene expression by changing the function name:

| Regulons | Gene expression |
|---|---|
| `regulon_markers()` | `gex_markers()` |
| `regulon_jaccard()` | `gex_jaccard()` |
| `regulon_heatmap()` | `gex_heatmap()` |
| `regulon_heatmap_bycluster()` | `gex_heatmap_bycluster()` |
| `regulon_contrasts()` | `gex_contrasts()` |
| `volcano_regulons()` | `volcano_genes()` |

## Examples

### Gene expression: markers, contrasts and enrichment

```r
outputPath <- "results"

# Cluster markers (each cluster vs the rest)
markers <- gex_markers(seu, clustering = "res.Final", outputPath = outputPath,
                       subsetName = "All")
marker_count_table(markers)
gex_jaccard(markers)

top <- pick_top(markers, ntop = 5)   # character vector of genes
gex_heatmap(seu, features = top, clustering = "res.Final",
            color.list = color.list)
gex_heatmap_bycluster(seu, features = top, clustering = "res.Final")

# Condition contrasts inside every cluster (and in all cells)
contrastList <- list(Sample.simp = list(E13.5 = c("Mib1_mutant_E13.5", "Control_E13.5")))
cByCond  <- gex_contrasts(seu, contrastList, clustering = "res.Final",
                          outputPath = outputPath, subsetName = "All", prefix = "Mib1")
cByConds <- combine_contrasts(cByCond)
volcano_genes(cByConds, cont = "E13.5", contrastList = contrastList)

# Enrichment
enr <- enrichr_contrasts(cByConds, clustering = "res.Final",
                         outputPath = outputPath, subsetName = "All")
enrichr_dotplot(enr, db = "BP")

gsea <- gsea_contrasts(seu, contrastList, clustering = "res.Final",
                       outputPath = outputPath, subsetName = "All",
                       gene.sets = c("h.all.v2024.1.Mm.symbols.gmt"))
gsea_dotplot(gsea, db = "HALLMARK")

# Cluster composition per condition
plot_props(seu, clustering = "res.Final", condition = "Sample.simp",
           color.list = color.list)
```

### SCENIC regulons

```r
seu <- add_regulon_assay(seu, "auc_mtx.csv", assayName = "AUC")
seu <- add_regulon_assay(seu, "bin_mtx.csv", assayName = "BIN")

reg_markers <- regulon_markers(seu, clustering = "res.Final",
                               outputPath = outputPath, subsetName = "All")
regulon_heatmap(seu, features = pick_top(reg_markers),
                clustering = "res.Final", color.list = color.list, mode = "binary")

# Regulon specificity score
rss <- regulon_rss(seu, clustering = "res.Final")
plot_rss(rss, celltype = "C1_Endocardium")
rss_heatmap(rss, features = pick_top_rss(rss, ntop = 5))

# Networks
plot_grn("adj.tsv", tfs = c("Hey2", "Nr2f2"), topN = 15)
plot_tf_network("adj.tsv", tf_list = "allTFs_mm.txt")
```

### CellChat

```r
chats <- run_cellchat_samples(seu, samples = c("Control_E13.5", "Mib1_mutant_E13.5"),
                              out.dir = "results/cellchat", sample.col = "Sample.simp",
                              group.by = "res.Final.simple")

# The first group is the reference for up / down
cc <- merge_contrast(chats, groups = c(Control = "Control_E13.5",
                                       Mib1 = "Mib1_mutant_E13.5"),
                     file = "results/cellchat/E13.5.merged.rds")

plot_interaction_circles(cc$object.list, measure = "weight")
plot_signaling_role_shift(cc$object.list)
heatmap_set(cc$cellchat, out.dir = cc_dir("results/cellchat", "E13.5"), prefix = "All")
pathway_bubble(cc$cellchat, "NOTCH",
               sources.use = cc_idx(cc$cellchat, "Endocardium"),
               targets.use = cc_idx(cc$cellchat, c("Myocardium", "Epicardium")))
communication_table(cc$cellchat, file = "results/cellchat/E13.5.interactions.xlsx")
```

`diff_communication_html()` writes a single self-contained HTML file (no internet or Rmd needed) to explore the differential communication of one or more contrasts: sender × receiver Δ matrix, ranked pathways, a searchable L–R table with CSV export, and a side-by-side comparison of contrasts.

### Trajectories

```r
tra <- run_slingshot(seu, start.clus = "C4", outputPath = outputPath, cellset = "Myocardium")
plot_trajectories(seu, tra, color.list) + facet_grid("Genotype")
plot_pseudotime(seu, tra, y = "Genotype", type = "density")

sce          <- fit_gam(seu, tra, start.clus = "C4", outputPath = outputPath, cellset = "Myocardium")
pseudo_assoc <- pseudotime_assoc(sce)
gene_exp_pseudotime(seu, tra, "Hey2")
pseudo_heatmap(seu, tra, pseudo_assoc, "Lineage1", color.list, n.genes = 50)
```

### Spatial mapping (Visium)

```r
# The scRNA-seq reference must contain every cell type present in the tissue
sp <- rctd_deconv(sc = seu, sp = visium, clustering = "res.Final",
                  outputPath = outputPath, name = "E15.5")

plot_deconv(sp, max = 1)        # one panel per cluster, common 0-1 scale
plot_deconv(sp, max = NULL)     # each panel on its own scale
plot_deconv_top(sp, minWeight = 0.3)

# Quick sanity check with Seurat label transfer (assay "LT")
sp <- label_transfer_sp(seu, sp, clustering = "res.Final")

# Fix the orientation of the section (run once, then saveRDS)
sp <- rotate_spatial180(sp)
```

## Dependencies

Install only what you need for the files you source.

- **Core:** Seurat (v5), SeuratObject, Matrix, dplyr, tidyr, purrr, tibble, stringr, readr, ggplot2, ggrepel, patchwork, ComplexHeatmap, circlize, openxlsx, gtools, DT
- **Enrichment:** enrichR, fgsea
- **Regulons:** igraph, ggraph
- **CellChat:** CellChat, jsonlite
- **Trajectories:** slingshot, tradeSeq
- **Spatial:** spacexr (`devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)`)
- **`helperFunctions.V5.R`:** RColorBrewer, lme4, multcomp, modelbased

## Notes

- `helperFunctions.V5.R` loads its packages and defines a global `color.list` palette when sourced.
- `enrichr_dbs` (defined in `gex_analysis_functions.R`) is the default set of enrichR databases; pass `dbs =` to use others.
- Functions starting with `.` are internal.
