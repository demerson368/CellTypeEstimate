# sctypePlus_multi — implementation

Copy `sctypePlus_multi.R` from the code block below to [`../src/sctypePlus_multi.R`](../src/sctypePlus_multi.R) (or keep under `db/` and source explicitly).

## Usage

```r
source("/research/groups/mackgrp/home/demerson/CellTypeEstimate/src/sctypePlus.R")
source("/research/groups/mackgrp/home/demerson/CellTypeEstimate/src/sctypePlus_multi.R")

f_db <- "/research/groups/mackgrp/home/demerson/CellTypeEstimate/db/Yao_et_al_mouse_format_addendum.xlsx"
seu <- ScTypeAnnotationMulti(
  seu,
  assay = "SCT",
  reduction = "umap",
  f_marker_db = f_db,
  tissue = "Brain",
  out_path = "./",
  sheet = "subclass_split_gaba_glut_immune",
  multi_class_split = "TRUE"
)
```

In `cte4so.R`, call `ScTypeAnnotationMulti` instead of `ScTypeAnnotation` when using the multi-split sheet.

## Behavior

- **Parent pass:** unions `geneSymbolmore1` / `geneSymbolmore2` across all rows sharing each `cellName`.
- **Split parents:** any `cellName` with `cellName != subClass` (GABA, Glut, Immune on the new sheet).
- **Subclass pass:** for each split parent, scores only that parent’s `subClass` gene sets on clusters already called that parent; replaces `cell_type`, `subclass`, `cell_type2`, and `sctype.score` per cluster.
- **Backward compatible:** on `subsclass_immune_merged_v1`, only Immune is a split parent (same as the old single-class split).

## sctypePlus_multi.R

Save the following as `sctypePlus_multi.R` (source after `sctypePlus.R`).

```r
# v4.0 multi-parent subclass splitting — see sctypePlus_multi.md header

split_parents_from_db <- function(cell_markers) {
  unique(as.character(cell_markers$cellName[
    as.character(cell_markers$cellName) != as.character(cell_markers$subClass)
  ]))
}

split_genes <- function(marker_string) {
  if (is.null(marker_string) || length(marker_string) == 0 || is.na(marker_string)) return(character())
  markers_all <- gsub(" ", "", unlist(strsplit(as.character(marker_string), ",")))
  markers_all <- toupper(markers_all[markers_all != "NA" & markers_all != ""])
  sort(unique(markers_all))
}

normalize_marker_columns <- function(cell_markers) {
  cell_markers$geneSymbolmore1 <- gsub(" ", "", cell_markers$geneSymbolmore1)
  cell_markers$geneSymbolmore2 <- gsub(" ", "", cell_markers$geneSymbolmore2)
  cell_markers$geneSymbolmore1 <- vapply(seq_len(nrow(cell_markers)), function(i) {
    m <- split_genes(cell_markers$geneSymbolmore1[i])
    if (!length(m)) return("")
    paste0(unique(na.omit(checkGeneSymbols(m)$Suggested.Symbol)), collapse = ",")
  }, character(1))
  cell_markers$geneSymbolmore2 <- vapply(seq_len(nrow(cell_markers)), function(i) {
    m <- split_genes(cell_markers$geneSymbolmore2[i])
    if (!length(m)) return("")
    paste0(unique(na.omit(checkGeneSymbols(m)$Suggested.Symbol)), collapse = ",")
  }, character(1))
  cell_markers$geneSymbolmore1 <- gsub(" ", "", gsub("///", ",", cell_markers$geneSymbolmore1))
  cell_markers$geneSymbolmore2 <- gsub(" ", "", gsub("///", ",", cell_markers$geneSymbolmore2))
  cell_markers
}

aggregate_sets_by <- function(cell_markers, key_col) {
  keys <- sort(unique(as.character(cell_markers[[key_col]])))
  setNames(lapply(keys, function(k) {
    rows <- cell_markers[as.character(cell_markers[[key_col]]) == k, , drop = FALSE]
  unique(unlist(lapply(rows$geneSymbolmore1, split_genes)))
  }), keys)
}

aggregate_neg_sets_by <- function(cell_markers, key_col) {
  keys <- sort(unique(as.character(cell_markers[[key_col]])))
  setNames(lapply(keys, function(k) {
    rows <- cell_markers[as.character(cell_markers[[key_col]]) == k, , drop = FALSE]
    unique(unlist(lapply(rows$geneSymbolmore2, split_genes)))
  }), keys)
}

gene_sets_prepare_multi <- function(path_to_db_file, cell_type, sheet = "Sheet1") {
  cell_markers <- normalize_marker_columns(openxlsx::read.xlsx(path_to_db_file, sheet = sheet))
  cell_markers <- cell_markers[cell_markers$tissueType == cell_type, , drop = FALSE]
  list(
    gs_positive = aggregate_sets_by(cell_markers, "cellName"),
    gs_negative = aggregate_neg_sets_by(cell_markers, "cellName"),
    subgs_positive = aggregate_sets_by(cell_markers, "subClass"),
    subgs_negative = aggregate_neg_sets_by(cell_markers, "subClass"),
    split_parents = split_parents_from_db(cell_markers),
    cell_markers = cell_markers
  )
}

lookup_shortName <- function(marker_db, label, prefer = c("subClass", "cellName")) {
  for (col in prefer) {
    hit <- marker_db[as.character(marker_db[[col]]) == label, "shortName", drop = TRUE]
    hit <- hit[!is.na(hit) & hit != ""][1]
    if (!is.na(hit)) return(as.character(hit))
  }
  label
}

apply_multi_subclass_splits <- function(obj, mat, gs_list, marker_db) {
  for (parent in gs_list$split_parents) {
    parent_subs <- unique(as.character(marker_db$subClass[marker_db$cellName == parent]))
    subgs_pos <- gs_list$subgs_positive[intersect(names(gs_list$subgs_positive), parent_subs)]
    subgs_neg <- gs_list$subgs_negative[intersect(names(gs_list$subgs_negative), parent_subs)]
    if (!length(subgs_pos)) next
    subes.max <- sctype_score(mat, TRUE, subgs_pos, subgs_neg)
    for (cl in unique(obj$seurat_clusters[obj$cell_type == parent])) {
      bc <- rownames(obj@meta.data[obj$seurat_clusters == cl, ])
      es.cl <- sort(rowSums(subes.max[, bc, drop = FALSE]), decreasing = TRUE)
      es.cl <- es.cl[names(es.cl) %in% parent_subs]
      if (!length(es.cl)) next
      w <- names(es.cl)[1]
      idx <- obj$seurat_clusters == cl
      obj$subclass[idx] <- obj$cell_type[idx] <- w
      obj$cell_type2[idx] <- lookup_shortName(marker_db, w)
      obj$sctype.score[idx] <- format(round(es.cl[1], 1), nsmall = 1)
    }
  }
  obj
}

ScTypeAnnotationMulti <- function(obj, assay, reduction, f_marker_db, tissue, out_path,
                                  sheet = "Sheet1", multi_class_split = "TRUE") {
  lapply(c("dplyr", "Seurat", "HGNChelper", "openxlsx"), library, character.only = TRUE)
  gs_list <- gene_sets_prepare_multi(f_marker_db, tissue, sheet)
  marker_db <- gs_list$cell_markers
  sp <- gs_list$split_parents
  seurat_v5 <- isFALSE("counts" %in% names(attributes(obj[[assay]])))
  mat <- if (seurat_v5) as.matrix(obj[[assay]]$scale.data) else as.matrix(obj[[assay]]@scale.data)
  es.max <- sctype_score(mat, TRUE, gs_list$gs_positive, gs_list$gs_negative)
  cL <- do.call("rbind", lapply(unique(obj$seurat_clusters), function(cl) {
    bc <- rownames(obj@meta.data[obj$seurat_clusters == cl, ])
    es.cl <- sort(rowSums(es.max[, bc, drop = FALSE]), decreasing = TRUE)
    data.frame(cluster = cl, type = names(es.cl)[1], scores = es.cl[1], stringsAsFactors = FALSE)
  }))
  obj$cell_type <- obj$cell_type2 <- obj$subclass <- ""
  for (cl in unique(cL$cluster)) {
    ct <- cL$type[cL$cluster == cl][1]
    idx <- obj$seurat_clusters == cl
    obj$cell_type[idx] <- ct
    obj$cell_type2[idx] <- lookup_shortName(marker_db, ct, "cellName")
    obj$subclass[idx] <- if (ct %in% sp) ct else marker_db$subClass[marker_db$cellName == ct][1]
  }
  obj$cell_type2[is.na(obj$cell_type2) | !nzchar(obj$cell_type2)] <- "Unclassified"
  obj$sctype.score <- format(round(cL$scores[match(obj$seurat_clusters, cL$cluster)], 1), nsmall = 1)
  if (multi_class_split == "TRUE" && length(sp)) obj <- apply_multi_subclass_splits(obj, mat, gs_list, marker_db)
  obj$cluster_plus <- paste0("C", obj$seurat_clusters, ".", obj$cell_type2)
  emb <- obj@reductions[[reduction]]@cell.embeddings
  obj$UMAP_1 <- as.data.frame(emb)[[1]]
  obj$UMAP_2 <- as.data.frame(emb)[[2]]
  obj
}
```

Plan mode prevented writing `.R` on disk; copy this block to `../src/sctypePlus_multi.R`.