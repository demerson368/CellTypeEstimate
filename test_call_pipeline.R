---
  title: "Excavation of CellTypeEstimate"
author: "Daniel J Emerson"
date: "2026-06-19"
output: html_document
---

library(Seurat)
library(dplyr)
library(stringr)
#library(this.path)
library(GetoptLong)
#install.packages("HGNChelper")
library(HGNChelper)
library(readxl)
#install.packages("openxlsx")
library(openxlsx)


path <- "/research/groups/mackgrp/home/demerson/CellTypeEstimate"
fpath <- paste0(path, '/src/')
r_source <- list.files(fpath, recursive = T, full.names = T, pattern = ".R")
invisible(lapply(r_source, source))

db_path <- paste0(path, '/db')

db <- 'Yao_et_al_mouse_format_addendum'
tissue <- 'Brain'
assay <- 'SCT'
sheet <- 'subsclass_immune' #'Sheet1' #'Sheet2'

title <- ''
reduction <- 'umap'
groupby <- 'seurat_clusters,cell_type,cell_type2'

outdir <- './'
plot <- TRUE
cluster_file_name <- ''

#GetoptLong(
#  "rds=s",         "rds file path",
#  "assay=s",       "obj type",
#  "db=s",          "marker db",
#  "tissue=s",      "tissue name",
#  "plot",          "plot",
#  "title=s",       "title name in plot",
#  "reduction=s",   "reduction in plot",
#  "groupby=s",     "group in plot",
#  "cf=s",     "extra label for celltype label output"
#)

# set db
f_db <- paste0(db_path, '/', db, '.xlsx')
if (!file.exists(f_db)){
  print('[ERROR] The db file does not exists!')
  print(f_db)
  quit()
}

print('[INFO] Reading .rds data ...')
rds <- '/research/groups/mackgrp/home/common/Analysis/seqData.Tuyu/RABV_scRNAseq_20260126/Dan_Emerson_analysis/Merged_Hua_X10X11X12/integrated_X10_X11_X12.rds'
seu <- readRDS(rds)
seu <- as(object = seu, Class = "Seurat")

print('[INFO] Calculate scale data ...')
DefaultAssay(seu) <- assay


#seu <- ScTypeAnnotation(seu, assay, reduction, f_db, tissue, outdir,sheet=sheet)
obj <- seu
f_marker_db <- f_db
lapply(c("dplyr","Seurat","HGNChelper"), library, character.only = T)

#gs_list <- gene_sets_prepare(f_marker_db, tissue,sheet=sheet)
cell_type <- tissue
cell_markers = openxlsx::read.xlsx(f_marker_db,sheet=sheet)
cell_markers = cell_markers[cell_markers$tissueType == cell_type,]
cell_markers$geneSymbolmore1 = gsub(" ","",cell_markers$geneSymbolmore1); cell_markers$geneSymbolmore2 = gsub(" ","",cell_markers$geneSymbolmore2)


# correct gene symbols from the given DB (up-genes)
cell_markers$geneSymbolmore1 = sapply(1:nrow(cell_markers), function(i){
  
  markers_all = gsub(" ", "", unlist(strsplit(cell_markers$geneSymbolmore1[i],",")))
  markers_all = toupper(markers_all[markers_all != "NA" & markers_all != ""])
  markers_all = sort(markers_all)
  
  if(length(markers_all) > 0){
    markers_all = unique(na.omit(checkGeneSymbols(markers_all)$Suggested.Symbol))
    paste0(markers_all, collapse=",")
  } else {
    ""
  }
})

cell_markers$geneSymbolmore2 = sapply(1:nrow(cell_markers), function(i){
  
  markers_all = gsub(" ", "", unlist(strsplit(cell_markers$geneSymbolmore2[i],",")))
  markers_all = toupper(markers_all[markers_all != "NA" & markers_all != ""])
  markers_all = sort(markers_all)
  
  if(length(markers_all) > 0){
    markers_all = unique(na.omit(checkGeneSymbols(markers_all)$Suggested.Symbol))
    paste0(markers_all, collapse=",")
  } else {
    ""
  }
})

cell_markers$geneSymbolmore1 = gsub("///",",",cell_markers$geneSymbolmore1);cell_markers$geneSymbolmore1 = gsub(" ","",cell_markers$geneSymbolmore1)
cell_markers$geneSymbolmore2 = gsub("///",",",cell_markers$geneSymbolmore2);cell_markers$geneSymbolmore2 = gsub(" ","",cell_markers$geneSymbolmore2)

gs = lapply(1:nrow(cell_markers), function(j) gsub(" ","",unlist(strsplit(toString(cell_markers$geneSymbolmore1[j]),",")))); names(gs) = cell_markers$cellName
gs2 = lapply(1:nrow(cell_markers), function(j) gsub(" ","",unlist(strsplit(toString(cell_markers$geneSymbolmore2[j]),",")))); names(gs2) = cell_markers$cellName

gs_list <- list(gs_positive = gs, gs_negative = gs2)

seurat_package_v5 <- isFALSE('counts' %in% names(attributes(obj[[assay]])));
print(sprintf("Seurat object %s is used", ifelse(seurat_package_v5, "v5", "v4")))


# extract scaled scRNA-seq matrix
scRNAseqData_scaled <- if (seurat_package_v5) as.matrix(obj[[assay]]$scale.data) else as.matrix(obj[[assay]]@scale.data)


#es.max = sctype_score(scRNAseqData = scRNAseqData_scaled, scaled = TRUE, gs = gs_list$gs_positive, gs2 = gs_list$gs_negative)
#sctype_score <- function(scRNAseqData, scaled = !0, gs, gs2 = NULL, gene_names_to_uppercase = !0, ...)


scaled = TRUE
gs = gs_list$gs_positive
gs2 = gs_list$gs_negative
gene_names_to_uppercase = !0
scRNAseqData = scRNAseqData_scaled

if(!is.matrix(scRNAseqData)){
  warning("scRNAseqData doesn't seem to be a matrix")
} else {
  if(sum(dim(scRNAseqData))==0){
    warning("The dimension of input scRNAseqData matrix equals to 0, is it an empty matrix?")
  }
}


# marker sensitivity
marker_stat = sort(table(unlist(gs)), decreasing = T);
marker_sensitivity = data.frame(score_marker_sensitivity = scales::rescale(as.numeric(marker_stat), to = c(0,1), from = c(length(gs),1)),
                                gene_ = names(marker_stat), stringsAsFactors = !1)


# convert gene names to Uppercase
if(gene_names_to_uppercase){
  rownames(scRNAseqData) = toupper(rownames(scRNAseqData));
}

# subselect genes only found in data
names_gs_cp = names(gs); names_gs_2_cp = names(gs2);
gs = lapply(1:length(gs), function(d_){
  GeneIndToKeep = rownames(scRNAseqData) %in% as.character(gs[[d_]]); rownames(scRNAseqData)[GeneIndToKeep]})
gs2 = lapply(1:length(gs2), function(d_){
  GeneIndToKeep = rownames(scRNAseqData) %in% as.character(gs2[[d_]]); rownames(scRNAseqData)[GeneIndToKeep]})
names(gs) = names_gs_cp; names(gs2) = names_gs_2_cp;
cell_markers_genes_score = marker_sensitivity[marker_sensitivity$gene_ %in% unique(unlist(gs)),]

# z-scale if not
if(!scaled) Z <- t(scale(t(scRNAseqData))) else Z <- scRNAseqData

# multiple by marker sensitivity
for(jj in 1:nrow(cell_markers_genes_score)){
  Z[cell_markers_genes_score[jj,"gene_"], ] = Z[cell_markers_genes_score[jj,"gene_"], ] * cell_markers_genes_score[jj, "score_marker_sensitivity"]
}

# subselect only with marker genes
Z = Z[unique(c(unlist(gs),unlist(gs2))), ]

# combine scores
es = do.call("rbind", lapply(names(gs), function(gss_){
  sapply(1:ncol(Z), function(j) {
    gs_z = Z[gs[[gss_]], j]; gz_2 = Z[gs2[[gss_]], j] * -1
    sum_t1 = (sum(gs_z) / sqrt(length(gs_z))); sum_t2 = sum(gz_2) / sqrt(length(gz_2));
    if(is.na(sum_t2)){
      sum_t2 = 0;
    }
    sum_t1 + sum_t2
  })
}))

dimnames(es) = list(names(gs), colnames(Z))
es.max <- es[!apply(is.na(es) | es == "", 1, all),] # remove na rows


# merge by cluster
cL_resutls = do.call("rbind", lapply(unique(obj$seurat_clusters), function(cl){
  es.max.cl = sort(rowSums(es.max[ ,rownames(obj@meta.data[obj$seurat_clusters==cl, ])]), decreasing = !0)
  head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl, ncells = sum(obj$seurat_clusters==cl)), 10)
}))

sctype_scores = cL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)

sctype_scores_df <- as.data.frame(sctype_scores)
sctype_scores_df$cell_type <- rownames(sctype_scores_df)

##-- 3. UMAP
# cell types on UMAP plot
obj$cell_type = ""
obj$cell_type2 = ""
marker_db <- read_excel(f_marker_db,sheet=sheet)
for(j in unique(sctype_scores$cluster)){
  # add cell type
  celltype = as.character(sctype_scores$type[sctype_scores$cluster==j][1])
  obj$cell_type[obj$seurat_clusters == j] = celltype
  
  # add cell type short name (shortName) -- 'cell_type2'
  shortname = as.character(marker_db$shortName[marker_db$cellName==celltype][1])
  obj$cell_type2[obj$cell_type == celltype] = shortname
  
  # add cell type 'shortName2' -- 'cell_type3' (for v3)
  #shortname2 = as.character(marker_db$shortName2[marker_db$cellName==celltype][1])
  #obj$cell_type3[obj$cell_type == celltype] = shortname2
}

obj$cell_type2[is.na(obj$cell_type2)] <- 'Unclassified'
# v3.1
obj$cluster_plus <- paste0('C', obj$seurat_clusters, '.', obj$cell_type2)
obj$sctype.score <- sctype_scores$scores[match(obj$seurat_clusters, sctype_scores$cluster)]
obj$sctype.score <- format(round(obj$sctype.score, 1), nsmall = 1)

# 
obj$UMAP_1 <- as.data.frame(obj@reductions[[reduction]]@cell.embeddings)[[1]]
obj$UMAP_2 <- as.data.frame(obj@reductions[[reduction]]@cell.embeddings)[[2]]


