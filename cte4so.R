#!/usr/bin/env Rscript
# Dan Emerson
# v0.2

library(Seurat)
library(dplyr)
library(stringr)
#library(this.path)
library(GetoptLong)

options(show.error.locations = TRUE)


#path <- dirname(this.path())
path <- "/research/groups/mackgrp/home/demerson/CellTypeEstimate"
fpath <- paste0(path, '/src/')
r_source <- list.files(fpath, recursive = T, full.names = T, pattern = ".R")
invisible(lapply(r_source, source))

db_path <- paste0(path, '/db')

db <- 'hsFB'
tissue <- 'Brain'
assay <- 'SCT'
sheet <- 'subsclass_immune' #'Sheet1' #'Sheet2'
#one_class_split <- 'TRUE'  #default split singular class into subclass and replace 
overwrite <- 'TRUE' #'FALSE'
class_split <- 'TRUE' 

title <- ''
reduction <- 'umap'
groupby <- 'seurat_clusters,cell_type,cell_type2'

outdir <- './'
plot <- TRUE
cluster_file_name <- ''


print("out_celltype")

GetoptLong(
    "rds=s",         "rds file path",
    "assay=s",       "obj type",
    "db=s",          "marker db",
    "tissue=s",      "tissue name",
    "plot",          "plot",
    "title=s",       "title name in plot",
    "reduction=s",   "reduction in plot",
    "groupby=s",     "group in plot",
    "cf=s",     "extra label for celltype label output",
    "sheet=s",       "sheet with biomarkers",
    "class_split=s", "whether using singular subclass to replace specific class",
    "overwrite=s",      "whether to overwrite input file in addition to *txt celltype output"
)

# set db
f_db <- paste0(db_path, '/', db, '.xlsx')
if (!file.exists(f_db)){
    print('[ERROR] The db file does not exists!')
    print(f_db)
    quit()
}

print('[INFO] Reading .rds data ...')
seu <- readRDS(rds)
seu <- as(object = seu, Class = "Seurat")

print('[INFO] Calculate scale data ...')
DefaultAssay(seu) <- assay

print('[INFO] Annotating cell type ...')
seu <- ScTypeAnnotation(seu, assay, reduction, f_db, tissue, outdir,sheet=sheet,one_class_split = class_split)
#seu <- ScTypeAnnotationMulti(seu, assay, reduction, f_db, tissue, outdir, sheet = sheet,multi_class_split = class_split)

# write metadata
metadata <- as.data.frame(seu@meta.data)
write.table(metadata, file = paste0(outdir, paste0(cf,"_metaData.cellType.xls")), sep="\t", quote=F, col.names = NA)


# create cluster_cellType file
record_anno <- unique(metadata[,c('seurat_clusters', 'cell_type', 'cell_type2', 'sctype.score')])
if ('cluster_plus' %in% colnames(metadata)){
    record_anno <- unique(metadata[,c('seurat_clusters', 'cell_type', 'cell_type2', 'cluster_plus', 'sctype.score')])
}
record_anno <- record_anno[order(record_anno$sctype.score, decreasing=TRUE),]
#write.table(record_anno, file = paste0(outdir, paste0(cf,"_cluster_cellType.xls")), sep="\t", quote=F, row.names = F)

outdir <- substr(rds, 1, nchar(rds) - 4)
file <- paste0(outdir, paste0(cf,"_cluster_cellType.xls"))
print(file)

write.table(record_anno, file = file, sep="\t", quote=F, row.names = F)

file <- paste0(outdir, paste0(cf,"_cellType.txt"))
write.table(
  seu@meta.data["cell_type"],
  file = file,
  sep = "\t",
  quote = FALSE,
  col.names = NA   # keeps barcode + cell_type header
)

# Do not save annotated object back to input .rds — spatial pipeline uses cellType.txt in assemble_loupe.
if (overwrite  == 'TRUE') {
     saveRDS(seu, rds)
}

# plot
#if (plot){
#    groupset <- str_split(groupby, ',')[[1]]
#    for (group in groupset){
#        p <- CustomizedPlotUMAP(obj=seu, title=title, reduction=reduction, group_by=group, label=TRUE)
#        ggsave(paste0(outdir, '/umap.', group, '.', reduction, '.pdf'), width = 6, height = 4.5)
#    }
#}














