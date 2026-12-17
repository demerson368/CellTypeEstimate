# Hua Sun
# Edited original 'ScType' codes (https://github.com/IanevskiAleksandr/sc-type)
# v3.2 2024-07-26 (Updated to support Seurat v4 & v5)


library(dplyr)
library(HGNChelper)
library(readxl)




## gene_sets_prepare
gene_sets_prepare <- function(path_to_db_file, cell_type, sheet="Sheet1"){
    cell_markers = openxlsx::read.xlsx(path_to_db_file,sheet=sheet)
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
    
    # correct gene symbols from the given DB (down-genes)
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
    subgs = lapply(1:nrow(cell_markers), function(j) gsub(" ","",unlist(strsplit(toString(cell_markers$geneSymbolmore1[j]),",")))); names(subgs) = cell_markers$subClass
    subgs2 = lapply(1:nrow(cell_markers), function(j) gsub(" ","",unlist(strsplit(toString(cell_markers$geneSymbolmore2[j]),",")))); names(subgs2) = cell_markers$subClass

    list(gs_positive = gs, gs_negative = gs2, subgs_positive = subgs,subgs_negative=subgs2)
}




## 'sctype_score'
sctype_score <- function(scRNAseqData, scaled = !0, gs, gs2 = NULL, gene_names_to_uppercase = !0, ...){
    # check input matrix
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
    
    es.max
}




## CellType Anno SCType
ScTypeAnnotation <- function(obj, assay, reduction, f_marker_db, tissue, out_path,sheet="Sheet1",one_class_split = 'TRUE')
{
    #Note: one_sublass_split used if subdividing only one class into subclass.  Used to replace one class with subclass
    #      e.g. replace immune with microglia, lymphoid, etc.  Must have subclass with same labels except one class	

    ##-- 1. Loding DB
    # load libraries
    lapply(c("dplyr","Seurat","HGNChelper"), library, character.only = T)
    
    # DB file
    if (f_marker_db == ''){
        # default
        f_marker_db <- "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_full.xlsx"
    }
    
    print(f_marker_db)
    
    # prepare gene sets
    gs_list <- gene_sets_prepare(f_marker_db, tissue,sheet=sheet)

    # //-------- 2024-07-26
    # check Seurat object version (scRNA-seq matrix extracted differently in Seurat v4/v5)
    seurat_package_v5 <- isFALSE('counts' %in% names(attributes(obj[[assay]])));
    print(sprintf("Seurat object %s is used", ifelse(seurat_package_v5, "v5", "v4")))

    # extract scaled scRNA-seq matrix
    scRNAseqData_scaled <- if (seurat_package_v5) as.matrix(obj[[assay]]$scale.data) else as.matrix(obj[[assay]]@scale.data)
    # --------//

    ##-- 2. Annotation cell types
    # get cell-type by cell matrix

    print("es.max calc")
    es.max = sctype_score(scRNAseqData = scRNAseqData_scaled, scaled = TRUE, gs = gs_list$gs_positive, gs2 = gs_list$gs_negative)
    # testing code (the results same as @scale.data, but counts will take long time due to z-score calculation)
    #count.data <- as.data.frame(obj[[assay]]@counts)
    #es.max = sctype_score(scRNAseqData = count.data, scaled = FALSE, gs = gs_list$gs_positive, gs2 = gs_list$gs_negative)

    es.max_df <- as.data.frame(es.max)
    es.max_df$cell_type <- rownames(es.max_df)

    #print("writing es_max_sctype_scores.txt")
    #write.table(
    #    es.max_df,
    #    file      = "es_max_sctype_scores.txt",
    #    sep       = "\t",
    #    quote     = FALSE,
    #   row.names = FALSE
    #)

    # merge by cluster
    print("cL_resutls")
    cL_resutls = do.call("rbind", lapply(unique(obj$seurat_clusters), function(cl){
        es.max.cl = sort(rowSums(es.max[ ,rownames(obj@meta.data[obj$seurat_clusters==cl, ])]), decreasing = !0)
        head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl, ncells = sum(obj$seurat_clusters==cl)), 10)
    }))
    sctype_scores = cL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)  

    sctype_scores_df <- as.data.frame(sctype_scores)
    sctype_scores_df$cell_type <- rownames(sctype_scores_df)

    #print("writing sctype_scores.txt")
    #write.table(
    #    sctype_scores_df,
    #    file      = "sctype_scores.txt",
    #    sep       = "\t",
    #    quote     = FALSE,
    #   row.names = FALSE
    #)

    



    # set low-confident (low ScType score) clusters to "unknown"
    #sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells/4] = "Unclassified"
    #sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < 100] = "Unclassified" #why 100 hardcoded?
    

    print(sctype_scores[,1:3])


    ##-- 3. UMAP
    # cell types on UMAP plot
    obj$cell_type = ""
    obj$cell_type2 = ""
    obj$subclass = ""
    marker_db <- read_excel(f_marker_db,sheet=sheet)
    for(j in unique(sctype_scores$cluster)){
        # add cell type
        celltype = as.character(sctype_scores$type[sctype_scores$cluster==j][1])
        obj$cell_type[obj$seurat_clusters == j] = celltype
        
        # add cell type short name (shortName) -- 'cell_type2'
        shortname = as.character(marker_db$shortName[marker_db$cellName==celltype][1])
        obj$cell_type2[obj$cell_type == celltype] = shortname

	# add cell type 'shortName2' -- 'cell_type3' (for v3)
        subclass = as.character(marker_db[marker_db$cellName == celltype,]$subClass[1])
        obj$subclass[obj$cell_type == celltype] = subclass
    }

    obj$cell_type2[is.na(obj$cell_type2)] <- 'Unclassified'
    # v3.1
    obj$cluster_plus <- paste0('C', obj$seurat_clusters, '.', obj$cell_type2)
    obj$sctype.score <- sctype_scores$scores[match(obj$seurat_clusters, sctype_scores$cluster)]
    obj$sctype.score <- format(round(obj$sctype.score, 1), nsmall = 1)

    print("mismatches")
    #focus on splitting immune into subclass
    mismatches <- obj@meta.data[obj@meta.data$cell_type != obj@meta.data$subclass, ]

    #testing ... remove code below.  No integration of celltype and subtype into common shared category
    #mismatch involves design wherein only one category (e.g. immune) is split into subClass (e.g. microglia)
    if (one_class_split != 'TRUE'){
	print("NOT replacing singular class with subClass")
        mismatches <- NULL
    }

    original_celltypes <- unique(obj$cell_type)

    if (length(mismatches) > 0) {
	print("subes.max")
        subes.max = sctype_score(scRNAseqData = scRNAseqData_scaled, scaled = TRUE, gs = gs_list$subgs_positive, gs2 = gs_list$subgs_negative)
        subes.max_df <- as.data.frame(subes.max)
        subes.max_df$cell_type <- rownames(subes.max_df)
   
        subcL_resutls = do.call("rbind", lapply(unique(obj$seurat_clusters), function(cl){
        subes.max.cl = sort(rowSums(subes.max[ ,rownames(obj@meta.data[obj$seurat_clusters==cl, ])]), decreasing = !0)
            head(data.frame(cluster = cl, type = names(subes.max.cl), scores = subes.max.cl, ncells = sum(obj$seurat_clusters==cl)), 10)
        }))

	print("subsctype_scores")
        subsctype_scores = subcL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)

        subsctype_scores_df <- as.data.frame(subsctype_scores)
        subsctype_scores_df$cell_type <- rownames(subsctype_scores_df)
  
        for(j in unique(subsctype_scores$cluster)){
            # add cell type possibly both super and subclass
	    print("subsctype_scores$cluster")
	    print(unique(subsctype_scores$cluster))
            cell_type_test = as.character(subsctype_scores$type[subsctype_scores$cluster==j][1])
    
            #only replace certain supertypes where we specified subclass
            #if (!(cell_type_test %in%  unique(obj$cell_type))){
	    if (!(cell_type_test %in% original_celltypes)){
		print("original_celltypes:")
	        print(original_celltypes)
		print("redo assignment to cell_type based on subclass: ")
	        print(cell_type_test)

                obj$subclass[obj$seurat_clusters == j] = cell_type_test
                subclass_barcodes = rownames(obj@meta.data[obj@meta.data$subclass == cell_type_test, ])
                replacement_barcodes = rownames(mismatches)[rownames(mismatches) %in% subclass_barcodes]
		print("corresponding main cell_type:")
		#print(unique(obj$cell_type[replacement_barcodes]))
                print(marker_db$cellName[match(cell_type_test, marker_db$subClass)])
		obj$cell_type[replacement_barcodes] = cell_type_test
            }
        }
   
    }


    obj$UMAP_1 <- as.data.frame(obj@reductions[[reduction]]@cell.embeddings)[[1]]
    obj$UMAP_2 <- as.data.frame(obj@reductions[[reduction]]@cell.embeddings)[[2]]

    return(obj)
}




## Auto detect tissue: Guess tissue type from seurat data
auto_detect_tissue_type <- function(path_to_db_file, seuratObject, scaled, assay = "RNA", ...){
  
  # get all tissue types in DB
    db_read = openxlsx::read.xlsx(path_to_db_file); tissues_ = unique(db_read$tissueType); result_ = c()
    
    for(tissue in tissues_){ print(paste0("Checking...", tissue));
        
    # prepare gene sets
    gs_list = gene_sets_prepare(path_to_db_file, tissue);
    
    # prepare obj
    if(scaled){
      obj = as.matrix(seuratObject[[assay]]@scale.data)
    } else {
      obj = as.matrix(seuratObject[[assay]]@counts)
    }
                            
    es.max = sctype_score(scRNAseqData = obj, scaled = scaled, gs = gs_list$gs_positive, gs2 = gs_list$gs_negative, 
                          marker_sensitivity = gs_list$marker_sensitivity, verbose=!0);
  
    cL_resutls = do.call("rbind", lapply(unique(seuratObject@meta.data$seurat_clusters), function(cl){
        es.max.cl = sort(rowSums(es.max[ ,rownames(seuratObject@meta.data[seuratObject@meta.data$seurat_clusters==cl, ])]), decreasing = !0)
        head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl), 10)
    }))
                          
    dt_out = cL_resutls %>% group_by(cluster) %>% top_n(n = 1)
    
    # return mean score for tissue
    result_ = rbind(result_, data.frame(tissue = tissue, score = mean(dt_out$scores)))
  }
  
  # order by mean score
  result_ = result_[order(-result_$score),]
  
  # plot 
  barplot(height=result_$score, names=result_$tissue, col=rgb(0.8,0.1,0.1,0.6),
          xlab="Tissue", ylab="Summary score",  main="The higher summary score, the more likely tissue type is")
  
  result_
}




## AutoDetect_Tissue
AutoDetect_Tissue <- function(obj, out_path)
{
    marker_db <- "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_full.xlsx"

    # guess a tissue type
    tissue_guess = auto_detect_tissue_type(path_to_db_file = marker_db, scRNAseqData = obj[["SCT"]]@scale.data, scaled = TRUE)
    tissue_guess
}






