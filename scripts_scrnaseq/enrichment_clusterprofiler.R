rm(list = ls())
gc()

library(clusterProfiler)
library(msigdbr)
library(org.Mm.eg.db)
library(Seurat)
library(SeuratDisk)
library(enrichplot)
library(anndata)

setwd("/project/zzhang834/Prostate_Cancer")
# Original cell types
clusters <- c('Luminal', 'Basal', 'Luminal (Spink1+)', 'Club epithelia', 'Endothelial', 'Lymphoid', 'Macrophage', 'Mesenchymal', 'Monocytes', 'SV', 'DC')
# Epithelial cells (Luminal & Basal)
clusters <- c('Epithelial')
# note: the background genes should include all the genes to avoid bias from hvgs or cell filtering
background_genes <- read.csv(paste0("results_scrnaseq/DE_GT/DE_hvgs/background_genes.csv"), row.names = 1)
background_genes <- rownames(background_genes)

# retrive hull mark gene set
hull_mark <- msigdbr(species = "Mus musculus", category = "H") %>% dplyr::select(gs_name, gene_symbol)
# [Optional] Save the hallmark gene list
write.csv(hull_mark, file = "./dataset/hallmark_mm.csv", quote = FALSE)


use_hvgs <- T

# ------------------------------------------------------------------------------------------------------------------------------------------------------------
#
# 1. Pathway enrichment analysis/ORA: de genes & background genes, find the pathway (gene set with similar functionality) 
# that is over-representated in de-gene list. Better understand the DE gene list by summarizing into gene list, ORA (over representation analysis)
#
# ------------------------------------------------------------------------------------------------------------------------------------------------------------
for(cluster.id in clusters){
  print(cluster.id)
  print("GO ORA analysis...")
  # 1. GO ORA analysis on enriched de genes
  # compare across genotypes, including both 12wk and 18wk
  # read de gene list
  if(use_hvgs){
    de_gene_enriched <- read.csv(paste0("results_scrnaseq/DE_GT/DE_hvgs/DE_", cluster.id, "_PPC_enrich.csv"), sep = ",", row.names = 1)
    de_gene_depleted <- read.csv(paste0("results_scrnaseq/DE_GT/DE_hvgs/DE_", cluster.id, "_PPC_deplete.csv"), sep = ",", row.names = 1)
    de_gene <- rbind(de_gene_enriched, de_gene_depleted)    
  }else{
    de_gene_enriched <- read.csv(paste0("results_scrnaseq/DE_GT/DE_full/DE_", cluster.id, "_PPC_enrich.csv"), sep = ",", row.names = 1)
    de_gene_depleted <- read.csv(paste0("results_scrnaseq/DE_GT/DE_full/DE_", cluster.id, "_PPC_deplete.csv"), sep = ",", row.names = 1)
    de_gene <- rbind(de_gene_enriched, de_gene_depleted)        
  }
  
  # filter de genes by pct (already did), lfc, and pval
  selected_genes <- rownames(de_gene_enriched[(de_gene_enriched$pval_adj < 0.01) & (de_gene_enriched$log_fold > 1.0),])
  # GO over-representation analysis
  ego_enriched <- enrichGO(gene = selected_genes, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", universe = background_genes, 
                            ont = "ALL", pAdjustMethod = "BH", pvalueCutoff  = 0.05, qvalueCutoff  = 0.2, readable = TRUE)
  # save results
  if((!is.null(ego_enriched))  & (dim(ego_enriched@result)[1] != 0)){
    if(use_hvgs){
      write.table(ego_enriched@result, file = paste0("results_scrnaseq/DE_GT/ORA_hvgs/GO_ORA_", cluster.id, "_enrich.csv"), sep = "\t", quote = FALSE)
    }else{
      write.table(ego_enriched@result, file = paste0("results_scrnaseq/DE_GT/ORA_full/GO_ORA_", cluster.id, "_enrich.csv"), sep = "\t", quote = FALSE)
    }
  }

  # 2. GO ORA analysis on depleted de genes
  # TODO: the depleted gene list need to filter by pct, lc, and pval
  selected_genes <- rownames(de_gene_depleted[(de_gene_depleted$pval_adj < 0.01) & (de_gene_depleted$log_fold < -1.0),])
  # GO over-representation analysis
  ego_depleted <- enrichGO(gene = selected_genes, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", universe = background_genes, 
                            ont = "ALL", pAdjustMethod = "BH", pvalueCutoff  = 0.05, qvalueCutoff  = 0.2, readable = TRUE)
  # save results
  if((!is.null(ego_depleted)) & (dim(ego_depleted@result)[1] != 0)){
    if(use_hvgs){
      write.table(ego_depleted@result, file = paste0("results_scrnaseq/DE_GT/ORA_hvgs/GO_ORA_", cluster.id, "_deplete.csv"), sep = "\t", quote = FALSE)
    }else{
      write.table(ego_enriched@result, file = paste0("results_scrnaseq/DE_GT/ORA_full/GO_ORA_", cluster.id, "_deplete.csv"), sep = "\t", quote = FALSE)
    }
  }
}

# ------------------------------------------------------------------------------------------------------------------------------------------------------------
#
# 2. GSEA: on ranked gene, GSEA has similar purpose, ORA analysis threshold de gene list (with pval and log-fold change), 
# but the result depends heavily on threshold, GSEA use ranked list to avoid the issue, 
# NOTE: the ranked gene list should be large because already orderd (no hvgs)
#
# ------------------------------------------------------------------------------------------------------------------------------------------------------------

for(cluster.id in clusters){
  print(cluster.id)
  print("GO GSEA analysis...")
  
  # read the pvalue and log-fold change information (full gene list)
  de_gene_enriched <- read.csv(paste0("results_scrnaseq/DE_GT/DE_full/DE_", cluster.id, "_PPC_enrich.csv"), sep = ",", row.names = 1)
  de_gene_depleted <- read.csv(paste0("results_scrnaseq/DE_GT/DE_full/DE_", cluster.id, "_PPC_deplete.csv"), sep = ",", row.names = 1)
  de_gene <- rbind(de_gene_enriched, de_gene_depleted) 
  
  # two ways to rank the genes, 
  # 1. simply logfc, from upregulated (top) to downregulated (bottom)
  # 2. sign(logfc) * pvalue (significant+upregulated, non-significant, significant+downregulated)
  # rank using log_fold
  rank <- "log_fold"
  de_gene$signed_pval <- de_gene$pval_adj * sign(de_gene$log_fold)
  if(rank == "signed_pval"){
    # sort according to the signed_pval by descending order
    ranked_gene <- de_gene[order(-de_gene$signed_pval),"signed_pval"]
    names(ranked_gene) <- de_gene[order(-de_gene$signed_pval),"symbol"]
  }else{
    # sort according to the logfold change
    ranked_gene <- de_gene[order(-de_gene$log_fold),"log_fold"]
    names(ranked_gene) <- de_gene[order(-de_gene$log_fold),"symbol"]
  }
  # GO GSEA, ranked by log2FC (not p-value): https://www.biostars.org/p/375584/
  ggo <- gseGO(geneList = ranked_gene, ont = "ALL", OrgDb = org.Mm.eg.db, keyType = "SYMBOL", pvalueCutoff = 0.05, eps = 0)
  # save reults
  if(!is.null(ggo)){
    if(dim(ggo@result)[1] != 0){
      write.table(ggo@result, file = paste0("results_scrnaseq/DE_GT/GSEA/GO_GSEA_", cluster.id, ".csv"), sep = "\t", quote = FALSE)
    }
    # geneSetID <- ggo@result[1:5,"ID"]
    # # plot gsea enrichment score
    # p1 <- gseaplot2(ggo, geneSetID = geneSetID)
    # pdf(paste0("results_scrnaseq/DE_GT/GO_GSEA_", cluster.id, ".pdf"))
    # print(p1)
    # dev.off()
    }

  # 4. HM GSEA analysis on ranked gene
  print("Hull mark gene GSEA analysis...")
  # GSEA analysis, use the same ranked_gene
  ghullmark <- GSEA(geneList = ranked_gene, TERM2GENE = hull_mark)
  if(!is.null(ghullmark)){
    if(dim(ghullmark@result)[1] != 0){
      write.table(ghullmark@result, file = paste0("results_scrnaseq/DE_GT/GSEA/HM_GSEA_", cluster.id, ".csv"), sep = "\t", quote = FALSE)
    }
    # geneSetID <- ghullmark@result[1:5,"ID"]
    # # plot gsea enrichment score
    # p1 <- gseaplot2(ghullmark, geneSetID = geneSetID)
    # pdf(paste0("results_scrnaseq/DE_GT/HM_GSEA_", cluster.id, ".pdf"))
    # print(p1)
    # dev.off()
      
    }
}


# ------------------------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------------------------
# Only on the Tff3+ Luminal cells
# ------------------------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------------------------

print("GO ORA analysis...")
# 1. GO ORA analysis on enriched de genes
# compare across genotypes, including both 12wk and 18wk
# read de gene list
de_gene_enriched <- read.csv(paste0("results_scrnaseq/DE_CT/DE_epi_subtype_enrich.csv"), sep = ",", row.names = 1)
de_gene_depleted <- read.csv(paste0("results_scrnaseq/DE_CT/DE_epi_subtype_deplete.csv"), sep = ",", row.names = 1)
de_gene <- rbind(de_gene_enriched, de_gene_depleted)    

# filter de genes by pct (already did), lfc, and pval
selected_genes <- rownames(de_gene_enriched[(de_gene_enriched$pval_adj < 0.01) & (de_gene_enriched$log_fold > 1.0),])
# GO over-representation analysis
ego_enriched <- enrichGO(gene = selected_genes, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", universe = background_genes, 
                         ont = "ALL", pAdjustMethod = "BH", pvalueCutoff  = 0.05, qvalueCutoff  = 0.2, readable = TRUE)
# save results
if((!is.null(ego_enriched))  & (dim(ego_enriched@result)[1] != 0)){
  write.table(ego_enriched@result, file = paste0("results_scrnaseq/DE_CT/GO_ORA_epi_subtype_enrich.csv"), sep = "\t", quote = FALSE)
}

# 2. GO ORA analysis on depleted de genes
selected_genes <- rownames(de_gene_depleted[(de_gene_depleted$pval_adj < 0.01) & (de_gene_depleted$log_fold < -1.0),])
# GO over-representation analysis
ego_depleted <- enrichGO(gene = selected_genes, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", universe = background_genes, 
                         ont = "ALL", pAdjustMethod = "BH", pvalueCutoff  = 0.05, qvalueCutoff  = 0.2, readable = TRUE)
# save results
if((!is.null(ego_depleted)) & (dim(ego_depleted@result)[1] != 0)){
  write.table(ego_depleted@result, file = paste0("results_scrnaseq/DE_CT/GO_ORA_epi_subtype_deplete.csv"), sep = "\t", quote = FALSE)
}

de_gene <- read.csv(paste0("results_scrnaseq/DE_CT/DE_epi_subtype_full.csv"), sep = ",", row.names = 1)
print("GO GSEA analysis...")

# two ways to rank the genes, 
# 1. simply logfc, from upregulated (top) to downregulated (bottom)
# 2. sign(logfc) * pvalue (significant+upregulated, non-significant, significant+downregulated)
# rank using log_fold
rank <- "log_fold"
de_gene$signed_pval <- de_gene$pval_adj * sign(de_gene$log_fold)
if(rank == "signed_pval"){
  # sort according to the signed_pval by descending order
  ranked_gene <- de_gene[order(-de_gene$signed_pval),"signed_pval"]
  names(ranked_gene) <- de_gene[order(-de_gene$signed_pval),"symbol"]
}else{
  # sort according to the logfold change
  ranked_gene <- de_gene[order(-de_gene$log_fold),"log_fold"]
  names(ranked_gene) <- de_gene[order(-de_gene$log_fold),"symbol"]
}
# GO GSEA, ranked by log2FC (not p-value): https://www.biostars.org/p/375584/
ggo <- gseGO(geneList = ranked_gene, ont = "ALL", OrgDb = org.Mm.eg.db, keyType = "SYMBOL", pvalueCutoff = 0.05, eps = 0)
# save reults
if(!is.null(ggo)){
  if(dim(ggo@result)[1] != 0){
    write.table(ggo@result, file = paste0("results_scrnaseq/DE_CT/GO_GSEA_epi_subtype.csv"), sep = "\t", quote = FALSE)
  }
  # geneSetID <- ggo@result[1:5,"ID"]
  # # plot gsea enrichment score
  # p1 <- gseaplot2(ggo, geneSetID = geneSetID)
  # pdf(paste0("results_scrnaseq/DE_GT/GO_GSEA_", cluster.id, ".pdf"))
  # print(p1)
  # dev.off()
}

# 4. HM GSEA analysis on ranked gene
print("Hull mark gene GSEA analysis...")
# GSEA analysis, use the same ranked_gene
ghullmark <- GSEA(geneList = ranked_gene, TERM2GENE = hull_mark)
if(!is.null(ghullmark)){
  if(dim(ghullmark@result)[1] != 0){
    write.table(ghullmark@result, file = paste0("results_scrnaseq/DE_CT/HM_GSEA_epi_subtype.csv"), sep = "\t", quote = FALSE)
  }
  # geneSetID <- ghullmark@result[1:5,"ID"]
  # # plot gsea enrichment score
  # p1 <- gseaplot2(ghullmark, geneSetID = geneSetID)
  # pdf(paste0("results_scrnaseq/DE_GT/HM_GSEA_", cluster.id, ".pdf"))
  # print(p1)
  # dev.off()
  
}


