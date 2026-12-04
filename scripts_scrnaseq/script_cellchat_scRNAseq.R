rm(list=ls())
gc()

library(CellChat)
library(patchwork)
library(reticulate)
# NOTE: specify the python that is used
use_python("/localscratch/ziqi/mamba_envs/baseml/bin/python")
library(anndata)
options(stringsAsFactors = FALSE)
setwd("/project/zzhang834/Prostate_Cancer/")


# -------------------------------------- Set up the CellChat object for scRNA-seq dataset --------------------------
# read in the annotated intact scRNA-seq dataset
adata.intact <- read_h5ad("dataset/data_scrnaseq/seurat_integration/adata_intact_seurat_lt_correct.h5ad")
# read in the raw count matrix
counts.intact <- Matrix::readMM("dataset/data_scrnaseq/data/qc_data/X_intact.mtx")
counts.intact <- as(t(as.matrix(counts.intact)), "dgCMatrix")
colnames(counts.intact) <- rownames(adata.intact$obs)
rownames(counts.intact) <- rownames(adata.intact$var)
meta.intact <- adata.intact$obs
# change Luminal (Tff3+) and Luminal (Spink1+) into Luminal
meta.intact[meta.intact[["annot.level1"]] == "Luminal (Spink1+)", "annot.level1"] = "Luminal"
meta.intact[meta.intact[["annot.level1"]] == "Luminal (Tff3+)", "annot.level1"] = "Luminal"

# normalize the raw count data
counts.intact.norm <- CellChat::normalizeData(counts.intact)
# [Needed?] remove SV cells 
counts.intact.norm <- counts.intact.norm[, meta.intact$annot.level1 != "SV"]
meta.intact <- meta.intact[colnames(counts.intact.norm),]

# separate the count matrix into different samples
counts.M1417_PP12 <- counts.intact.norm[, as.vector(meta.intact["sample"] == "M1417-PP12")]
counts.M1436_PPC12 <- counts.intact.norm[, as.vector(meta.intact["sample"] == "M1436-PPC12")]
counts.M1416_PP18 <- counts.intact.norm[, as.vector(meta.intact["sample"] == "M1416-PP18")]
counts.M1437_PPC18 <- counts.intact.norm[, as.vector(meta.intact["sample"] == "M1437-PPC18")]

# update the columns of meta.intact
meta.M1417_PP12 <- data.frame(samples = factor(as.character(meta.intact[meta.intact["sample"] == "M1417-PP12", "sample"])), 
                              annot = factor(as.character(meta.intact[meta.intact["sample"] == "M1417-PP12", "annot.level1"])), 
                              row.names = rownames(meta.intact[meta.intact["sample"] == "M1417-PP12", ]))
meta.M1436_PPC12 <- data.frame(samples = factor(as.character(meta.intact[meta.intact["sample"] == "M1436-PPC12", "sample"])), 
                              annot = factor(as.character(meta.intact[meta.intact["sample"] == "M1436-PPC12", "annot.level1"])), 
                              row.names = rownames(meta.intact[meta.intact["sample"] == "M1436-PPC12", ]))
meta.M1416_PP18 <- data.frame(samples = factor(as.character(meta.intact[meta.intact["sample"] == "M1416-PP18", "sample"])), 
                              annot = factor(as.character(meta.intact[meta.intact["sample"] == "M1416-PP18", "annot.level1"])), 
                              row.names = rownames(meta.intact[meta.intact["sample"] == "M1416-PP18", ]))
meta.M1437_PPC18 <- data.frame(samples = factor(as.character(meta.intact[meta.intact["sample"] == "M1437-PPC18", "sample"])), 
                              annot = factor(as.character(meta.intact[meta.intact["sample"] == "M1437-PPC18", "annot.level1"])), 
                              row.names = rownames(meta.intact[meta.intact["sample"] == "M1437-PPC18", ]))

# create cellchat
cellchat.M1417_PP12 <- createCellChat(object = counts.M1417_PP12, meta = meta.M1417_PP12, group.by = "annot")
cellchat.M1416_PP18 <- createCellChat(object = counts.M1416_PP18, meta = meta.M1416_PP18, group.by = "annot")
cellchat.M1436_PPC12 <- createCellChat(object = counts.M1436_PPC12, meta = meta.M1436_PPC12, group.by = "annot")
cellchat.M1437_PPC18 <- createCellChat(object = counts.M1437_PPC18, meta = meta.M1437_PPC18, group.by = "annot")
cellchat.list <- list("PP12" = cellchat.M1417_PP12, "PP18" = cellchat.M1416_PP18, "PPC12" = cellchat.M1436_PPC12, "PPC18" = cellchat.M1437_PPC18) 

# CellChatDB is a manually curated database of literature-supported ligand-receptor interactions in both human and mouse. 
# CellChatDB in mouse contains 2,021 validated molecular interactions, including 60% of secrete autocrine/paracrine signaling interactions, 
# 21% of extracellular matrix (ECM)-receptor interactions and 19% of cell-cell contact interactions.
CellChatDB <- CellChatDB.mouse
# showDatabaseCategory(CellChatDB)
# optional: select sub-set of CellChatDB
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") 


for(sample in names(cellchat.list)){
  cellchat <- cellchat.list[[sample]]
  cellchat@DB <- CellChatDB.use
  # subset the expression data of signaling genes for saving computation cost
  cellchat <- subsetData(cellchat)
  # do parallel
  # future::plan("multisession", workers = 4)
  # construct CCI using over-expression of ligand & target
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  # Compute the communication probability and infer cellular communication network
  # cellchat <- computeCommunProb(cellchat, type =  "truncatedMean", trim = 0.1, population.size = TRUE)
  cellchat <- computeCommunProb(cellchat)
  # Filter out the cell-cell communication if there are only few number of cells in certain cell groups
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  # compute signal pathway
  cellchat <- computeCommunProbPathway(cellchat)
  # visualization
  cellchat <- aggregateNet(cellchat)
  # save cellchat object
  saveRDS(cellchat, file = paste0("results_scrnaseq/results_cellchat/cellchat_", sample, ".rds"))
  # Extract the inferred cellular communication network as a data frame
  cci <- subsetCommunication(cellchat)
  # Extract the inferred interacting pathway
  cciP <- subsetCommunication(cellchat, slot.name = "netP")
  write.table(cci, paste0("results_scrnaseq/results_cellchat/cci_", sample, ".csv"), sep = ",", quote = F)
  write.table(cciP, paste0("results_scrnaseq/results_cellchat/cciP_", sample, ".csv"), sep = ",", quote = F)
}


# ------------------------------------------- Comparison across conditions -----------------------------------------------
res_dir <- "results_scrnaseq/results_cellchat/"
cellchat.pp <- readRDS(paste0(res_dir, "cellchat_PP12.rds"))
cellchat.ppc <- readRDS(paste0(res_dir, "cellchat_PPC12.rds"))
cellchat.pp <- netAnalysis_computeCentrality(cellchat.pp, slot.name = "netP")
cellchat.ppc <- netAnalysis_computeCentrality(cellchat.ppc, slot.name = "netP")
object.list <- list(PP = cellchat.pp, PPC = cellchat.ppc)
cellchat.12wk <- mergeCellChat(object.list, add.names = names(object.list))
 
cellchat.pp <- readRDS(paste0(res_dir, "cellchat_PP18.rds"))
cellchat.ppc <- readRDS(paste0(res_dir, "cellchat_PPC18.rds"))
cellchat.pp <- netAnalysis_computeCentrality(cellchat.pp, slot.name = "netP")
cellchat.ppc <- netAnalysis_computeCentrality(cellchat.ppc, slot.name = "netP")
object.list <- list(PP = cellchat.pp, PPC = cellchat.ppc)
cellchat.18wk <- mergeCellChat(object.list, add.names = names(object.list))

compare <- "12wk"
if(compare == "12wk"){
  cellchat.compare <- cellchat.12wk
  sample <- "12wk"  
}else{
  cellchat.compare <- cellchat.18wk
  sample <- "18wk"
}
#  1. compare the total number of interactions (not very consistent between samples)
gg1 <- compareInteractions(cellchat.compare, show.legend = F, group = c("PP","PPC"))
gg2 <- compareInteractions(cellchat.compare, show.legend = F, group = c("PP","PPC"), measure = "weight")
gg1 + gg2
# red: interaction increase in PPC, blue: interaction decrease in PPC
netVisual_diffInteraction(cellchat.compare, weight.scale = T)
gg1 <- netVisual_heatmap(cellchat.compare)
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat.compare, measure = "weight")
#> Do heatmap based on a merged object
gg1 + gg2

# 2. Leading signal changes (input & output) for each cell type in PPC compared to PP
# Consider four cell types of interests, Lymphoid, Macrophage, Luminal, Basal
gg1 <- netAnalysis_signalingChanges_scatter(cellchat.compare, idents.use = "Lymphoid")
gg2 <- netAnalysis_signalingChanges_scatter(cellchat.compare, idents.use = "Macrophage")
gg3 <- netAnalysis_signalingChanges_scatter(cellchat.compare, idents.use = "Luminal")
gg4 <- netAnalysis_signalingChanges_scatter(cellchat.compare, idents.use = "Basal")
gg1 + gg2 + gg3 + gg4
ggsave(paste0(res_dir, "diff_pwy_", sample, ".png"), plot = gg1 + gg2 + gg3+ gg4, dpi = 300, width = 15, height = 7)


# 3. signaling group similarity, not cell type specific?
similarity_type <- "functional"
# similarity_type <- "structural"
cellchat.compare <- computeNetSimilarityPairwise(cellchat.compare, type = similarity_type)
cellchat.compare <- netEmbedding(cellchat.compare, type = similarity_type)
cellchat.compare <- netClustering(cellchat.compare, type = similarity_type)
gg1 <- netVisual_embeddingPairwise(cellchat.compare, type = similarity_type, label.size = 3.5)
# calculate the distance of the embedding, measure the alteration of signaling pathway
gg2 <- rankSimilarity(cellchat.compare, type = similarity_type)
gg1 + gg2
ggsave(paste0(res_dir, "pwy_embed_", sample, ".png"), plot = gg1 + gg2, dpi = 300, width = 12, height = 5)


# 4. comparison of information flow in each pathway/lr_pair across conditions. the information flow is quantified by the total sum of comm prob across all cts for the pwy.
# the relative score is show between pp and ppc, the one enriched in pp is colored in red, enriched in ppc is colored in blue
gg1 <- rankNet(cellchat.compare, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE)
ggsave(paste0(res_dir, "pwy_info_alter_", sample, ".png"), plot = gg1, dpi = 300, width = 7, height = 7)


# 5. compare the interaction strength for each pwy in each cell type across conditions
gg1 <- netVisual_bubble(cellchat.compare, sources.use = "Lymphoid", targets.use = c("Luminal", "Basal"),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat.compare, sources.use = "Lymphoid", targets.use = c("Luminal", "Basal"),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
ggsave(paste0(res_dir, "Lymphoid_pwy_alter_", sample, ".png"), plot = gg1 + gg2, dpi = 300, width = 7, height = 5)

gg1 <- netVisual_bubble(cellchat.compare, sources.use = "Macrophage", targets.use = c("Luminal", "Basal"),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat.compare, sources.use = "Macrophage", targets.use = c("Luminal", "Basal"),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
ggsave(paste0(res_dir, "Macrophage_pwy_alter_", sample, ".png"), plot = gg1 + gg2, dpi = 300, width = 7, height = 5)

gg1 <- netVisual_bubble(cellchat.compare, sources.use = "Luminal", targets.use = c("Lymphoid", "Macrophage", "Basal"),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat.compare, sources.use = "Luminal", targets.use = c("Lymphoid", "Macrophage", "Basal"),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
ggsave(paste0(res_dir, "Luminal_pwy_alter_", sample, ".png"), plot = gg1 + gg2, dpi = 300, width = 8, height = 10)

gg1 <- netVisual_bubble(cellchat.compare, sources.use = "Basal", targets.use = c("Luminal", "Lymphoid", "Macrophage"),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat.compare, sources.use = "Basal", targets.use = c("Luminal", "Lymphoid", "Macrophage"),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
ggsave(paste0(res_dir, "Basal_pwy_alter_", sample, ".png"), plot = gg1 + gg2, dpi = 300, width = 8, height = 10)



# 6. check for specific pathways
# 1. IL6 pathway
pathways.show <- c("IL6") 
cellchat.pp <- readRDS(paste0(res_dir, "cellchat_PP12.rds"))
gg1 <- netVisual_aggregate(cellchat.pp, signaling = pathways.show, layout = "chord")
cellchat.ppc <- readRDS(paste0(res_dir, "cellchat_PPC12.rds"))
gg2 <- netVisual_aggregate(cellchat.ppc, signaling = pathways.show, layout = "chord")
gg1 + gg2

cellchat.pp <- readRDS(paste0(res_dir, "cellchat_PP18.rds"))
gg1 <- netVisual_aggregate(cellchat.pp, signaling = pathways.show, layout = "chord")
ggsave(paste0(res_dir, "IL6_PP18.png"), plot = gg1, dpi = 300, width = 8, height = 10)
cellchat.ppc <- readRDS(paste0(res_dir, "cellchat_PPC18.rds"))
gg2 <- netVisual_aggregate(cellchat.ppc, signaling = pathways.show, layout = "chord")
ggsave(paste0(res_dir, "IL6_PPC18.png"), plot = gg2, dpi = 300, width = 8, height = 10)

# 2. IFN-II pathway
pathways.show <- c("IFN-II")


