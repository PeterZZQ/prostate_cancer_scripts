rm(list=ls())
gc()

library(CellChat)
library(patchwork)
library(reticulate)
# NOTE: specify the python that is used
use_python("/nethome/zzhang834/miniforge3/envs/baseml/bin/python")
library(anndata)
options(stringsAsFactors = FALSE)
setwd("/localscratch/ziqi/Prostate_Cancer/")


# -------------------------------------- Set up the CellChat object for merfish dataset --------------------------
# Key parameters for merfish data: https://htmlpreview.github.io/?https://github.com/jinworks/CellChat/blob/master/tutorial/FAQ_on_applying_CellChat_to_spatial_transcriptomics_data.html#seqfishmerfishstarmap
# 1. scaling parameter for merfish dataset
conversion.factor = 1
spot.size = 10 # use the typical human cell size
spatial.factors = data.frame(ratio = conversion.factor, tol = spot.size/2)

# 2. count matrix
dataset.id <- "merfish0617"
res_dir <- paste0("results_merfish/results_", dataset.id, "_proseg/cci_cellchat/")
if(!dir.exists(res_dir)){
  dir.create(res_dir)
}

adata.merfish <- read_h5ad(paste0("results_merfish/results_", dataset.id, "_proseg/annot_300_combined/scanvi/adata_merfish_combfilter.h5ad"))
# counts the same as proseg.round
counts.merfish <- t(as.matrix(adata.merfish$layers[["counts"]]))
# normalize the raw count, used as the input of the method
counts.merfish.norm <- CellChat::normalizeData(counts.merfish)

# 3. meta-data, sample is the genotype, annot_comb is the final annotation
meta <- adata.merfish$obs
print(unique(meta$sample))
print(unique(meta$annot_comb))
# check the number of cells for each clusters
table(meta$annot_comb)

# 4. spatial locations
coordinates <- adata.merfish$obsm[["X_spatial"]]
colnames(coordinates) <- c("x", "y")
rownames(coordinates) <- colnames(counts.merfish.norm)
coordinates <- as.data.frame(coordinates)

# [Needed?] remove SV cells 
counts.merfish.norm <- counts.merfish.norm[, meta$annot_comb != "SV"]
coordinates <- coordinates[colnames(counts.merfish.norm),]
meta <- meta[colnames(counts.merfish.norm),]

# separate by conditions
cond <- "PPC" # PP or PPC
data.input <- counts.merfish.norm[,meta$sample == paste0(dataset.id, "-", cond)]
coordinates.input <- coordinates[colnames(data.input),]
# remove duplicate categories (important), and remove unecessary columns
meta.input <- data.frame(samples = factor(as.character(meta[colnames(data.input), "sample"])), 
                         labels = factor(as.character(meta[colnames(data.input), "annot_comb"])),
                         row.names = colnames(data.input))
print(unique(meta.input$samples))
print(unique(meta.input$labels))

# create cellchat object
cellchat <- createCellChat(object = data.input, meta = meta.input, group.by = "labels", datatype = "spatial", coordinates = coordinates.input, spatial.factors = spatial.factors)

# ------------------------------------------------------------------------------------------------------------------
# Load the database of potential ligand-receptor pairs
CellChatDB <- CellChatDB.mouse
# check the categories of ligand-receptor pairs (non-protein signaling is not used)
# showDatabaseCategory(CellChatDB)
# use Secreted Signaling for analysis
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") 
cellchat@DB <- CellChatDB.use
# subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat) 
# de is not used for merfish with small gene panel
cellchat <- identifyOverExpressedGenes(cellchat, do.DE = FALSE, min.cells = 10)
cellchat <- identifyOverExpressedInteractions(cellchat, variable.both = F)

# ------------------------------------------------------------------------------------------------------------------
# running cell chat
# no diffusion (improve sequencing quality through gene expression averaging (across genes)) running now
diffuse_genes <- TRUE
if(diffuse_genes){
  cellchat <- projectData(cellchat, PPI.mouse)
  use_raw <- FALSE
  diff_status <- "impute"
}else{
  use_raw <- TRUE
  diff_status <- "raw"
}
# note, trim parameter should be smaller if the identified lr interaction is not enough (threshold for mean calc is too high), 
# trim = 0.1, the average gene expression is zero if the percent of expressed cells in one group is less than 10%
# interaction.range filter out the interactions that are further than this range (unit: microns)
# single-cell merfish data, contact range is the cell size, human is 10
cellchat <- computeCommunProb(cellchat, type = "truncatedMean", trim = 0.1,
                              distance.use = TRUE, interaction.range = 250, scale.distance = 1, # 250um is maximum molecule diffusion range
                              contact.dependent = TRUE, contact.range = 10, raw.use = use_raw) 
# [optional] filter out the group (ct) that are too small (smaller than 10 cells)
# cellchat <- filterCommunication(cellchat, min.cells = 10)

# before calculated for each lr pair, now calculated for each pathway (combine lr pairs)
cellchat <- computeCommunProbPathway(cellchat)

# obtain the lr pair interaction network
cci.lr <- subsetCommunication(cellchat, slot.name = "net")
cci.pwy <- subsetCommunication(cellchat, slot.name = "netP")

write.table(cci.lr, file = paste0(res_dir, "cci_lr_", cond, "_", diff_status, ".txt"), sep = "\t", quote = FALSE)
write.table(cci.pwy, file = paste0(res_dir, "cci_pwy_", cond, "_", diff_status, ".txt"), sep = "\t", quote = FALSE)
# save cellchat
saveRDS(cellchat, file = paste0(res_dir, "cellchat_", cond, "_", diff_status, ".RDS"))

# sum the number of interactions between cell types
cellchat <- aggregateNet(cellchat)
# visualize the summed interactions
groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = rowSums(cellchat@net$count), weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = rowSums(cellchat@net$weight), weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
# [optional] check the interaction strength of a specific pathway
# [optional] web interface, slow
# runCellChatApp(cellchat)
# 

# ------------------------------------------------------------------------------------------------------------------
# Comparison across conditions
# load cellchat of both conditions
dataset.id <- "merfish0617"
res_dir <- paste0("results_merfish/results_", dataset.id, "_proseg/cci_cellchat/")
diff_status = "impute"
cellchat.pp <- readRDS(paste0(res_dir, "cellchat_PP_", diff_status, ".RDS"))
cellchat.pp <- aggregateNet(cellchat.pp)
cellchat.pp <- netAnalysis_computeCentrality(cellchat.pp, slot.name = "netP")
cellchat.ppc <- readRDS(paste0(res_dir, "cellchat_PPC_", diff_status, ".RDS"))
cellchat.ppc <- aggregateNet(cellchat.ppc)
cellchat.ppc <- netAnalysis_computeCentrality(cellchat.ppc, slot.name = "netP")

object.list <- list(PP = cellchat.pp, PPC = cellchat.ppc)
cellchat.compare <- mergeCellChat(object.list, add.names = names(object.list))

# 1. compare the total number of interactions (not very consistent between samples)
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
ggsave(paste0(res_dir, "diff_pwy_", diff_status, ".png"), plot = gg1 + gg2 + gg3+ gg4, dpi = 300, width = 15, height = 7)


# 3. signaling group similarity, not cell type specific?
# merfish1: find no altered signaling pathway across conditions
similarity_type <- "functional"
# similarity_type <- "structural"
cellchat.compare <- computeNetSimilarityPairwise(cellchat.compare, type = similarity_type)
cellchat.compare <- netEmbedding(cellchat.compare, type = similarity_type)
cellchat.compare <- netClustering(cellchat.compare, type = similarity_type)
gg1 <- netVisual_embeddingPairwise(cellchat.compare, type = similarity_type, label.size = 3.5)
# calculate the distance of the embedding, measure the alteration of signaling pathway
gg2 <- rankSimilarity(cellchat.compare, type = similarity_type)
ggsave(paste0(res_dir, "pwy_embed_", diff_status, ".png"), plot = gg1 + gg2, dpi = 300, width = 12, height = 5)


# 4. comparison of information flow in each pathway/lr_pair across conditions. the information flow is quantified by the total sum of comm prob across all cts for the pwy.
# the relative score is show between pp and ppc, the one enriched in pp is colored in red, enriched in ppc is colored in blue
gg1 <- rankNet(cellchat.compare, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE)
ggsave(paste0(res_dir, "pwy_info_alter_", diff_status, ".png"), plot = gg1, dpi = 300, width = 7, height = 5)


# 5. compare the interaction strength for each pwy in each cell type across conditions
gg1 <- netVisual_bubble(cellchat.compare, sources.use = "Lymphoid", targets.use = c("Luminal", "Basal"),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat.compare, sources.use = "Lymphoid", targets.use = c("Luminal", "Basal"),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
ggsave(paste0(res_dir, "Lymphoid_pwy_alter_", diff_status, ".png"), plot = gg1 + gg2, dpi = 300, width = 7, height = 5)

gg1 <- netVisual_bubble(cellchat.compare, sources.use = "Macrophage", targets.use = c("Luminal", "Basal"),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat.compare, sources.use = "Macrophage", targets.use = c("Luminal", "Basal"),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
ggsave(paste0(res_dir, "Macrophage_pwy_alter_", diff_status, ".png"), plot = gg1 + gg2, dpi = 300, width = 7, height = 5)

gg1 <- netVisual_bubble(cellchat.compare, sources.use = "Luminal", targets.use = c("Lymphoid", "Macrophage", "Basal"),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat.compare, sources.use = "Luminal", targets.use = c("Lymphoid", "Macrophage", "Basal"),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
ggsave(paste0(res_dir, "Luminal_pwy_alter_", diff_status, ".png"), plot = gg1 + gg2, dpi = 300, width = 7, height = 5)

gg1 <- netVisual_bubble(cellchat.compare, sources.use = "Basal", targets.use = c("Luminal", "Lymphoid", "Macrophage"),  comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat.compare, sources.use = "Basal", targets.use = c("Luminal", "Lymphoid", "Macrophage"),  comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in PPC", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
ggsave(paste0(res_dir, "Basal_pwy_alter_", diff_status, ".png"), plot = gg1 + gg2, dpi = 300, width = 7, height = 5)




