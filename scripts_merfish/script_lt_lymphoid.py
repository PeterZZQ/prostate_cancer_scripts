# In[]
import pandas as pd
import numpy as np 
import scanpy as sc
import anndata
import scvi
import sys, os

PROJECT_DIR = "/project/zzhang834/Prostate_Cancer/"
sys.path.append(PROJECT_DIR)

import utils

# In[]
# -----------------------------------------------------------------------------------------
#
# load reference and query dataset
#
# -----------------------------------------------------------------------------------------
# result directory
# number of samples, maybe try different values for ref2, the population of ref2 is large, could run 500
dataset = "merfish0617"
# dataset = "merfish0626"
# dataset = "merfish1"
nsamples_scanvi = 300
res_dir = PROJECT_DIR + f"results_merfish/results_{dataset}_proseg/annot_{nsamples_scanvi}_combined/"

# NOTE: reference 2: public healthy data, with refined lymphoid annotations
# NOTE: the public dataset is already qc-ed
adata_ref1 = sc.read_h5ad("../dataset/data_scrnaseq/seurat_integration/adata_intact_seurat_lt_correct.h5ad")
# use raw count
adata_ref1.X = adata_ref1.layers["counts"].copy()
adata_ref1.obs["annot"] = adata_ref1.obs["annot.level1"].values
# select only lymphoid cells
adata_ref1 = adata_ref1[adata_ref1.obs["annot"] == "Lymphoid", :]

adata_ref2 = sc.read_h5ad("../dataset/reference_scrnaseq/reference_correct.h5ad")
# update the batch and annotation labels for LT
adata_ref2.obs["sample"] = adata_ref2.obs["batchID"].values
adata_ref2.obs["modality"] = "Ref"
# select only lymphoid cells
adata_ref2 = adata_ref2[adata_ref2.obs["annot"] == "Lymphoid", :]
adata_ref2.layers["counts"] = adata_ref2.X.copy()
# combine reference
adata_ref = anndata.concat([adata_ref1, adata_ref2], axis = 0, join = "inner", label = "modality", keys = ["Ref1", "Ref2"])

# read in the combined annotation
adata_merfish = sc.read_h5ad(res_dir + "scanvi/adata_merfish_combfilter.h5ad")
# select only the annotation of lymphoid
adata_merfish_lymph = adata_merfish[adata_merfish.obs["annot_comb"] == "Lymphoid"].copy()

marker = ["Cd3e", "Cd4", "Cd8a", "Klrb1c", "Klrd1", "Nkg7", "Ms4a1"]

# In[]
# ------------------------------------------------------------------------------------------------------
#
# [One time] Transfer lymphoid subtype annotation from reference 2 to merfish
#
# ------------------------------------------------------------------------------------------------------
# set the seed before running the model, for reproductivity
scvi.settings.seed = 0

# Train scVI on the reference dataset 
scvi.model.SCVI.setup_anndata(adata_ref, batch_key = "sample", layer = "counts", labels_key = "annot.level2")
scvi_ref = scvi.model.SCVI(adata_ref, use_layer_norm = "both", use_batch_norm = "none", encode_covariates = True, dropout_rate = 0.2, n_layers = 2)
scvi_ref.train()
# use the same label, layer, batch_label as in scvi
scanvi_model = scvi.model.SCANVI.from_scvi_model(scvi_ref, labels_key = "annot.level2", unlabeled_category="Unknown")
# default for n_samples_per_label is None, here we use the example value 100
scanvi_model.train(max_epochs = 20, n_samples_per_label = nsamples_scanvi)

# Label transfer
SCANVI_LATENT_KEY = "X_scANVI_lymph"
SCANVI_PREDICTIONS_KEY = "annot.level2"
scvi.model.SCANVI.prepare_query_anndata(adata_merfish_lymph, scanvi_model)
scanvi_query = scvi.model.SCANVI.load_query_data(adata_merfish_lymph, scanvi_model)
scanvi_query.train(max_epochs=100, plan_kwargs={"weight_decay": 0.0}, check_val_every_n_epoch=10,)
adata_merfish_lymph.obsm[SCANVI_LATENT_KEY] = scanvi_query.get_latent_representation()
adata_merfish_lymph.obs[SCANVI_PREDICTIONS_KEY] = scanvi_query.predict()
scanvi_query.save(res_dir + "scanvi_lymph", overwrite = True)

# NOTE: visualize the integrated space
adata_merfish_lymph_pp = adata_merfish_lymph[adata_merfish_lymph.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)"]
adata_merfish_lymph_ppc = adata_merfish_lymph[adata_merfish_lymph.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
adata_merfish_lymph_pp.obs["modality"] = "Merfish-pp"
adata_merfish_lymph_ppc.obs["modality"] = "Merfish-ppc"
adata_ref_merfish = anndata.concat([adata_ref, adata_merfish_lymph_pp, adata_merfish_lymph_ppc], join = "inner")
adata_ref_merfish.obs["modality"] = adata_ref_merfish.obs["modality"].astype("category") 
adata_ref_merfish.obsm[SCANVI_LATENT_KEY] = scanvi_query.get_latent_representation(adata_ref_merfish)
sc.pp.neighbors(adata_ref_merfish, use_rep=SCANVI_LATENT_KEY)
sc.tl.umap(adata_ref_merfish)
fig = utils.plot_by_batch(adata_ref_merfish.obsm["X_umap"], annos = np.array([x for x in adata_ref_merfish.obs[SCANVI_PREDICTIONS_KEY].values]),
                          batches = np.array([x for x in adata_ref_merfish.obs["modality"].values]), figsize = (10, 6),
                          ncols = 2, s = 5, alpha = 0.3, markerscale = 5)
fig.savefig(res_dir + "lymphoid_subtype_lt.png", bbox_inches = "tight", dpi = 150)
fig = utils.plot_embeds(adata_ref_merfish.obsm["X_umap"], annos = adata_ref_merfish.obs[["annot.level2", "modality"]].astype("category"), figsize = (9,6), markerscale = 5)
fig.savefig(res_dir + "lymphoid_subtype_lt2.png", bbox_inches = "tight", dpi = 150)
# # Leiden classification. 
# # NOTE: the annotation of immune subtypes are not accurate in reference scrna-seq dataset. 
# # need to redo the annotation using marker expression, separate CD4 T first from others using CD4 T markers 
# # (below is naive T cells without CD4-T marker). Then CD8 T and NK cells are mixed, CD3e can be partially expressed in NK, and NKG7 can be partially expressed in CD8
# sc.tl.leiden(adata_ref_merfish, resolution = 0.2)
# fig = utils.plot_by_batch(adata_ref_merfish.obsm["X_umap"], annos = np.array([x for x in adata_ref_merfish.obs.leiden.values]),
#                           batches = np.array([x for x in adata_ref_merfish.obs.modality.values]), figsize = (9,7), ncols = 3,
#                           markerscale = 5)
# fig.savefig(res_dir + "lymph_subtype_leiden.png", bbox_inches = "tight", dpi = 150)
# fig = utils.plot_embeds(adata_ref_merfish.obsm["X_umap"], annos = adata_ref_merfish.obs[["leiden", "modality"]],
#                         figsize = (9,7), ncols = 2, markerscale = 5)
# fig.savefig(res_dir + "lymph_subtype_leiden2.png", bbox_inches = "tight", dpi = 150)

sc.pp.normalize_total(adata_ref_merfish, 1e4)
sc.pp.log1p(adata_ref_merfish)

adata_ref_merfish.write_h5ad(res_dir + "scanvi_lymph/adata_merfish_lymph.h5ad")

# In[]
adata_ref_merfish = anndata.read_h5ad(res_dir + "scanvi_lymph/adata_merfish_lymph.h5ad")

# check marker gene expression for T cell, NK cell and B cell
marker = ["Cd3e", "Cd4", "Cd8a", "Klrb1c", "Klrd1", "Nkg7", "Ms4a1"]
gene_expr = pd.DataFrame(data = adata_ref_merfish[:, marker].X.toarray(), columns = marker, index = adata_ref_merfish.obs.index.values.squeeze())
vmax = [np.max(gene_expr[x].squeeze()) for x in marker]
for sample in ["Ref1", "Ref2", "Merfish-pp", "Merfish-ppc"]:
    fig = utils.plot_embeds_continuous(adata_ref_merfish[adata_ref_merfish.obs["modality"] == sample, :].obsm["X_umap"], 
                                                annos = gene_expr.loc[adata_ref_merfish.obs["modality"] == sample, :],
                                                colormap = utils.SUPER_MAGMA, vmax = vmax, figsize = (7,5), ncols = 4, alpha = 0.4, s = 2)

# fig = utils.plot_embeds_continuous(adata_ref_merfish.obsm["X_umap"], annos = gene_expr, colormap = utils.SUPER_MAGMA, vmax = vmax, figsize = (7,5), ncols = 4, alpha = 0.4, s = 2)
fig = utils.plot_embeds_continuous(adata_ref_merfish[adata_ref_merfish.obs["modality"].isin(["Merfish-pp", "Merfish-ppc"])].obsm["X_umap"], 
                                   annos = gene_expr.loc[adata_ref_merfish.obs["modality"].isin(["Merfish-pp", "Merfish-ppc"]),:], colormap = utils.SUPER_MAGMA, figsize = (7,5), ncols = 4, alpha = 0.4, s = 2)
fig.savefig(res_dir + f"plots_marker/lymphoid_markers_merfish.png", bbox_inches = "tight", dpi = 150)




# %%
