# In[]
import pandas as pd
import numpy as np
import scanpy as sc
import anndata
import sys, os

PROJECT_DIR = "/project/zzhang834/Prostate_Cancer/"
sys.path.append(PROJECT_DIR)
import utils

import scvi

# In[]
# -----------------------------------------------------------------------------------------
#
# load dataset
#
# -----------------------------------------------------------------------------------------
# NOTE: use the filtered anndata with higher quality immune cell annotation
dataset = "merfish0617"
nsamples_scanvi = 300
# NOTE: use proseg segmentation
res_dir = PROJECT_DIR + f"results_merfish/results_{dataset}_proseg/annot_{nsamples_scanvi}_combined/"

# NOTE: no refined annotations in the reference scRNA-seq dataset
# load reference scRNA-seq dataset, NOTE: use raw data, include 4 samples/batches
adata_ref1 = sc.read_h5ad(PROJECT_DIR + "dataset/data_scrnaseq/seurat_integration/adata_intact_seurat_lt_correct.h5ad")
# use raw count
adata_ref1.X = adata_ref1.layers["counts"].copy()
adata_ref1.obs["annot"] = adata_ref1.obs["annot.level1"].values
# select only the macrophage
adata_ref1 = adata_ref1[adata_ref1.obs["annot"] == "Macrophage", :]

adata_ref2 = sc.read_h5ad(PROJECT_DIR + "dataset/reference_scrnaseq/reference_correct.h5ad")
# update the batch and annotation labels for LT
adata_ref2.obs["sample"] = adata_ref2.obs["batchID"].values
# select only macrophage
adata_ref2 = adata_ref2[adata_ref2.obs["annot"] == "Macrophage", :]
adata_ref2.layers["counts"] = adata_ref2.X.astype(int)

# combine the reference annotation
adata_ref = anndata.concat([adata_ref1, adata_ref2], axis = 0, join = "inner", label = "modality", keys = ["Ref1", "Ref2"])

adata_merfish = sc.read_h5ad(res_dir + "scanvi/adata_merfish_combfilter.h5ad")
adata_merfish.X = adata_merfish.layers["counts"].copy()
# select only the macrophage cells
adata_merfish_macrophage = adata_merfish[adata_merfish.obs["annot_comb"] == "Macrophage"]

marker_m2 = ["Cd163", "Mrc1", "Ccl24", "Arg1", "Msr1", "Il10"]
marker_m1 = ["Il1b", "Il6", "Tnf", "Nos2", "Cxcl9"]


# In[]
# -----------------------------------------------------------------------------------------
#
# [One time] scanvi for label transfer, to annotate the immune subtypes
#
# -----------------------------------------------------------------------------------------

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

# Label transfer to merfish
SCANVI_LATENT_KEY = "X_scANVI_macrophage"
SCANVI_PREDICTIONS_KEY = "annot.level2"
scvi.model.SCANVI.prepare_query_anndata(adata_merfish_macrophage, scanvi_model)
scanvi_query = scvi.model.SCANVI.load_query_data(adata_merfish_macrophage, scanvi_model)
scanvi_query.train(max_epochs=100, plan_kwargs={"weight_decay": 0.0}, check_val_every_n_epoch=10,)
adata_merfish_macrophage.obsm[SCANVI_LATENT_KEY] = scanvi_query.get_latent_representation()
adata_merfish_macrophage.obs[SCANVI_PREDICTIONS_KEY] = scanvi_query.predict()
scanvi_query.save(res_dir + "scanvi_macro", overwrite = True)

# visualize the integrated space
adata_merfish_macro_pp = adata_merfish_macrophage[adata_merfish_macrophage.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)"]
adata_merfish_macro_ppc = adata_merfish_macrophage[adata_merfish_macrophage.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
adata_merfish_macro_pp.obs["modality"] = "Merfish-pp"
adata_merfish_macro_ppc.obs["modality"] = "Merfish-ppc"
adata_ref_merfish = anndata.concat([adata_ref, adata_merfish_macro_pp, adata_merfish_macro_ppc], join = "inner")
adata_ref_merfish.obs["modality"] = adata_ref_merfish.obs["modality"].astype("category") 
adata_ref_merfish.obsm[SCANVI_LATENT_KEY] = scanvi_query.get_latent_representation(adata_ref_merfish)
sc.pp.neighbors(adata_ref_merfish, use_rep=SCANVI_LATENT_KEY)
sc.tl.umap(adata_ref_merfish)
adata_ref_merfish.obs[SCANVI_PREDICTIONS_KEY] = adata_ref_merfish.obs[SCANVI_PREDICTIONS_KEY].astype("category")
adata_ref_merfish.write_h5ad(res_dir + "scanvi_macro/adata_merfish_macro.h5ad")

# In[]

adata_ref_merfish = anndata.read_h5ad(res_dir + "scanvi_macro/adata_merfish_macro.h5ad")
fig = utils.plot_by_batch(adata_ref_merfish.obsm["X_umap"], annos = np.array([x for x in adata_ref_merfish.obs[SCANVI_PREDICTIONS_KEY].values]),
                          batches = np.array([x for x in adata_ref_merfish.obs["modality"].values]), figsize = (10, 6),
                          ncols = 4, s = 5, alpha = 0.3, markerscale = 5)
fig.savefig(res_dir + "macrophage_subtype_lt.png", bbox_inches = "tight", dpi = 150)
fig = utils.plot_embeds(adata_ref_merfish.obsm["X_umap"], annos = adata_ref_merfish.obs[[SCANVI_PREDICTIONS_KEY, "modality"]], figsize = (9,5), markerscale = 5)
fig.savefig(res_dir + "macrophage_subtype_lt2.png", bbox_inches = "tight", dpi = 150)


# check the marker gene expression, validate the annotation result 
adata_ref_merfish.X = adata_ref_merfish.layers["counts"].copy()
sc.pp.normalize_total(adata_ref_merfish, 10e4)
sc.pp.log1p(adata_ref_merfish)
gene_expr = pd.DataFrame(data = adata_ref_merfish[:, marker_m1 + marker_m2].X.toarray(), columns = marker_m1 + marker_m2, index = adata_ref_merfish.obs.index.values.squeeze())
# fig = utils.plot_embeds_continuous(adata_ref_merfish.obsm["X_umap"], annos = gene_expr, colormap = utils.SUPER_MAGMA, figsize = (7,5), ncols = 4, alpha = 0.4, s = 2)
# check only on merfish population
fig = utils.plot_embeds_continuous(adata_ref_merfish[adata_ref_merfish.obs["modality"].isin(["Merfish-pp", "Merfish-ppc"])].obsm["X_umap"], 
                                   annos = gene_expr.loc[adata_ref_merfish.obs["modality"].isin(["Merfish-pp", "Merfish-ppc"]),:], colormap = utils.SUPER_MAGMA, figsize = (7,5), ncols = 4, alpha = 0.4, s = 2)
fig.savefig(res_dir + "plots_marker/macrophage_markers_merfish.png", bbox_inches = "tight", dpi = 150)

# %%
