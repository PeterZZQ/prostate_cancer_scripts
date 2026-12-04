# In[]
import pandas as pd
import numpy as np 
import scanpy as sc
import anndata
import scvi
import sys, os

import utils
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import seaborn as sns

PROJECT_DIR = "/project/zzhang834/Prostate_Cancer/"
sys.path.append(PROJECT_DIR)

# In[]
# -----------------------------------------------------------------------------------------
# 
# Annotate cell type using seurat embedding and marker gene expression
# 
# -----------------------------------------------------------------------------------------
# marker genes of cell types
markers = {}
markers["luminal"] = ["Ar", "Krt8", "Cd24a", "Krt18", "Spink1"]
markers["basal"] = ["Trp63", "Krt5", "Krt14"]
markers["endothelial"] = ["Ackr1", "Cldn5"]
markers["lymphoid"] = ["Cd3e", "Ms4a1", "Klrb1c"]
markers["myeloid"] = ["Ptprc", "Itgam"]
markers["monocytes"] = ["Ptprc", "Itgam", "Cd14", "S100a8", "S100a9"] 
markers["macrophage"] = ["Ptprc", "Itgam", "Adgre1"]
# markers["mesenchymal"] = ["Fgf10", "Rorb", "Rspo1", "Sult1e1", "Wnt10a", "Wnt2", "Wnt6"]
markers["sv"] = ["Pate4", "Pax2", "Svs2"]

markers["fibroblast"] = ["S100a4", "Pdpn", "Fn1"]
markers["luminal (Tff3+)"] = ["Tff3", "Slc12a8", "Sval1", "Foxp2", "Agt", "Agr2"]

# Load anndata
raw_dir = PROJECT_DIR + "dataset/data_scrnaseq/data/qc_data/"
seurat_dir = PROJECT_DIR + "dataset/data_scrnaseq/seurat_integration/"
res_dir = PROJECT_DIR + "results_scrnaseq/annotation/"

# In[]
adata_intact = sc.read_h5ad(raw_dir + "adata_qc_intact.h5ad")
# Load seurat embeddings
cca_umap_intact = pd.read_csv(seurat_dir + "cca_umap_intact.csv", sep = "\t")
cca_pca_intact = pd.read_csv(seurat_dir + "cca_pca_intact.csv", sep = "\t")
meta_intact_seurat = pd.read_csv(seurat_dir + "meta_intact.csv", sep = "\t")
adata_intact.obsm["X_seurat_pca"] = cca_pca_intact.loc[adata_intact.obs.index,:].values
adata_intact.obsm["X_seurat_umap"] = cca_umap_intact.loc[adata_intact.obs.index,:].values
adata_intact.obs["seurat_cluster"] = meta_intact_seurat.loc[adata_intact.obs.index,"seurat_clusters"].astype("category")

# Log-transform the count matrix
sc.pp.normalize_total(adata_intact, target_sum=1e4)
sc.pp.log1p(adata_intact)
# automatically used for umap calculation
sc.pp.highly_variable_genes(adata_intact, n_top_genes = 2000)
adata_merge = adata_intact[:, adata_intact.var.highly_variable]
# calculate UMAP embedding
sc.pp.neighbors(adata_merge, n_neighbors = 50, n_pcs = 100)
sc.tl.umap(adata_merge, min_dist = 0.5)
X_umap_intact = pd.DataFrame(data = adata_merge.obsm["X_umap"], index = adata_merge.obs.index, columns = ["X_umap1", "X_umap2"])


# Plot gene expression level on seurat embedding
key = "seurat"
if key == "seurat":
    adata_intact.obsm["X_umap"] = adata_intact.obsm["X_seurat_umap"]
else:
    adata_intact.obsm["X_umap"] = X_umap_intact.values

for ct in markers.keys():
    fig = plt.figure(figsize = (len(markers[ct]) * 7, 5))
    axs = fig.subplots(nrows = 1, ncols = len(markers[ct]))
    for idx, marker in enumerate(markers[ct]):
        # adata_intact is already log-normalized
        sc.pl.umap(adata_intact, color = marker, color_map = utils.SUPER_MAGMA, ax = axs[idx], show = False)
    # fig.suptitle(ct, fontsize = 30)
    fig.savefig(res_dir + f"markers_{ct}.png", bbox_inches = "tight", dpi = 150)

for adata in [adata_intact]:
    adata.obs["annot"] = "Other"
    adata.obs.loc[adata.obs["seurat_cluster"].isin([0, 2, 3, 6, 8, 9, 11, 17, 18]), "annot"] = "Luminal"
    adata.obs.loc[adata.obs["seurat_cluster"] == 9, "annot"] = "Luminal (Spink1+)"
    adata.obs.loc[adata.obs["seurat_cluster"] == 5, "annot"] = "Luminal (Tff3+)"
    adata.obs.loc[adata.obs["seurat_cluster"] == 1, "annot"] = "Basal"
    adata.obs.loc[adata.obs["seurat_cluster"] == 15, "annot"] = "Endothelial"
    adata.obs.loc[adata.obs["seurat_cluster"] == 13, "annot"] = "Lymphoid"
    adata.obs.loc[adata.obs["seurat_cluster"] == 4, "annot"] = "Monocytes"
    adata.obs.loc[adata.obs["seurat_cluster"].isin([7,12]), "annot"] = "Macrophage"
    adata.obs.loc[adata.obs["seurat_cluster"] == 10, "annot"] = "Fibroblast"
    adata.obs.loc[adata.obs["seurat_cluster"].isin([14, 16]), "annot"] = "SV"
    adata.obs["annot"].astype("category")
adata_intact.obsm["X_umap"] = X_umap_intact.values
adata_intact.write_h5ad(seurat_dir + "adata_intact_seurat.h5ad")

# In[]
# -----------------------------------------------------------------------------------------
# NOTE: correct the annotation above using label transfer and reference annotation
#
# load reference and query dataset
# 1. Reference: scRNA-seq dataset public ver
# 2. Query: self-generated scRNA-seq dataset
#
# NOTE: For label transfer, we use annot instead of annot.sub, annot.sub provide detailed 
# annotation of immune subtypes (including Lymphoid and Macrophage), but the accuracy is low
# For annot, the high-level immune cell annotation is highly accurate 
#
# -----------------------------------------------------------------------------------------
# result directory for scanvi correction
# number of samples, maybe try different values for ref2, the population of ref2 is large, could run 500
nsamples_scanvi = 300
scanvi_dir = PROJECT_DIR + f"results_scrnaseq/scanvi/annot_{nsamples_scanvi}/"
if not os.path.exists(scanvi_dir):
    os.makedirs(scanvi_dir)
    os.makedirs(scanvi_dir + "plots_marker/")

# load the reference dataset
# NOTE: the public dataset is already qc-ed
adata_ref = sc.read_h5ad(PROJECT_DIR + "dataset/reference_scrnaseq/reference_raw.h5ad")
# update the batch and annotation labels for LT
adata_ref.obs["sample"] = adata_ref.obs["batchID"].values
print("number of batches in reference: {:d}".format(len(np.unique(adata_ref.obs["batchID"]))))
for batch in np.unique(adata_ref.obs["batchID"]):
    print(np.sum(adata_ref.obs["batchID"] == batch))

# fulltypemerged separate immune cells compared to the IntType
adata_ref.obs["annot"] = adata_ref.obs["FullTypeMerged"].values.astype(object)
# remove the predicted doublets
adata_ref = adata_ref[~adata_ref.obs["annot"].isin(["PredDoublet_Epi_Imm", "PredDoublet_Str_Epi", "PredDoublet_Str_Imm"]),:]
# process the annotations
combined_annos = [x + "-" + y for x,y in zip(adata_ref.obs["IntType"].values, adata_ref.obs["FullTypeMerged"].values)]
# for x in np.unique(combined_annos):
#     print(x)
# combine the SV cells, not of interest
adata_ref.obs.loc[adata_ref.obs["annot"].isin(["Epi_SV_Basal", "Epi_SV_Ionocyte", "Epi_SV_Luminal"]), "annot"] = "SV"
# combine endothelium
adata_ref.obs.loc[adata_ref.obs["annot"].isin(["Str_Endothelium_Lymphatic", "Str_Endothelium_Vascular"]), "annot"] = "Endothelial"
# combine luminal
adata_ref.obs.loc[adata_ref.obs["annot"].isin(["Epi_Luminal", "Epi_Luminal_2Psca", "Epi_Luminal_3Foxi1"]), "annot"] = "Luminal"
# change name
adata_ref.obs.loc[adata_ref.obs["annot"].isin(["Str_Mesenchymal"]), "annot"] = "Fibroblast" # "Mesenchymal"
adata_ref.obs.loc[adata_ref.obs["annot"].isin(["Epi_Basal"]), "annot"] = "Basal"
adata_ref.obs["annot"] = adata_ref.obs["annot"].astype("category")
# NOTE: keep the original immune name, unless when combining with ref1
# adata_ref.obs.loc[adata_ref.obs["annot"].isin(["Imm_B", "Imm_NK", "Imm_Tcell"])] = "Lymphoid"
# adata_ref.obs.loc[adata_ref.obs["annot"].isin(["Imm_Macrophage", "Immune-Imm_DC"])] = "Macrophage"
print(np.unique(adata_ref.obs["annot"], return_counts = True))


# load query scRNA-seq dataset, NOTE: use raw data, include 4 samples/batches
adata_query =  sc.read_h5ad(PROJECT_DIR + "dataset/data_scrnaseq/data/qc_data/adata_qc_intact.h5ad")
# load the original annotation for comparison purpose
adata_ref.obs["annot_orig"] = adata_ref.obs["annot"].values
adata_query.obs["annot_orig"] = sc.read_h5ad(seurat_dir + "adata_intact_seurat.h5ad").obs.loc[adata_query.obs.index,"annot"].values

# find overlapping features
gene_overlap = np.intersect1d(adata_query.var.index.values, adata_ref.var.index.values)
adata_ref = adata_ref[:, gene_overlap]
adata_query = adata_query[:, gene_overlap]
adata_ref.layers["counts"] = adata_ref.X.copy()
adata_query.layers["counts"] = adata_query.X.copy()

# In[] 
# -----------------------------------------------------------------------------------------
#
# Label transfer -- scANVI
# obtain label annotation
#
# -----------------------------------------------------------------------------------------
# set the seed before running the model, for reproductivity
scvi.settings.seed = 0

# NOTE: Step 1, Train scVI on reference scRNA-seq dataset
scvi.model.SCVI.setup_anndata(adata_ref, batch_key = "sample", layer = "counts", labels_key = "annot")
scvi_ref = scvi.model.SCVI(adata_ref, use_layer_norm = "both", use_batch_norm = "none", 
                           encode_covariates = True, dropout_rate = 0.2, n_layers = 2)
scvi_ref.train()
# Save the trained model on the reference scRNA-seq data
scvi_ref.save(scanvi_dir + "scvi_reference", overwrite=True)

# NOTE: Step 2, Train scANVI based on scVI model
# Reference
# use scvi initialized with the reference dataset for better result
scvi_model = scvi.model.SCVI.load(scanvi_dir + "scvi_reference", adata = adata_ref)
# use the same label, layer, batch_label as in scvi
scanvi_model = scvi.model.SCANVI.from_scvi_model(scvi_model, labels_key = "annot", unlabeled_category="Unknown")
# default for n_samples_per_label is None, here we use the example value 100
scanvi_model.train(max_epochs = 20, n_samples_per_label = nsamples_scanvi)
scanvi_model.save(scanvi_dir + "scanvi_reference", overwrite=True)

SCANVI_LATENT_KEY = "X_scANVI"
# query annotation
# scanvi_model = scvi.model.SCANVI.load(res_dir + "scanvi_reference/", adata = adata_ref)
scvi.model.SCANVI.prepare_query_anndata(adata_query, scanvi_model)
scanvi_query = scvi.model.SCANVI.load_query_data(adata_query, scanvi_model)
scanvi_query.train(max_epochs=100, plan_kwargs={"weight_decay": 0.0}, check_val_every_n_epoch=10,)
SCANVI_PREDICTIONS_KEY = "predictions_scanvi"
adata_query.obsm[SCANVI_LATENT_KEY] = scanvi_query.get_latent_representation()
adata_query.obs[SCANVI_PREDICTIONS_KEY] = scanvi_query.predict()

# save the label transfer result
scanvi_query.save(scanvi_dir + "scanvi_query", overwrite = True)
adata_query.write_h5ad(scanvi_dir + "scanvi_query/adata_query.h5ad")

# In[]
# -----------------------------------------------------------------------------------------
#
# Compare the original annotation result and the lt transformed result, correct the original annotation
#
# -----------------------------------------------------------------------------------------
adata_query = sc.read_h5ad(scanvi_dir + "scanvi_query/adata_query.h5ad")
SCANVI_LATENT_KEY = "X_scANVI"
SCANVI_PREDICTIONS_KEY = "predictions_scanvi"

plt.ioff()
# NOTE: Sanity check, visualize using joint scANVI embedding, see if the query dataset distribution truly is aligned to reference
# scANVI can perform bad when there is mismatch
adata_full = anndata.concat([adata_ref, adata_query], join = "inner", label = "modality", keys = ["Ref", "Query"])
# use the ground truth annotation for the reference dataset and the predicted annotation for query dataset
adata_full.obs.loc[adata_query.obs.index,"annot"] = [x for x in adata_query.obs[SCANVI_PREDICTIONS_KEY].values]
# for comparison purpose, load the original annotation of query
# load scanvi model and obtain embedding
scanvi_query = scvi.model.SCANVI.load(res_dir + "scanvi_query/", adata = adata_full)
adata_full.obsm[SCANVI_LATENT_KEY] = scanvi_query.get_latent_representation(adata_full)
sc.pp.neighbors(adata_full, use_rep=SCANVI_LATENT_KEY)
sc.tl.umap(adata_full)


adata_full.obs["annot"] = adata_full.obs["annot"].astype(object)
adata_full.obs["annot_orig"] = adata_full.obs["annot_orig"].astype(object)

# Visualization using predicted annotation
# NOTE: X_umap is calculated based on scANVI embedding
fig = utils.plot_by_batch(adata_full.obsm["X_umap"], annos = np.array([x for x in adata_full.obs["annot"].values]),
                          batches = np.array([x for x in adata_full.obs["modality"].values]), figsize = (12, 6),
                          ncols = 2, s = 2, alpha = 0.7, markerscale = 10, remove_axis = True, colormap = utils.cmap15colors)
fig.savefig(scanvi_dir + "scanvi_embed.png", bbox_inches = "tight", dpi = 200)

# for validation of annotation
fig = utils.plot_by_batch(adata_full.obsm["X_umap"], annos = np.array([x for x in adata_full.obs["annot_orig"].values]),
                          batches = np.array([x for x in adata_full.obs["modality"].values]), figsize = (15, 6),
                          ncols = 2, s = 2, alpha = 0.7, markerscale = 10)
fig.savefig(scanvi_dir + "scanvi_embed_orig.png", bbox_inches = "tight", dpi = 150)

# TODO: confusion matrix?
from sklearn.metrics import confusion_matrix
import seaborn as sns
from matplotlib.colors import LogNorm
orig_annos = np.array([x for x in adata_full.obs.loc[adata_query.obs.index, "annot_orig"].values])
lt_annos = np.array([x for x in adata_full.obs.loc[adata_query.obs.index, "annot"].values])
lt_annos[(lt_annos == "Imm_B") | (lt_annos == "Imm_NK") | (lt_annos == "Imm_Tcell")] = "Lymphoid"
lt_annos[(lt_annos == "Imm_Macrophage")] = "Macrophage"
lt_annos[(lt_annos == "Imm_DC")] = "DC"
orig_annos[(orig_annos == "Luminal") | (orig_annos == "Luminal (Spink1+)")] = "Luminal"

# adata_ref.obs.loc[adata_ref.obs["annot"].isin(["Imm_Macrophage", "Immune-Imm_DC"])] = "Macrophage"
conf_mtx = confusion_matrix(y_true = orig_annos, y_pred = lt_annos, labels = np.unique(np.concatenate([orig_annos, lt_annos])) )
conf_mtx = pd.DataFrame(data = conf_mtx.astype(int), index = np.unique(np.concatenate([orig_annos, lt_annos])), columns = np.unique(np.concatenate([orig_annos, lt_annos])))

fig = plt.figure(figsize = (18, 16))
ax = fig.add_subplot()
sns.heatmap(conf_mtx + 1e-4, norm=LogNorm(), annot = True, ax = ax)
ax.set_xlabel("LT annot (scANVI)", fontsize = 20)
ax.set_ylabel("Orig annot", fontsize = 20)
ax.set_title("Confusion matrix", fontsize = 25)
fig.savefig(scanvi_dir + "confusion_matrix.png", bbox_inches = "tight", dpi = 150)
# Three issue, according to the confusion matrix
# Original annotation miss assign DC into macrophage
# Label transfer miss assign monocytes as macrophage
# Original annotation Luminal is assigned as partially Basal and SV in LT
# Original Club epithelial is assigned as Luminal in LT
# Original annotation Basal is assigned as partially Luminal in LT
# The two annotations are highly consistent according to the remaining cells

# DC marker gene: CD11c (Itgax)
# for validation purpose
markers_dc = ["Itgax", "Ly75", "Cd14"]
marker_expr = pd.DataFrame(adata_full[adata_full.obs["modality"] == "Query", markers_dc].X.toarray(), columns = markers_dc, index = adata_full[adata_full.obs["modality"] == "Query"].obs.index.values)
fig = utils.plot_embeds_continuous(adata_full[adata_full.obs["modality"] == "Query"].obsm["X_umap"], annos = np.log1p(marker_expr), figsize = (10, 6), alpha = 0.7, markerscale = 10)
fig.savefig(scanvi_dir + "scanvi_embed_dc_marker.png", bbox_inches = "tight", dpi = 150)

# update the original adata 
adata_query_annot = sc.read_h5ad(PROJECT_DIR + "dataset/data_scrnaseq/seurat_integration/adata_intact_seurat.h5ad")
# dc index
dc_idx = adata_full[(adata_full.obs["annot_orig"] == "Macrophage") & (adata_full.obs["annot"] == "Imm_DC") & (adata_full.obs["modality"] == "Query")].obs.index.values
adata_query_annot.obs["annot (lt_correct)"] = adata_query_annot.obs["annot"].astype(object)
adata_query_annot.obs.loc[dc_idx, "annot (lt_correct)"] = "DC"
adata_query_annot.obs["annot (lt_correct)"] = adata_query_annot.obs["annot (lt_correct)"].astype("category")

adata_query_annot.obsm[SCANVI_LATENT_KEY] = adata_full[adata_query_annot.obs.index,:].obsm[SCANVI_LATENT_KEY].copy()
adata_query_annot.write_h5ad(PROJECT_DIR + "dataset/data_scrnaseq/seurat_integration/adata_intact_seurat_lt_correct.h5ad")

# In[]
# -----------------------------------------------------------------------------------------
#
#  NOTE: After annotation, load the annotated result and plot the embeddings and the final annotations
#
# -----------------------------------------------------------------------------------------
# load the corrected annotation of scrna-seq data
adata_intact = sc.read_h5ad(PROJECT_DIR + "dataset/data_scrnaseq/seurat_integration/adata_intact_seurat_lt_correct.h5ad")

# Further correct the annotation, already ran
# adata_intact.obs["annot (lt_correct)"] = adata_intact.obs["annot (lt_correct)"].astype(object)
# adata_intact.obs["annot.level2"] = adata_intact.obs["annot.level2"].astype(object)
# adata_intact.obs.loc[adata_intact.obs["annot (lt_correct)"] == "Club epithelia", "annot (lt_correct)"] = "Luminal (Tff3+)"
# adata_intact.obs.loc[adata_intact.obs["annot (lt_correct)"] == "Mesenchymal", "annot (lt_correct)"] = "Fibroblast"
# adata_intact.obs.loc[adata_intact.obs["annot.level2"] == "Club epithelia", "annot.level2"] = "Luminal (Tff3+)"
# adata_intact.obs.loc[adata_intact.obs["annot.level2"] == "Mesenchymal", "annot.level2"] = "Fibroblast"
# # reformat into 3 levels of annotations
# adata_intact.obs["annot.level0"] = adata_intact.obs["annot (lt_correct)"].copy()
# adata_intact.obs.loc[adata_intact.obs["annot.level0"].isin(["Luminal", "Luminal (Spink1+)", "Luminal (Tff3+)", "Basal"]), "annot.level0"] = "Epithelial"
# adata_intact.obs["annot.level1"] = adata_intact.obs["annot (lt_correct)"].astype("category")
# adata_intact.obs["annot (lt_correct)"] = adata_intact.obs["annot (lt_correct)"].astype("category")
# adata_intact.obs["annot.level0"] = adata_intact.obs["annot.level0"].astype("category")
# adata_intact.obs["annot.level1"] = adata_intact.obs["annot.level1"].astype("category")
# adata_intact.obs["annot.level2"] = adata_intact.obs["annot.level2"].astype("category")
# adata_intact.write_h5ad(PROJECT_DIR + "dataset/data_scrnaseq/seurat_integration/adata_intact_seurat_lt_correct.h5ad")


# corrected seurat embedding
batch_colormap = ListedColormap([
    "#A7D3F7",  # light blue, slightly lighter
    "#4C6F9F",  # dark blue, slightly lighter
    "#EB94D3",  # pink, slightly lighter
    "#E76A61",  # red, slightly lighter
])

fig = utils.plot_embeds(adata_intact.obsm["X_seurat_umap"], annos = adata_intact.obs[["sample"]],
                        s = 2, figsize = (12, 8), alpha = 0.3, markerscale = 10, colormap = batch_colormap)
fig.savefig(res_dir + "seurat_embedding_batch.png", bbox_inches = "tight", dpi = 200)

fig = utils.plot_embeds(adata_intact.obsm["X_seurat_umap"], annos = adata_intact.obs[["annot.level0", "annot.level1", "annot.level2"]],
                        s = 2, figsize = (12, 8), alpha = 1, markerscale = 10, colormap = utils.cmap15colors)
fig.savefig(res_dir + "seurat_embedding_corrected.png", bbox_inches = "tight", dpi = 200)



fig = utils.plot_by_batch(adata_intact.obsm["X_umap"], annos = np.array([x for x in adata_intact.obs["annot.level1"].values]),
                          batches = np.array([x for x in adata_intact.obs["sample"].values]), figsize = (12, 8),
                          ncols = 2, s = 2, alpha = 0.7, markerscale = 10, remove_axis = True, colormap = utils.cmap15colors)
fig.savefig(res_dir + "umap_embed_corrected.png", bbox_inches = "tight", dpi = 200)



# In[]
# -----------------------------------------------------------------------------------------
#
# NOTE: Downtream 3: Analysis on cell type composition
#
# -----------------------------------------------------------------------------------------
adata_intact.obs["annot.level1"] = adata_intact.obs["annot.level1"].astype("str")
# NOTE: remove sv before composition calculation
adata_intact = adata_intact[adata_intact.obs["annot.level1"] != "SV"]
# immune cells count under 12wk
adata_ctr_12wk = adata_intact[(adata_intact.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)")&(adata_intact.obs["age"] == "12wk"),:]
adata_ko_12wk = adata_intact[(adata_intact.obs["genotype"] != "PbCre(+/-),Pten(-/-),P53(-/-)")&(adata_intact.obs["age"] == "12wk"),:]
# immune cells count under 18wk
adata_ctr_18wk = adata_intact[(adata_intact.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)")&(adata_intact.obs["age"] == "18wk"),:]
adata_ko_18wk = adata_intact[(adata_intact.obs["genotype"] != "PbCre(+/-),Pten(-/-),P53(-/-)")&(adata_intact.obs["age"] == "18wk"),:]


#. all cell type percentage
unique_ct_ctrl_12wk, counts_ct_ctrl_12wk = np.unique(adata_ctr_12wk.obs["annot.level1"].values, return_counts = True)
unique_ct_ctrl_18wk, counts_ct_ctrl_18wk = np.unique(adata_ctr_18wk.obs["annot.level1"].values, return_counts = True)
unique_ct_ko_12wk, counts_ct_ko_12wk = np.unique(adata_ko_12wk.obs["annot.level1"].values, return_counts = True)
unique_ct_ko_18wk, counts_ct_ko_18wk = np.unique(adata_ko_18wk.obs["annot.level1"].values, return_counts = True)

unique_ct = np.unique(np.concatenate([unique_ct_ctrl_12wk, unique_ct_ctrl_18wk, unique_ct_ko_12wk, unique_ct_ko_18wk]))
counts_df = pd.DataFrame(data = 0, columns = ["CTRL (12wk)", "CXCR7 KO (12wk)", "CTRL (18wk)", "CXCR7 KO (18wk)"], index = unique_ct)
counts_df.loc[unique_ct_ctrl_12wk, "CTRL (12wk)"] = counts_ct_ctrl_12wk
counts_df.loc[unique_ct_ko_12wk, "CXCR7 KO (12wk)"] = counts_ct_ko_12wk
counts_df.loc[unique_ct_ctrl_18wk, "CTRL (18wk)"] = counts_ct_ctrl_18wk
counts_df.loc[unique_ct_ko_18wk, "CXCR7 KO (18wk)"] = counts_ct_ko_18wk
pct_df = counts_df.copy()
pct_df.loc[:,:] = counts_df.values/np.sum(counts_df.values, axis = 0, keepdims = True) * 100.0

summary_df = pd.DataFrame(columns = ["ct", "condition", "count", "pct"])
summary_df["ct"] = np.concatenate([unique_ct] * 4)
summary_df["condition"] = np.array(["CTRL (12wk)"] * unique_ct.shape[0] + ["CXCR7 KO (12wk)"] * unique_ct.shape[0]
                          + ["CTRL (18wk)"] * unique_ct.shape[0] + ["CXCR7 KO (18wk)"] * unique_ct.shape[0])
summary_df["count"] = np.concatenate([counts_df["CTRL (12wk)"].values, counts_df["CXCR7 KO (12wk)"].values, 
                            counts_df["CTRL (18wk)"].values, counts_df["CXCR7 KO (18wk)"].values])
summary_df["pct"] = np.concatenate([pct_df["CTRL (12wk)"].values, pct_df["CXCR7 KO (12wk)"].values, 
                            pct_df["CTRL (18wk)"].values, pct_df["CXCR7 KO (18wk)"].values])
summary_df.to_csv(res_dir + "composition.csv")

sns.set_theme()
fig = plt.figure(figsize = (17, 7))
ax = fig.add_subplot()
bp = sns.barplot(summary_df, x = "ct", hue = "condition", y = "pct", ax = ax)
for p in bp.patches:
    bp.annotate(f'{p.get_height():.2f}', 
                 (p.get_x() + p.get_width() / 2., p.get_height()), 
                  ha='center', va='bottom')
fig.savefig(res_dir + "composition_bar.png")

# plot pie chart
fig = plt.figure(figsize = (12 * 2, 7 * 2))
ax = fig.subplots(nrows = 2, ncols = 2)
ax[0,0].pie(counts_df["CTRL (12wk)"].values.squeeze(), labels = counts_df.index.values.squeeze(), colors = utils.cmap15colors.colors)
ax[0,1].pie(counts_df["CXCR7 KO (12wk)"].values.squeeze(), labels = counts_df.index.values.squeeze(), colors = utils.cmap15colors.colors)
ax[1,0].pie(counts_df["CTRL (18wk)"].values.squeeze(), labels = counts_df.index.values.squeeze(), colors = utils.cmap15colors.colors)
ax[1,1].pie(counts_df["CXCR7 KO (18wk)"].values.squeeze(), labels = counts_df.index.values.squeeze(), colors = utils.cmap15colors.colors)
fig.savefig(res_dir + "composition_pie.png", dpi = 200, bbox_inches = "tight")

# stack bar plot
counts_df_reform = pd.DataFrame()
counts_df_reform["counts"] = np.concatenate([counts_df["CTRL (12wk)"].values, counts_df["CXCR7 KO (12wk)"].values, counts_df["CTRL (18wk)"].values, counts_df["CXCR7 KO (18wk)"].values], axis = 0)
counts_df_reform["condition"] = np.array(["CTRL (12wk)"] * counts_df.shape[0] + ["CXCR7 KO (12wk)"] * counts_df.shape[0] + ["CTRL (18wk)"] * counts_df.shape[0] + ["CXCR7 KO (18wk)"] * counts_df.shape[0])
counts_df_reform["ct"] = np.concatenate([counts_df.index.values.squeeze(), counts_df.index.values.squeeze(), counts_df.index.values.squeeze(), counts_df.index.values.squeeze()], axis = 0)
ct_ordered = [""]


# In[]
colors = [
    "#e6194b",  # red
    "#3cb44b",  # green
    "#911eb4",  # purple
    "#4363d8",  # blue
    "#C9A227",
    "#F2D94E",
    "#FFF6B0",
    "#f032e6",  # magenta
    "#bcf60c",  # lime
    "#fabebe",  # pink
    "#008080",  # teal
    "#e6beff",  # lavender
    "#9a6324",  # brown
    "#800000",   # maroon
    "#46f0f0",  # cyan
]

# Create a custom colormap using the defined colors
cmap15colors = ListedColormap(colors)

fig, ax = utils.stack_barplot(data = counts_df_reform, x = "condition", y = "counts", hue = "ct", colormap = cmap15colors, figsize = (8, 10),
                              x_ordered = ["CTRL (12wk)", "CXCR7 KO (12wk)", "CTRL (18wk)", "CXCR7 KO (18wk)"])
fig.savefig(res_dir + "composition_stackbar.png", dpi = 200, bbox_inches = "tight")

# %%
