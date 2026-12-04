# In[]
import pandas as pd
import numpy as np
import scanpy as sc
import anndata
import sys, os
import matplotlib.pyplot as plt

PROJECT_DIR = "/project/zzhang834/Prostate_Cancer/"
sys.path.append(PROJECT_DIR)
import utils
import seaborn as sns
import matplotlib
from matplotlib.colors import ListedColormap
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
data_dir = PROJECT_DIR + f"results_merfish/results_{dataset}_proseg/annot_{nsamples_scanvi}_combined/"
res_dir = PROJECT_DIR + f"results_merfish/results_{dataset}_proseg/infiltration_macro/"
adata_merfish = sc.read_h5ad(data_dir + "scanvi/adata_merfish_combfilter.h5ad")

adata_ref_merfish = sc.read_h5ad(data_dir + "scanvi_macro/adata_merfish_macro.h5ad")
SCANVI_PREDICTIONS_KEY = "annot.level2"
adata_merfish.obs[SCANVI_PREDICTIONS_KEY] = adata_merfish.obs["annot_comb"].astype(object)
# leiden annotation result
cell_idx = adata_ref_merfish.obs[~adata_ref_merfish.obs["modality"].isin(["Ref1", "Ref2"])].index.values.squeeze()
adata_merfish.obs.loc[cell_idx, SCANVI_PREDICTIONS_KEY] = adata_ref_merfish.obs.loc[cell_idx, "annot.level2"].values

# obtain merfish subtypes
adata_merfish_pp = adata_merfish[adata_merfish.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)"]
adata_merfish_ppc = adata_merfish[adata_merfish.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]

del adata_ref_merfish


# In[]
# -----------------------------------------------------------------------------------------
#
# Macrophage infiltration analysis
#
# -----------------------------------------------------------------------------------------
immune_subtype = "Macrophage"
annot_immune_infil = adata_merfish.obs[["annot_comb"]].astype(object)
annot_immune_infil.loc[~annot_immune_infil["annot_comb"].isin(["Basal", "Luminal"] + [immune_subtype]), "annot_comb"] = "1. Other"
annot_immune_infil.loc[annot_immune_infil["annot_comb"].isin(["Basal", "Luminal"]), "annot_comb"] = "2. Epithelial"
annot_immune_infil.loc[annot_immune_infil["annot_comb"].isin([immune_subtype]), "annot_comb"] = "3. " + immune_subtype

n_neighbors = 40
thresh = 20
annots_infil_pp = utils.class_infiltration(x_loc = adata_merfish_pp.obsm["spatial"], annots = np.array([x for x in annot_immune_infil.loc[adata_merfish_pp.obs.index,"annot_comb"]], dtype = object),\
                                     immune_annot = "3. " + immune_subtype, tumor_annot = "2. Epithelial", n_neighbors = n_neighbors, thresh = thresh)
        
annots_infil_ppc = utils.class_infiltration(x_loc = adata_merfish_ppc.obsm["spatial"], annots = np.array([x for x in annot_immune_infil.loc[adata_merfish_ppc.obs.index,"annot_comb"]], dtype = object),\
                                     immune_annot = "3. " + immune_subtype, tumor_annot = "2. Epithelial", n_neighbors = n_neighbors, thresh = thresh)

annot_immune_infil.loc[adata_merfish_pp.obs.index, "annot_comb"] = annots_infil_pp
annot_immune_infil.loc[adata_merfish_ppc.obs.index, "annot_comb"] = annots_infil_ppc
annot_immune_infil = annot_immune_infil.astype("category")

# In[]
cmap4colors = ListedColormap(colors = ["#e0e0e0", "#aacbeb", "#C81E3A", "#F2A6C1"])
# slist = [1.5, 1.5, 5, 5]
slist = [1.5, 1.5, 3, 3]
alpha_list = [0.7, 0.7, 1, 1]
fig = utils.plot_embeds(adata_merfish_pp.obsm["spatial"], annos = annot_immune_infil.loc[adata_merfish_pp.obs.index,:], figsize = (10, 5), s = slist, alpha = alpha_list, markerscale = 10, colormap = cmap4colors)
fig.savefig(res_dir + f"{immune_subtype}_infiltration_pp.png", dpi = 150, bbox_inches = "tight")
fig = utils.plot_embeds(adata_merfish_ppc.obsm["spatial"], annos = annot_immune_infil.loc[adata_merfish_ppc.obs.index,:], figsize = (10, 5), s = slist, alpha = alpha_list, markerscale = 10, colormap = cmap4colors)
fig.savefig(res_dir + f"{immune_subtype}_infiltration_ppc.png", dpi = 150, bbox_inches = "tight")

# NOTE: For percentage calculation, always remove the SV cells (not in the tme)
macro_status_pp, macro_status_counts_pp = np.unique(annots_infil_pp[adata_merfish_pp.obs["annot_comb"] != "SV"], return_counts = True)
macro_status_ppc, macro_status_counts_ppc = np.unique(annots_infil_ppc[adata_merfish_ppc.obs["annot_comb"] != "SV"], return_counts = True)

macro_status_pp = pd.DataFrame(index = macro_status_pp, data = macro_status_counts_pp[:, None], columns = ["counts"])
macro_status_ppc = pd.DataFrame(index = macro_status_ppc, data = macro_status_counts_ppc[:, None], columns = ["counts"])
macro_status_pp["pct"] = macro_status_pp["counts"]/np.sum(macro_status_pp["counts"]) * 100
macro_status_ppc["pct"] = macro_status_ppc["counts"]/np.sum(macro_status_ppc["counts"]) * 100

macro_counts_pp = macro_status_pp.loc["3. Macrophage (infil)", "counts"] + macro_status_pp.loc["3. Macrophage (not infil)", "counts"]
macro_counts_ppc = macro_status_ppc.loc["3. Macrophage (infil)", "counts"] + macro_status_ppc.loc["3. Macrophage (not infil)", "counts"]
macro_pct_pp = macro_status_pp.loc["3. Macrophage (infil)", "pct"] + macro_status_pp.loc["3. Macrophage (not infil)", "pct"]
macro_pct_ppc = macro_status_ppc.loc["3. Macrophage (infil)", "pct"] + macro_status_ppc.loc["3. Macrophage (not infil)", "pct"]

macro = pd.DataFrame(columns = ["counts", "pct", "cond"], index = ["PP", "PPC"], data = 0)
macro["cond"] = np.array(["PP", "PPC"])
macro["pct"] = np.array([macro_pct_pp, macro_pct_ppc])
macro["counts"] = np.array([macro_counts_pp, macro_counts_ppc])

sns.set_theme(font_scale=2)
fig = plt.figure(figsize = (7 * 2, 5))
ax = fig.subplots(nrows = 1, ncols = 2)
sns.barplot(data = macro, x = "cond", y = "pct", ax = ax[0])
sns.barplot(data = macro, x = "cond", y = "counts", ax = ax[1])
for i in ax[0].containers:
    ax[0].bar_label(i, fmt = "%.2f", fontsize = 15, color = "blue")
for i in ax[1].containers:
    ax[1].bar_label(i, fmt = "%d", fontsize = 15, color = "blue")
ax[0].set_xlabel(None)
ax[1].set_xlabel(None)
ax[0].set_ylabel("Pct/all cells (%)")
fig.suptitle("Macrophage Percentage (no SV)", fontsize = 20)
plt.tight_layout()
fig.savefig(res_dir + "macrophage_counts.png", dpi = 150, bbox_inches = "tight")

macro_status_pct_pp = [macro_status_pp.loc["3. Macrophage (not infil)", "counts"]/np.sum(macro_status_pp.loc["3. Macrophage (not infil)", "counts"] + macro_status_pp.loc["3. Macrophage (infil)", "counts"]) * 100,
                       macro_status_pp.loc["3. Macrophage (infil)", "counts"]/np.sum(macro_status_pp.loc["3. Macrophage (not infil)", "counts"] + macro_status_pp.loc["3. Macrophage (infil)", "counts"]) * 100]
macro_status_pct_ppc = [macro_status_ppc.loc["3. Macrophage (not infil)", "counts"]/np.sum(macro_status_ppc.loc["3. Macrophage (not infil)", "counts"] + macro_status_ppc.loc["3. Macrophage (infil)", "counts"]) * 100,
                       macro_status_ppc.loc["3. Macrophage (infil)", "counts"]/np.sum(macro_status_ppc.loc["3. Macrophage (not infil)", "counts"] + macro_status_ppc.loc["3. Macrophage (infil)", "counts"]) * 100]
macro = pd.DataFrame(columns = ["counts", "pct", "cond", "infil_status"], index = ["PP", "PP", "PPC", "PPC"], data = 0)
macro["cond"] = np.array(["PP", "PP", "PPC", "PPC"])
macro["infil_status"] = np.array(["not infil", "infil", "not infil", "infil"])
macro["pct"] = np.array(macro_status_pct_pp + macro_status_pct_ppc)
macro["counts"] = np.array([macro_status_pp.loc["3. Macrophage (not infil)", "counts"],
                            macro_status_pp.loc["3. Macrophage (infil)", "counts"],
                            macro_status_ppc.loc["3. Macrophage (not infil)", "counts"],
                            macro_status_ppc.loc["3. Macrophage (infil)", "counts"]])

sns.set_theme(font_scale=2)
fig = plt.figure(figsize = (7 * 2, 5))
ax = fig.subplots(nrows = 1, ncols = 2)
sns.barplot(data = macro, x = "cond", hue = "infil_status", y = "pct", ax = ax[0])
sns.barplot(data = macro, x = "cond", hue = "infil_status", y = "counts", ax = ax[1])
for i in ax[0].containers:
    ax[0].bar_label(i, fmt = "%.2f", fontsize = 15)
for i in ax[1].containers:
    ax[1].bar_label(i, fmt = "%d", fontsize = 15)
ax[0].set_xlabel(None)
ax[1].set_xlabel(None)
leg = ax[0].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
leg = ax[1].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))

fig.suptitle("Macrophage infiltration percentage & count", fontsize = 20)
ax[0].set_title("Pct of Macro (infil)", fontsize = 15)
ax[1].set_title("Count of Macro (infil)", fontsize = 15)
plt.tight_layout()
fig.savefig(res_dir + "macro_infil_counts.png", dpi = 150, bbox_inches = "tight")

matplotlib.rc_file_defaults()

# In[]
# Calculate the p-value of infiltration significance (ppc > pp)
pp_spatial = adata_merfish_pp.obsm["spatial"].copy()
ppc_spatial = adata_merfish_ppc.obsm["spatial"].copy()
windowsize = 500
stepsize = 200
pval, prop_infil1, prop_infil2, ppc_spatial_select, pp_spatial_select = utils.compare_infiltration_significance(spatial_loc1 = ppc_spatial, spatial_loc2 = pp_spatial, windowsize = windowsize, stepsize = stepsize, 
                                                                         annot_infil1 = annots_infil_ppc, annot_infil2 = annots_infil_pp, 
                                                                         name_infil = "3. Macrophage (infil)", name_remain = "3. Macrophage (not infil)")

# plot the kde plot 
fig = plt.figure(figsize = (10, 7))
ax = fig.add_subplot()
sns.histplot(prop_infil1, ax = ax, label = "PPC", element="step", alpha = 0.3)
sns.histplot(prop_infil2, ax = ax, label = "PP", element="step", alpha = 0.3)
ax.set_xlabel("Infiltration proportion")
ax.set_ylabel("Windows")
ax.legend(loc='upper left', prop={'size': 25}, frameon = False, bbox_to_anchor=(1.04, 1))
ax.set_title(f"P-value infiltration (PPC > PP): {pval:.3e}")
fig.savefig(res_dir + "macrophage_infiltration_significance.png", dpi = 150, bbox_inches = "tight")

# plot the selected locations
fig = plt.figure(figsize = (30, 12))
ax = fig.subplots(nrows = 1, ncols = 2)
ax[0].scatter(pp_spatial[:, 0], pp_spatial[:, 1], color = "grey", s = 3)
ax[0].scatter(pp_spatial_select[:, 0], pp_spatial_select[:, 1], color = "black", s = 3)
ax[0].scatter(pp_spatial[annots_infil_pp == "3. Macrophage (infil)", 0], pp_spatial[annots_infil_pp == "3. Macrophage (infil)", 1], color = "red", s = 3)
ax[0].scatter(pp_spatial[annots_infil_pp == "3. Macrophage (not infil)", 0], pp_spatial[annots_infil_pp == "3. Macrophage (not infil)", 1], color = "blue", s = 3)

ax[1].scatter(ppc_spatial[:, 0], ppc_spatial[:, 1], color = "grey", s = 3)
ax[1].scatter(ppc_spatial_select[:, 0], ppc_spatial_select[:, 1], color = "black", s = 3)
ax[1].scatter(ppc_spatial[annots_infil_ppc == "3. Macrophage (infil)", 0], ppc_spatial[annots_infil_ppc == "3. Macrophage (infil)", 1], color = "red", s = 3)
ax[1].scatter(ppc_spatial[annots_infil_ppc == "3. Macrophage (not infil)", 0], ppc_spatial[annots_infil_ppc == "3. Macrophage (not infil)", 1], color = "blue", s = 3)

ax[0].set_title("Selected window (black), PP")
ax[0].set_title("Selected window (black), PPC")
fig.suptitle("Red (infiltrated), Blue (not infiltrated), Macrophage")
fig.savefig(res_dir + "macrophage_infiltration_windows.png", dpi = 150, bbox_inches = "tight")

# In[]
# -----------------------------------------------------------------------------------------
#
# Macrophage subtypes infiltration analysis, 
# NOTE: start to use the subtype annotation generated from scanvi label transfer before
#
# -----------------------------------------------------------------------------------------
sns.set_theme()
annot_immune_infil["annot.sub.infil"] = adata_merfish.obs[SCANVI_PREDICTIONS_KEY].astype(object)
for barcode in annot_immune_infil.index.values:
    if annot_immune_infil.loc[barcode, "annot_comb"] == "1. Other":
        annot_immune_infil.loc[barcode, "annot.sub.infil"] = "1. Other"
    elif annot_immune_infil.loc[barcode, "annot_comb"] == "2. Epithelial":
        annot_immune_infil.loc[barcode, "annot.sub.infil"] = "2. Epithelial"
    elif annot_immune_infil.loc[barcode, "annot_comb"] == "3. Macrophage (not infil)":
        annot_immune_infil.loc[barcode, "annot.sub.infil"] = "3. " + annot_immune_infil.loc[barcode, "annot.sub.infil"] + " not infil"
    elif annot_immune_infil.loc[barcode, "annot_comb"] == "3. Macrophage (infil)":
        annot_immune_infil.loc[barcode, "annot.sub.infil"] = "3. " + annot_immune_infil.loc[barcode, "annot.sub.infil"] + " infil"

# NOTE: remove SV again for percentage calculation
macro_status_pp, macro_status_counts_pp = np.unique(annot_immune_infil.loc[(adata_merfish.obs["annot_comb"] != "SV") & (adata_merfish.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)"), "annot.sub.infil"].values, return_counts = True)
macro_status_ppc, macro_status_counts_ppc = np.unique(annot_immune_infil.loc[(adata_merfish.obs["annot_comb"] != "SV") & (adata_merfish.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"), "annot.sub.infil"].values, return_counts = True)

# proportion of infiltration for each subtypes
prop_df = pd.DataFrame(columns = ["prop", "ct", "gt"])
# select immune subtypes
prop_df["ct"] = ["M1 macro", "M2 macro"] * 2
prop_df["gt"] = ["PP"] * 2 + ["PPC"] * 2
prop_df["prop"] = 0
# NOTE: B population too small    
for ct in ["M1 macro", "M2 macro"]:
    prop_df.loc[(prop_df["ct"] == ct) & (prop_df["gt"] == "PP"), "prop"] = macro_status_counts_pp[macro_status_pp == f"3. {ct} infil"]/(macro_status_counts_pp[macro_status_pp == f"3. {ct} infil"] + macro_status_counts_pp[macro_status_pp == f"3. {ct} not infil"]) * 100
    prop_df.loc[(prop_df["ct"] == ct) & (prop_df["gt"] == "PPC"), "prop"] = macro_status_counts_ppc[macro_status_ppc == f"3. {ct} infil"]/(macro_status_counts_ppc[macro_status_ppc == f"3. {ct} infil"] + macro_status_counts_ppc[macro_status_ppc == f"3. {ct} not infil"]) * 100


fig = plt.figure(figsize = (7, 5))
ax = fig.subplots(nrows = 1, ncols = 1)
sns.barplot(prop_df, x = "ct", hue = "gt", y = "prop", ax = ax)
for i in ax.containers:
    ax.bar_label(i, fmt = "%.1f", fontsize = 15, color = "blue")
leg = ax.legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
ax.set_xlabel(None)
ax.set_ylabel("Infiltration Pct (%)")
# ax.set_title("Proportion of infiltration")

fig.savefig(res_dir + "macro_sub_infil_counts.png", dpi = 150, bbox_inches = "tight")

# proportion of infiltration for each subtypes over the whole population
prop_df = pd.DataFrame(columns = ["prop", "ct", "gt"])
# select immune subtypes
prop_df["ct"] = ["M1 macro", "M2 macro"] * 2
prop_df["gt"] = ["PP"] * 2 + ["PPC"] * 2
prop_df["prop"] = 0
# NOTE: B population too small    
for ct in ["M1 macro", "M2 macro"]:
    prop_df.loc[(prop_df["ct"] == ct) & (prop_df["gt"] == "PP"), "prop"] = macro_status_counts_pp[macro_status_pp == f"3. {ct} infil"]/sum(macro_status_counts_pp) * 100
    prop_df.loc[(prop_df["ct"] == ct) & (prop_df["gt"] == "PPC"), "prop"] = macro_status_counts_ppc[macro_status_ppc == f"3. {ct} infil"]/sum(macro_status_counts_ppc) * 100


fig = plt.figure(figsize = (7, 5))
ax = fig.subplots(nrows = 1, ncols = 1)
sns.barplot(prop_df, x = "ct", hue = "gt", y = "prop", ax = ax)
for i in ax.containers:
    ax.bar_label(i, fmt = "%.2f", fontsize = 15, color = "blue")
leg = ax.legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
ax.set_xlabel(None)
ax.set_ylabel("Infiltration Pct (%)")
# ax.set_title("Proportion of infiltration")

fig.savefig(res_dir + "macro_sub_infil_counts2.png", dpi = 150, bbox_inches = "tight")

matplotlib.rc_file_defaults()
# In[]
cmap_infil = ListedColormap(colors = ["#aacbeb", "#e0e0e0", "#ffffff", "#d8789b", "#f898fb", "#cf4f0e", "#ff7f0e", "#bcbd22", "#2ca02c", "#17becf", "#3f97d4"])
annot_immune_infil["annot.sub.infil"] = annot_immune_infil["annot.sub.infil"].astype("category")
fig = utils.plot_embeds(adata_merfish_pp.obsm["spatial"], annos = annot_immune_infil.loc[adata_merfish_pp.obs.index, ["annot.sub.infil"]], figsize = (17, 10), s = 3, alpha = 1, markerscale = 10, colormap = cmap_infil)
fig = utils.plot_embeds(adata_merfish_ppc.obsm["spatial"], annos = annot_immune_infil.loc[adata_merfish_ppc.obs.index, ["annot.sub.infil"]], figsize = (17, 10), s = 3, alpha = 1, markerscale = 10, colormap = cmap_infil)

cts = ["3. M1 macro", "3. M2 macro"]
ct_df = pd.DataFrame(columns = cts, index = annot_immune_infil.index, data = "1. Other")
for ct in cts:
    ct_df.loc[annot_immune_infil["annot.sub.infil"] == ct + " infil", ct] = ct + " infil"
    ct_df.loc[annot_immune_infil["annot.sub.infil"] == ct + " not infil", ct] = ct + " not infil"
    ct_df.loc[annot_immune_infil["annot.sub.infil"] == "1. Other", ct] = "1. Other"
    ct_df.loc[annot_immune_infil["annot.sub.infil"] == "2. Epithelial", ct] = "2. Epithelial"
    ct_df[ct] = ct_df[ct].astype("category")
cmap4colors = ListedColormap(colors = ["#e0e0e0", "#aacbeb", "#C81E3A", "#F2A6C1"])

# slist = [1.5, 1.5, 5, 5]
slist = [1.5, 1.5, 2, 2]
alpha_list = [0.7, 0.7, 1, 1]
fig = utils.plot_embeds(adata_merfish_pp.obsm["spatial"], annos = ct_df.loc[adata_merfish_pp.obs.index,:], figsize = (10, 5), s = slist, alpha = alpha_list, markerscale = 10, colormap = cmap4colors)
fig.savefig(res_dir + f"{immune_subtype}_sub_infiltration_pp.png", dpi = 150, bbox_inches = "tight")
fig = utils.plot_embeds(adata_merfish_ppc.obsm["spatial"], annos = ct_df.loc[adata_merfish_ppc.obs.index,:], figsize = (10, 5), s = slist, alpha = alpha_list, markerscale = 10, colormap = cmap4colors)
fig.savefig(res_dir + f"{immune_subtype}_sub_infiltration_ppc.png", dpi = 150, bbox_inches = "tight")

# In[]
# pp_spatial = adata_merfish_pp.obsm["spatial"].copy()
# ppc_spatial = adata_merfish_ppc.obsm["spatial"].copy()
# pval, prop_infil1, prop_infil2 = utils.compare_infiltration_significance(spatial_loc1 = ppc_spatial, spatial_loc2 = pp_spatial, windowsize = 1000, nstep = 100, 
#                                                                          annot_infil1 = ct_df.loc[adata_merfish_ppc.obs.index,"3. M1 macro"].values,
#                                                                          annot_infil2 = ct_df.loc[adata_merfish_pp.obs.index,"3. M1 macro"].values, 
#                                                                          name_infil = "3. M1 macro infil", name_remain = "3. M1 macro not infil")

# # plot the kde plot 
# fig = plt.figure(figsize = (10, 7))
# ax = fig.add_subplot()
# sns.histplot(prop_infil1, ax = ax, label = "PPC", element="step", alpha = 0.3)
# sns.histplot(prop_infil2, ax = ax, label = "PP", element="step", alpha = 0.3)
# ax.set_xlabel("Infiltration proportion")
# ax.set_ylabel("Windows")
# ax.legend(loc='upper left', prop={'size': 25}, frameon = False, bbox_to_anchor=(1.04, 1))
# ax.set_title(f"P-value infiltration (PPC > PP): {pval:.3e}")
# fig.savefig(res_dir + "m1_infiltration_significance.png", dpi = 150, bbox_inches = "tight")


# pval, prop_infil1, prop_infil2 = utils.compare_infiltration_significance(spatial_loc1 = ppc_spatial, spatial_loc2 = pp_spatial, windowsize = 2000, nstep = 10, 
#                                                                          annot_infil1 = ct_df.loc[adata_merfish_ppc.obs.index,"3. M2 macro"].values,
#                                                                          annot_infil2 = ct_df.loc[adata_merfish_pp.obs.index,"3. M2 macro"].values, 
#                                                                          name_infil = "3. M2 macro infil", name_remain = "3. M2 macro not infil")
# fig = plt.figure(figsize = (10, 7))
# ax = fig.add_subplot()
# sns.histplot(prop_infil1, ax = ax, label = "PPC", element="step", alpha = 0.3)
# sns.histplot(prop_infil2, ax = ax, label = "PP", element="step", alpha = 0.3)
# ax.set_xlabel("Infiltration proportion")
# ax.set_ylabel("Windows")
# ax.legend(loc='upper left', prop={'size': 25}, frameon = False, bbox_to_anchor=(1.04, 1))
# ax.set_title(f"P-value infiltration (PPC > PP): {pval:.3e}")
# fig.savefig(res_dir + "m2_infiltration_significance.png", dpi = 150, bbox_inches = "tight")



# In[]
# -----------------------------------------------------------------------------------------
#
# 2. Macrophage subtypes infiltration analysis, use molecular level count of markers
#
# -----------------------------------------------------------------------------------------
marker_m2 = ["Cd163", "Mrc1", "Ccl24", "Arg1", "Msr1", "Il10"]
marker_m1 = ["Il1b", "Il6", "Tnf", "Nos2", "Cxcl9"]

# molecule level calculation
normalize = True
if normalize:
    sc.pp.normalize_total(adata_merfish, target_sum = 10e4)
    sc.pp.log1p(adata_merfish)
else:
    adata_merfish.X = adata_merfish.layers["counts"]

adata_merfish_pp = adata_merfish[adata_merfish.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)"]
adata_merfish_ppc = adata_merfish[adata_merfish.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]

immune_subtype = "Macrophage"
annot_infil_pp = adata_merfish_pp.obs[["annot_comb"]].astype(object)
annot_infil_pp.loc[~annot_infil_pp["annot_comb"].isin(["Basal", "Luminal"] + [immune_subtype]), "annot_comb"] = "1. Other"
annot_infil_pp.loc[annot_infil_pp["annot_comb"].isin(["Basal", "Luminal"]), "annot_comb"] = "2. Epithelial"
annot_infil_pp.loc[annot_infil_pp["annot_comb"].isin([immune_subtype]), "annot_comb"] = "3. " + immune_subtype

annot_infil_pp["infiltration"] = utils.class_infiltration(x_loc = adata_merfish_pp.obsm["spatial"], annots = np.array([x for x in annot_infil_pp["annot_comb"]], dtype = object),\
                                           immune_annot = "3. " + immune_subtype, tumor_annot = "2. Epithelial", n_neighbors = 40, thresh = 30)

immune_subtype = "Macrophage"
annot_infil_ppc = adata_merfish_ppc.obs[["annot_comb"]].astype(object)
annot_infil_ppc.loc[~annot_infil_ppc["annot_comb"].isin(["Basal", "Luminal"] + [immune_subtype]), "annot_comb"] = "1. Other"
annot_infil_ppc.loc[annot_infil_ppc["annot_comb"].isin(["Basal", "Luminal"]), "annot_comb"] = "2. Epithelial"
annot_infil_ppc.loc[annot_infil_ppc["annot_comb"].isin([immune_subtype]), "annot_comb"] = "3. " + immune_subtype

annot_infil_ppc["infiltration"] = utils.class_infiltration(x_loc = adata_merfish_ppc.obsm["spatial"], annots = np.array([x for x in annot_infil_ppc["annot_comb"]], dtype = object),\
                                            immune_annot = "3. " + immune_subtype, tumor_annot = "2. Epithelial", n_neighbors = 40, thresh = 30)


# In[]
expr_m1_pp = adata_merfish_pp[:, "Il1b"].X.toarray().squeeze()
expr_m1_ppc = adata_merfish_ppc[:, "Il1b"].X.toarray().squeeze()

# expr_m2_pp = adata_merfish_pp[:, "Cd163"].X.toarray().squeeze()
# expr_m2_ppc = adata_merfish_ppc[:, "Cd163"].X.toarray().squeeze()
expr_m2_pp = adata_merfish_pp[:, "Mrc1"].X.toarray().squeeze()
expr_m2_ppc = adata_merfish_ppc[:, "Mrc1"].X.toarray().squeeze()


# Opt1. only consider the molecule within lymphoid cells
consider_all = False
if consider_all:
    cell_infil_pp = annot_infil_pp["infiltration"].isin(["3. Macrophage (infil)", "2. Epithelial"]).values
    cell_infil_ppc = annot_infil_ppc["infiltration"].isin(["3. Macrophage (infil)", "2. Epithelial"]).values
    cell_noinfil_pp = annot_infil_pp["infiltration"].isin(["3. Macrophage (not infil)", "1. Other"]).values
    cell_noinfil_ppc = annot_infil_ppc["infiltration"].isin(["3. Macrophage (not infil)", "1. Other"]).values
else:
    cell_infil_pp = (annot_infil_pp["infiltration"] == "3. Macrophage (infil)").values
    cell_infil_ppc = (annot_infil_ppc["infiltration"] == "3. Macrophage (infil)").values
    cell_noinfil_pp = (annot_infil_pp["infiltration"] == "3. Macrophage (not infil)").values
    cell_noinfil_ppc = (annot_infil_ppc["infiltration"] == "3. Macrophage (not infil)").values

infil_m2_pp = np.sum(expr_m2_pp[cell_infil_pp])
infil_m2_ppc = np.sum(expr_m2_ppc[cell_infil_ppc])
notinfil_m2_pp = np.sum(expr_m2_pp[cell_noinfil_pp])
notinfil_m2_ppc = np.sum(expr_m2_ppc[cell_noinfil_ppc])

infil_m1_pp = np.sum(expr_m1_pp[cell_infil_pp])
infil_m1_ppc = np.sum(expr_m1_ppc[cell_infil_ppc])
notinfil_m1_pp = np.sum(expr_m1_pp[cell_noinfil_pp])
notinfil_m1_ppc = np.sum(expr_m1_ppc[cell_noinfil_ppc])

# proportion of infiltration for each subtypes
prop_df = pd.DataFrame(columns = ["ct", "gt", "prop", "total"])
# select immune subtypes
prop_df["ct"] = ["M1", "M2"] * 2
prop_df["gt"] = ["PP"] * 2 + ["PPC"] * 2
prop_df["prop"] = 0.0
prop_df["total"] = 0.0

# total expression level of infiltrated over total expression level of all
prop_df.loc[(prop_df["ct"] == "M1") & (prop_df["gt"] == "PP"), "prop"] = infil_m1_pp/(infil_m1_pp + notinfil_m1_pp)
prop_df.loc[(prop_df["ct"] == "M1") & (prop_df["gt"] == "PPC"), "prop"] = infil_m1_ppc/(infil_m1_ppc + notinfil_m1_ppc)
prop_df.loc[(prop_df["ct"] == "M2") & (prop_df["gt"] == "PP"), "prop"] = infil_m2_pp/(infil_m2_pp + notinfil_m2_pp)
prop_df.loc[(prop_df["ct"] == "M2") & (prop_df["gt"] == "PPC"), "prop"] = infil_m2_ppc/(infil_m2_ppc + notinfil_m2_ppc)

prop_df.loc[(prop_df["ct"] == "M1") & (prop_df["gt"] == "PP"), "total"] = infil_m1_pp
prop_df.loc[(prop_df["ct"] == "M1") & (prop_df["gt"] == "PPC"), "total"] = infil_m1_ppc
prop_df.loc[(prop_df["ct"] == "M2") & (prop_df["gt"] == "PP"), "total"] = infil_m2_pp
prop_df.loc[(prop_df["ct"] == "M2") & (prop_df["gt"] == "PPC"), "total"] = infil_m2_ppc

print(prop_df)

# In[]
sns.set_theme(font_scale = 1.5)
fig = plt.figure(figsize = (15, 7))
axs = fig.subplots(nrows = 1, ncols = 2)
sns.barplot(data = prop_df, x = "ct", hue = "gt", y = "prop", ax = axs[0])
sns.barplot(data = prop_df, x = "ct", hue = "gt", y = "total", ax = axs[1])
for i in axs[0].containers:
    axs[0].bar_label(i, fmt = "%.3f", fontsize = 15, color = "blue")
for i in axs[1].containers:
    axs[1].bar_label(i, fmt = "%d", fontsize = 15, color = "blue")
leg = axs[0].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
leg = axs[1].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
axs[0].set_xlabel(None)
axs[0].set_ylabel("Molecule prop")
axs[1].set_xlabel(None)
axs[1].set_ylabel("Molecule count")
plt.tight_layout()

if normalize:
    fig.savefig(res_dir + "total_molecule_normalize.png")
else:
    fig.savefig(res_dir + "total_molecule.png")

matplotlib.rc_file_defaults()
# In[]
# TODO: DE analysis for the infiltrated and not-infiltrated macrophage subtypes



# In[]
# TODO: since it is harder to separate the M1 from M2 population (continuous process), compare the expression level of the markers in infiltrated and not infiltrated macrophage


# %%
