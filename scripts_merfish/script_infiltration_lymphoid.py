# In[]
import pandas as pd
import numpy as np 
import scanpy as sc
import sys, os

PROJECT_DIR = "/project/zzhang834/Prostate_Cancer/"
sys.path.append(PROJECT_DIR)
import utils
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import matplotlib

import seaborn as sns

# In[]
# Load MerFish data
dataset = "merfish0617"
# dataset = "merfish0626"
nsamples_scanvi = 300
data_dir = PROJECT_DIR + f"results_merfish/results_{dataset}_proseg/annot_{nsamples_scanvi}_combined/"
res_dir = PROJECT_DIR + f"results_merfish/results_{dataset}_proseg/infiltration_lymph/"
adata_merfish = sc.read_h5ad(data_dir + "scanvi/adata_merfish_combfilter.h5ad")

# load subtype annotation results, annot.level2 to record the Lymphoid subtypes
adata_ref_merfish = sc.read_h5ad(data_dir + "scanvi_lymph/adata_merfish_lymph.h5ad")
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
# ------------------------------------------------------------------------------------------------------
#
# Immune infiltration, check the infiltration of lymphoid cell in epithelial tissue
#
# ------------------------------------------------------------------------------------------------------
immune_subtype = "Lymphoid"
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
# NOTE: Compare infiltration across conditions
cmap4colors = ListedColormap(colors = ["#e0e0e0", "#aacbeb", "#C81E3A", "#F2A6C1"])
# slist = [1.5, 1.5, 7, 7]
slist = [1.5, 1.5, 3, 3]
alpha_list = [0.7, 0.7, 1, 1]
fig = utils.plot_embeds(adata_merfish_pp.obsm["spatial"], annos = annot_immune_infil.loc[adata_merfish_pp.obs.index,:], figsize = (10, 5), s = slist, alpha = alpha_list, markerscale = 10, colormap = cmap4colors)
fig.savefig(res_dir + f"{immune_subtype}_infiltration_pp.png", dpi = 250, bbox_inches = "tight")
fig = utils.plot_embeds(adata_merfish_ppc.obsm["spatial"], annos = annot_immune_infil.loc[adata_merfish_ppc.obs.index,:], figsize = (10, 5), s = slist, alpha = alpha_list, markerscale = 10, colormap = cmap4colors)
fig.savefig(res_dir + f"{immune_subtype}_infiltration_ppc.png", dpi = 250, bbox_inches = "tight")

# NOTE: first step is remove SV cells, should not be included in the percentage calculation
lymph_status_pp, lymph_status_counts_pp = np.unique(annots_infil_pp[adata_merfish_pp.obs["annot_comb"] != "SV"], return_counts = True)
lymph_status_ppc, lymph_status_counts_ppc = np.unique(annots_infil_ppc[adata_merfish_ppc.obs["annot_comb"] != "SV"], return_counts = True)

lymph_status_pp = pd.DataFrame(index = lymph_status_pp, data = lymph_status_counts_pp[:, None], columns = ["counts"])
lymph_status_ppc = pd.DataFrame(index = lymph_status_ppc, data = lymph_status_counts_ppc[:, None], columns = ["counts"])
lymph_status_pp["pct"] = lymph_status_pp["counts"] / np.sum(lymph_status_pp["counts"]) * 100
lymph_status_ppc["pct"] = lymph_status_ppc["counts"] / np.sum(lymph_status_ppc["counts"]) * 100

lymph_counts_pp = lymph_status_pp.loc["3. Lymphoid (infil)", "counts"] + lymph_status_pp.loc["3. Lymphoid (not infil)", "counts"]
lymph_counts_ppc = lymph_status_ppc.loc["3. Lymphoid (infil)", "counts"] + lymph_status_ppc.loc["3. Lymphoid (not infil)", "counts"]
lymph_pct_pp = lymph_status_pp.loc["3. Lymphoid (infil)", "pct"] + lymph_status_pp.loc["3. Lymphoid (not infil)", "pct"]
lymph_pct_ppc = lymph_status_ppc.loc["3. Lymphoid (infil)", "pct"] + lymph_status_ppc.loc["3. Lymphoid (not infil)", "pct"]

lymph = pd.DataFrame(columns = ["counts", "pct", "cond"], index = ["PP", "PPC"], data = 0)
lymph["cond"] = np.array(["PP", "PPC"])
lymph["pct"] = np.array([lymph_pct_pp, lymph_pct_ppc])
lymph["counts"] = np.array([lymph_counts_pp, lymph_counts_ppc])

sns.set_theme(font_scale=2)
fig = plt.figure(figsize = (7 * 2, 5))
ax = fig.subplots(nrows = 1, ncols = 2)
sns.barplot(data = lymph, x = "cond", y = "pct", ax = ax[0], width = 0.6)
sns.barplot(data = lymph, x = "cond", y = "counts", ax = ax[1], width = 0.6)
for i in ax[0].containers:
    ax[0].bar_label(i, fmt = "%.2f", fontsize = 15, color = "blue")
for i in ax[1].containers:
    ax[1].bar_label(i, fmt = "%d", fontsize = 15, color = "blue")
ax[0].set_xlabel(None)
ax[1].set_xlabel(None)
ax[0].set_ylabel("Pct/all cells (%)")
fig.suptitle("Lymphoid Percentage (no SV)", fontsize = 20)
plt.tight_layout()
fig.savefig(res_dir + "lymph_counts.png", dpi = 150, bbox_inches = "tight")

lymph_status_pct_pp = [lymph_status_pp.loc["3. Lymphoid (not infil)", "counts"]/np.sum(lymph_status_pp.loc["3. Lymphoid (not infil)", "counts"] + lymph_status_pp.loc["3. Lymphoid (infil)", "counts"]) * 100,
                       lymph_status_pp.loc["3. Lymphoid (infil)", "counts"]/np.sum(lymph_status_pp.loc["3. Lymphoid (not infil)", "counts"] + lymph_status_pp.loc["3. Lymphoid (infil)", "counts"]) * 100]
lymph_status_pct_ppc = [lymph_status_ppc.loc["3. Lymphoid (not infil)", "counts"]/np.sum(lymph_status_ppc.loc["3. Lymphoid (not infil)", "counts"] + lymph_status_ppc.loc["3. Lymphoid (infil)", "counts"]) * 100,
                       lymph_status_ppc.loc["3. Lymphoid (infil)", "counts"]/np.sum(lymph_status_ppc.loc["3. Lymphoid (not infil)", "counts"] + lymph_status_ppc.loc["3. Lymphoid (infil)", "counts"]) * 100]
lymph = pd.DataFrame(columns = ["counts", "pct", "cond", "infil_status"], index = ["PP", "PP", "PPC", "PPC"], data = 0)
lymph["cond"] = np.array(["PP", "PP", "PPC", "PPC"])
lymph["infil_status"] = np.array(["not infil", "infil", "not infil", "infil"])
lymph["pct"] = np.array(lymph_status_pct_pp + lymph_status_pct_ppc)
lymph["counts"] = np.array([lymph_status_pp.loc["3. Lymphoid (not infil)", "counts"],
                            lymph_status_pp.loc["3. Lymphoid (infil)", "counts"],
                            lymph_status_ppc.loc["3. Lymphoid (not infil)", "counts"],
                            lymph_status_ppc.loc["3. Lymphoid (infil)", "counts"]])

fig = plt.figure(figsize = (7 * 2, 5))
ax = fig.subplots(nrows = 1, ncols = 2)
sns.barplot(data = lymph, x = "cond", hue = "infil_status", y = "pct", ax = ax[0])
sns.barplot(data = lymph, x = "cond", hue = "infil_status", y = "counts", ax = ax[1])
for i in ax[0].containers:
    ax[0].bar_label(i, fmt = "%.2f", fontsize = 15)
for i in ax[1].containers:
    ax[1].bar_label(i, fmt = "%d", fontsize = 15)
ax[0].set_xlabel(None)
ax[1].set_xlabel(None)
ax[0].set_ylabel("Pct/all lymphoid (%)")
ax[1].set_ylabel(None)
leg = ax[0].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
leg = ax[1].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))

fig.suptitle("Lymphoid infiltration percentage & count", fontsize = 20)
ax[0].set_title("Pct of Lymph (infil)", fontsize = 15)
ax[1].set_title("Count of Lymph (infil)", fontsize = 15)
plt.tight_layout()
fig.savefig(res_dir + "lymph_infil_counts.png", dpi = 150, bbox_inches = "tight")

matplotlib.rc_file_defaults()

# In[]
# NOTE: Calculate the p-value of infiltration significance (ppc > pp)
pp_spatial = adata_merfish_pp.obsm["spatial"].copy()
ppc_spatial = adata_merfish_ppc.obsm["spatial"].copy()
windowsize = 500
stepsize = 200
pval, prop_infil1, prop_infil2, ppc_spatial_select, pp_spatial_select = utils.compare_infiltration_significance(spatial_loc1 = ppc_spatial, spatial_loc2 = pp_spatial, windowsize = windowsize, stepsize = stepsize, 
                                                                                                                annot_infil1 = annots_infil_ppc, annot_infil2 = annots_infil_pp, 
                                                                                                                name_infil = "3. Lymphoid (infil)", name_remain = "3. Lymphoid (not infil)")
# plot the kde plot 
fig = plt.figure(figsize = (10, 7))
ax = fig.add_subplot()
sns.histplot(prop_infil1, ax = ax, label = "PPC", element="step", alpha = 0.3)
sns.histplot(prop_infil2, ax = ax, label = "PP", element="step", alpha = 0.3)
ax.set_xlabel("Infiltration proportion")
ax.set_ylabel("Windows")
ax.legend(loc='upper left', prop={'size': 25}, frameon = False, bbox_to_anchor=(1.04, 1))
ax.set_title(f"P-value infiltration (PPC > PP): {pval:.3e}")
fig.savefig(res_dir + "lymphoid_infiltration_significance.png", dpi = 150, bbox_inches = "tight")


# plot the selected locations
fig = plt.figure(figsize = (30, 12))
ax = fig.subplots(nrows = 1, ncols = 2)
ax[0].scatter(pp_spatial[:, 0], pp_spatial[:, 1], color = "grey", s = 3)
ax[0].scatter(pp_spatial_select[:, 0], pp_spatial_select[:, 1], color = "black", s = 3)
ax[0].scatter(pp_spatial[annots_infil_pp == "3. Lymphoid (infil)", 0], pp_spatial[annots_infil_pp == "3. Lymphoid (infil)", 1], color = "red", s = 3)
ax[0].scatter(pp_spatial[annots_infil_pp == "3. Lymphoid (not infil)", 0], pp_spatial[annots_infil_pp == "3. Lymphoid (not infil)", 1], color = "blue", s = 3)

ax[1].scatter(ppc_spatial[:, 0], ppc_spatial[:, 1], color = "grey", s = 3)
ax[1].scatter(ppc_spatial_select[:, 0], ppc_spatial_select[:, 1], color = "black", s = 3)
ax[1].scatter(ppc_spatial[annots_infil_ppc == "3. Lymphoid (infil)", 0], ppc_spatial[annots_infil_ppc == "3. Lymphoid (infil)", 1], color = "red", s = 3)
ax[1].scatter(ppc_spatial[annots_infil_ppc == "3. Lymphoid (not infil)", 0], ppc_spatial[annots_infil_ppc == "3. Lymphoid (not infil)", 1], color = "blue", s = 3)

ax[0].set_title("Selected window (black), PP")
ax[1].set_title("Selected window (black), PPC")
fig.suptitle("Red (infiltrated), Blue (not infiltrated), Lymphoid")
fig.savefig(res_dir + "lymphoid_infiltration_windows.png", dpi = 150, bbox_inches = "tight")

# In[]
# -----------------------------------------------------------------------------------------
#
# 1. Lymphoid subtypes infiltration analysis, 
# NOTE: start to use the subtype annotation generated from scanvi label transfer before
#
# -----------------------------------------------------------------------------------------
# calculate the pie chart of infiltrated lymphoid subtypes
sns.set_theme()
annot_immune_infil["annot.sub.infil"] = adata_merfish.obs[SCANVI_PREDICTIONS_KEY].astype(object)
for barcode in annot_immune_infil.index.values:
    if annot_immune_infil.loc[barcode, "annot_comb"] == "1. Other":
        annot_immune_infil.loc[barcode, "annot.sub.infil"] = "1. Other"
    elif annot_immune_infil.loc[barcode, "annot_comb"] == "2. Epithelial":
        annot_immune_infil.loc[barcode, "annot.sub.infil"] = "2. Epithelial"
    elif annot_immune_infil.loc[barcode, "annot_comb"] == "3. Lymphoid (not infil)":
        annot_immune_infil.loc[barcode, "annot.sub.infil"] = "3. " + annot_immune_infil.loc[barcode, "annot.sub.infil"] + " not infil"
    elif annot_immune_infil.loc[barcode, "annot_comb"] == "3. Lymphoid (infil)":
        annot_immune_infil.loc[barcode, "annot.sub.infil"] = "3. " + annot_immune_infil.loc[barcode, "annot.sub.infil"] + " infil"

# NOTE: remove SV again for percentage calculation
lymph_status_pp = annot_immune_infil.loc[(adata_merfish.obs["annot_comb"] != "SV") & (adata_merfish.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)"), "annot.sub.infil"].values
lymph_status_ppc = annot_immune_infil.loc[(adata_merfish.obs["annot_comb"] != "SV") & (adata_merfish.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"), "annot.sub.infil"].values


# proportion of infiltration for each subtypes
prop_df = pd.DataFrame(columns = ["prop", "ct", "gt"])
# select immune subtypes
prop_df["ct"] = ["CD4 T", "CD8 T", "DN T", "NK", "B"] * 2
prop_df["gt"] = ["PP"] * 5 + ["PPC"] * 5
prop_df["prop"] = 0
# NOTE: B population too small    
for ct in ["CD4 T", "CD8 T", "DN T", "NK"]:
    prop_df.loc[(prop_df["ct"] == ct) & (prop_df["gt"] == "PP"), "prop"] = np.sum(lymph_status_pp == f"3. {ct} infil")/np.sum((lymph_status_pp == f"3. {ct} infil") | (lymph_status_pp == f"3. {ct} not infil")) * 100
    prop_df.loc[(prop_df["ct"] == ct) & (prop_df["gt"] == "PPC"), "prop"] = np.sum(lymph_status_ppc == f"3. {ct} infil")/np.sum((lymph_status_ppc == f"3. {ct} infil") | (lymph_status_ppc == f"3. {ct} not infil")) * 100


fig = plt.figure(figsize = (7, 5))
ax = fig.subplots(nrows = 1, ncols = 1)
sns.barplot(prop_df, x = "ct", hue = "gt", y = "prop", ax = ax)
for i in ax.containers:
    ax.bar_label(i, fmt = "%.1f", fontsize = 15, color = "blue")
leg = ax.legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
ax.set_xlabel(None)
ax.set_ylabel("Infiltration Pct (%)")
# ax.set_title("Proportion of infiltration")

fig.savefig(res_dir + "lymph_sub_infil_counts.png", dpi = 150, bbox_inches = "tight")

# proportion of infiltration for each subtypes over the whole population
prop_df = pd.DataFrame(columns = ["prop", "ct", "gt"])
# select immune subtypes
prop_df["ct"] = ["CD4 T", "CD8 T", "DN T", "NK", "B"] * 2
prop_df["gt"] = ["PP"] * 5 + ["PPC"] * 5
prop_df["prop"] = 0
# NOTE: B population too small    
for ct in ["CD4 T", "CD8 T", "DN T", "NK"]:
    prop_df.loc[(prop_df["ct"] == ct) & (prop_df["gt"] == "PP"), "prop"] = np.sum(lymph_status_pp == f"3. {ct} infil")/len(lymph_status_pp) * 100
    prop_df.loc[(prop_df["ct"] == ct) & (prop_df["gt"] == "PPC"), "prop"] = np.sum(lymph_status_ppc == f"3. {ct} infil")/len(lymph_status_pp) * 100


fig = plt.figure(figsize = (7, 5))
ax = fig.subplots(nrows = 1, ncols = 1)
sns.barplot(prop_df, x = "ct", hue = "gt", y = "prop", ax = ax)
# for i in ax.containers:
#     ax.bar_label(i, fmt = "%.3f", fontsize = 15, color = "blue")
leg = ax.legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
ax.set_xlabel(None)
ax.set_ylabel("Infiltration Pct (%)")
# ax.set_title("Proportion of infiltration")

fig.savefig(res_dir + "lymph_sub_infil_counts2.png", dpi = 150, bbox_inches = "tight")
matplotlib.rc_file_defaults()

# In[]
cmap_infil = ListedColormap(colors = ["#aacbeb", "#e0e0e0", "#ffffff", "#d8789b", "#f898fb", "#cf4f0e", "#ff7f0e", "#bcbd22", "#2ca02c", "#17becf", "#3f97d4"])
annot_immune_infil["annot.sub.infil"] = annot_immune_infil["annot.sub.infil"].astype("category")
fig = utils.plot_embeds(adata_merfish_pp.obsm["spatial"], annos = annot_immune_infil.loc[adata_merfish_pp.obs.index, ["annot.sub.infil"]], figsize = (17, 10), s = 3, alpha = 1, markerscale = 10, colormap = cmap_infil)
fig = utils.plot_embeds(adata_merfish_ppc.obsm["spatial"], annos = annot_immune_infil.loc[adata_merfish_ppc.obs.index, ["annot.sub.infil"]], figsize = (17, 10), s = 3, alpha = 1, markerscale = 10, colormap = cmap_infil)

# cts = ["3. B", "3. CD4 T", "3. CD8 T", "3. DN T", "3. NK"]
cts = ["3. CD4 T", "3. CD8 T"]
ct_df = pd.DataFrame(columns = cts, index = annot_immune_infil.index, data = "1. Other")
for ct in cts:
    ct_df.loc[annot_immune_infil["annot.sub.infil"] == ct + " infil", ct] = ct + " infil"
    ct_df.loc[annot_immune_infil["annot.sub.infil"] == ct + " not infil", ct] = ct + " not infil"
    ct_df.loc[annot_immune_infil["annot.sub.infil"] == "1. Other", ct] = "1. Other"
    ct_df.loc[annot_immune_infil["annot.sub.infil"] == "2. Epithelial", ct] = "2. Epithelial"
    ct_df[ct] = ct_df[ct].astype("category")
cmap4colors = ListedColormap(colors = ["#e0e0e0", "#aacbeb", "#C81E3A", "#F2A6C1"])

# slist = [1.5, 1.5, 7, 7]
slist = [1.5, 1.5, 3, 3]
alpha_list = [0.7, 0.7, 1, 1]
fig = utils.plot_embeds(adata_merfish_pp.obsm["spatial"], annos = ct_df.loc[adata_merfish_pp.obs.index,:], figsize = (10, 5), s = slist, alpha = alpha_list, markerscale = 20, colormap = cmap4colors)
fig.savefig(res_dir + f"{immune_subtype}_sub_infiltration_pp.png", dpi = 150, bbox_inches = "tight")
fig = utils.plot_embeds(adata_merfish_ppc.obsm["spatial"], annos = ct_df.loc[adata_merfish_ppc.obs.index,:], figsize = (10, 5), s = slist, alpha = alpha_list, markerscale = 20, colormap = cmap4colors)
fig.savefig(res_dir + f"{immune_subtype}_sub_infiltration_ppc.png", dpi = 150, bbox_inches = "tight")

# In[]
# pp_spatial = adata_merfish_pp.obsm["spatial"].copy()
# ppc_spatial = adata_merfish_ppc.obsm["spatial"].copy()
# windowsize = 500
# stepsize = 200
# for ct in cts:
#     print(ct)
#     annots_infil_ppc = ct_df.loc[adata_merfish_ppc.obs.index, ct].values
#     annots_infil_pp = ct_df.loc[adata_merfish_pp.obs.index, ct].values
#     pval, prop_infil1, prop_infil2, ppc_spatial_select, pp_spatial_select = utils.compare_infiltration_significance(spatial_loc1 = ppc_spatial, spatial_loc2 = pp_spatial, windowsize = windowsize, stepsize = stepsize, 
#                                                                                                                     annot_infil1 = annots_infil_ppc,
#                                                                                                                     annot_infil2 = annots_infil_pp, 
#                                                                                                                     name_infil = ct + " infil", name_remain = ct + " not infil")
    
#     fig = plt.figure(figsize = (10, 7))
#     ax = fig.add_subplot()
#     sns.histplot(prop_infil1, ax = ax, label = "PPC", element="step", alpha = 0.3)
#     sns.histplot(prop_infil2, ax = ax, label = "PP", element="step", alpha = 0.3)
#     ax.set_xlabel("Infiltration proportion")
#     ax.set_ylabel("Windows")
#     ax.legend(loc='upper left', prop={'size': 25}, frameon = False, bbox_to_anchor=(1.04, 1))
#     ax.set_title(f"{ct.split(". ")[1]}, P-value infiltration (PPC > PP): {pval:.3e}")
#     fig.savefig(res_dir + f"{ct}_infiltration_significance.png", dpi = 150, bbox_inches = "tight")


#     # plot the selected locations
#     fig = plt.figure(figsize = (30, 12))
#     ax = fig.subplots(nrows = 1, ncols = 2)
#     ax[0].scatter(pp_spatial[:, 0], pp_spatial[:, 1], color = "grey", s = 3)
#     ax[0].scatter(pp_spatial_select[:, 0], pp_spatial_select[:, 1], color = "black", s = 3)
#     ax[0].scatter(pp_spatial[annots_infil_pp == ct + " infil", 0], pp_spatial[annots_infil_pp == ct + " infil", 1], color = "red", s = 3)
#     ax[0].scatter(pp_spatial[annots_infil_pp == ct + " not infil", 0], pp_spatial[annots_infil_pp == ct + " not infil", 1], color = "blue", s = 3)

#     ax[1].scatter(ppc_spatial[:, 0], ppc_spatial[:, 1], color = "grey", s = 3)
#     ax[1].scatter(ppc_spatial_select[:, 0], ppc_spatial_select[:, 1], color = "black", s = 3)
#     ax[1].scatter(ppc_spatial[annots_infil_ppc == ct + " infil", 0], ppc_spatial[annots_infil_ppc == ct + " infil", 1], color = "red", s = 3)
#     ax[1].scatter(ppc_spatial[annots_infil_ppc == ct + " not infil", 0], ppc_spatial[annots_infil_ppc == ct + " not infil", 1], color = "blue", s = 3)

#     ax[0].set_title("Selected window (black), PP")
#     ax[0].set_title("Selected window (black), PPC")
#     fig.suptitle(f"Red (infiltrated), Blue (not infiltrated), {ct}")
#     fig.savefig(res_dir + f"{ct}_infiltration_windows.png", dpi = 150, bbox_inches = "tight")



# In[]
# -----------------------------------------------------------------------------------------
#
# 2. Lymphoid subtypes infiltration analysis, use molecular level count of markers
#
# -----------------------------------------------------------------------------------------
# molecule level calculation
for normalize in [True, False]:
    if normalize:
        sc.pp.normalize_total(adata_merfish, target_sum = 10e4)
        sc.pp.log1p(adata_merfish)
    else:
        adata_merfish.X = adata_merfish.layers["counts"].copy()

    adata_merfish_pp = adata_merfish[adata_merfish.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)"]
    adata_merfish_ppc = adata_merfish[adata_merfish.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]

    immune_subtype = "Lymphoid"
    annot_infil_pp = adata_merfish_pp.obs[["annot_comb"]].astype(object)
    annot_infil_pp.loc[~annot_infil_pp["annot_comb"].isin(["Basal", "Luminal"] + [immune_subtype]), "annot_comb"] = "1. Other"
    annot_infil_pp.loc[annot_infil_pp["annot_comb"].isin(["Basal", "Luminal"]), "annot_comb"] = "2. Epithelial"
    annot_infil_pp.loc[annot_infil_pp["annot_comb"].isin([immune_subtype]), "annot_comb"] = "3. " + immune_subtype

    annot_infil_pp["infiltration"] = utils.class_infiltration(x_loc = adata_merfish_pp.obsm["spatial"], annots = np.array([x for x in annot_infil_pp["annot_comb"]], dtype = object),\
                                            immune_annot = "3. " + immune_subtype, tumor_annot = "2. Epithelial", n_neighbors = 40, thresh = 30)

    immune_subtype = "Lymphoid"
    annot_infil_ppc = adata_merfish_ppc.obs[["annot_comb"]].astype(object)
    annot_infil_ppc.loc[~annot_infil_ppc["annot_comb"].isin(["Basal", "Luminal"] + [immune_subtype]), "annot_comb"] = "1. Other"
    annot_infil_ppc.loc[annot_infil_ppc["annot_comb"].isin(["Basal", "Luminal"]), "annot_comb"] = "2. Epithelial"
    annot_infil_ppc.loc[annot_infil_ppc["annot_comb"].isin([immune_subtype]), "annot_comb"] = "3. " + immune_subtype

    annot_infil_ppc["infiltration"] = utils.class_infiltration(x_loc = adata_merfish_ppc.obsm["spatial"], annots = np.array([x for x in annot_infil_ppc["annot_comb"]], dtype = object),\
                                                immune_annot = "3. " + immune_subtype, tumor_annot = "2. Epithelial", n_neighbors = 40, thresh = 30)

    # CD4 T cells, marker is CD4
    expr_cd4_pp = adata_merfish_pp[:, "Cd4"].X.toarray().squeeze()
    expr_cd4_ppc = adata_merfish_ppc[:, "Cd4"].X.toarray().squeeze()
    expr_cd8a_pp = adata_merfish_pp[:, "Cd8a"].X.toarray().squeeze()
    expr_cd8a_ppc = adata_merfish_ppc[:, "Cd8a"].X.toarray().squeeze()
    expr_cd8_pp = adata_merfish_pp[:, "Cd8a"].X.toarray().squeeze() + adata_merfish_pp[:, "Cd8b1"].X.toarray().squeeze()
    expr_cd8_ppc = adata_merfish_ppc[:, "Cd8a"].X.toarray().squeeze() + adata_merfish_ppc[:, "Cd8b1"].X.toarray().squeeze()

    # Opt1. only consider the molecule within lymphoid cells
    consider_all = False
    if consider_all:
        cell_infil_pp = annot_infil_pp["infiltration"].isin(["3. Lymphoid (infil)", "2. Epithelial"]).values
        cell_infil_ppc = annot_infil_ppc["infiltration"].isin(["3. Lymphoid (infil)", "2. Epithelial"]).values
        cell_noinfil_pp = annot_infil_pp["infiltration"].isin(["3. Lymphoid (not infil)", "1. Other"]).values
        cell_noinfil_ppc = annot_infil_ppc["infiltration"].isin(["3. Lymphoid (not infil)", "1. Other"]).values
    else:
        cell_infil_pp = (annot_infil_pp["infiltration"] == "3. Lymphoid (infil)").values
        cell_infil_ppc = (annot_infil_ppc["infiltration"] == "3. Lymphoid (infil)").values
        cell_noinfil_pp = (annot_infil_pp["infiltration"] == "3. Lymphoid (not infil)").values
        cell_noinfil_ppc = (annot_infil_ppc["infiltration"] == "3. Lymphoid (not infil)").values

    infil_cd4_pp = np.sum(expr_cd4_pp[cell_infil_pp])
    infil_cd4_ppc = np.sum(expr_cd4_ppc[cell_infil_ppc])
    notinfil_cd4_pp = np.sum(expr_cd4_pp[cell_noinfil_pp])
    notinfil_cd4_ppc = np.sum(expr_cd4_ppc[cell_noinfil_ppc])

    infil_cd8a_pp = np.sum(expr_cd8a_pp[cell_infil_pp])
    infil_cd8a_ppc = np.sum(expr_cd8a_ppc[cell_infil_ppc])
    notinfil_cd8a_pp = np.sum(expr_cd8a_pp[cell_noinfil_pp])
    notinfil_cd8a_ppc = np.sum(expr_cd8a_ppc[cell_noinfil_ppc])

    # infil_cd8_pp = np.sum(expr_cd8_pp[(annot_infil_pp["infiltration"] == "3. Lymphoid (infil)").values])
    # infil_cd8_ppc = np.sum(expr_cd8_ppc[(annot_infil_ppc["infiltration"] == "3. Lymphoid (infil)").values])
    # notinfil_cd8_pp = np.sum(expr_cd8_pp[(annot_infil_pp["infiltration"] == "3. Lymphoid (not infil)").values])
    # notinfil_cd8_ppc = np.sum(expr_cd8_ppc[(annot_infil_ppc["infiltration"] == "3. Lymphoid (not infil)").values])

    # proportion of infiltration for each subtypes
    prop_df = pd.DataFrame(columns = ["ct", "gt", "prop", "total"])
    # select immune subtypes
    prop_df["ct"] = ["CD4 T", "CD8 T"] * 2
    prop_df["gt"] = ["PP"] * 2 + ["PPC"] * 2
    prop_df["prop"] = 0.0
    prop_df["total"] = 0.0

    # total expression level of infiltrated over total expression level of all
    prop_df.loc[(prop_df["ct"] == "CD4 T") & (prop_df["gt"] == "PP"), "prop"] = infil_cd4_pp/(infil_cd4_pp + notinfil_cd4_pp)
    prop_df.loc[(prop_df["ct"] == "CD4 T") & (prop_df["gt"] == "PPC"), "prop"] = infil_cd4_ppc/(infil_cd4_ppc + notinfil_cd4_ppc)
    prop_df.loc[(prop_df["ct"] == "CD8 T") & (prop_df["gt"] == "PP"), "prop"] = infil_cd8a_pp/(infil_cd8a_pp + notinfil_cd8a_pp)
    prop_df.loc[(prop_df["ct"] == "CD8 T") & (prop_df["gt"] == "PPC"), "prop"] = infil_cd8a_ppc/(infil_cd8a_ppc + notinfil_cd8a_ppc)
    # prop_df.loc[(prop_df["ct"] == "CD8 T") & (prop_df["gt"] == "PP"), "prop"] = infil_cd8_pp/(infil_cd8_pp + notinfil_cd8_pp)
    # prop_df.loc[(prop_df["ct"] == "CD8 T") & (prop_df["gt"] == "PPC"), "prop"] = infil_cd8_ppc/(infil_cd8_ppc + notinfil_cd8_ppc)

    prop_df.loc[(prop_df["ct"] == "CD4 T") & (prop_df["gt"] == "PP"), "total"] = infil_cd4_pp
    prop_df.loc[(prop_df["ct"] == "CD4 T") & (prop_df["gt"] == "PPC"), "total"] = infil_cd4_ppc
    prop_df.loc[(prop_df["ct"] == "CD8 T") & (prop_df["gt"] == "PP"), "total"] = infil_cd8a_pp
    prop_df.loc[(prop_df["ct"] == "CD8 T") & (prop_df["gt"] == "PPC"), "total"] = infil_cd8a_ppc

    print(prop_df)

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
# %%
