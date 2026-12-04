# In[]
import sys, os


PROJECT_DIR = "/project/zzhang834/Prostate_Cancer/"
sys.path.append(PROJECT_DIR)
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import scanpy as sc
import anndata
import scipy as sci
import seaborn as sns

import utils
import warnings
warnings.filterwarnings("ignore")


# Volcano plots
import matplotlib.pyplot as plt
import seaborn as sns
# optional
# from adjustText import adjust_text
sns.set_theme()


# In[]
# ---------------------------------------------------------------- #
#
# 1. Data loading
#
# ---------------------------------------------------------------- #
raw_dir = PROJECT_DIR + "dataset/data_scrnaseq/data/qc_data/"
seurat_dir = PROJECT_DIR + "dataset/data_scrnaseq/seurat_integration/"
vis_intact_dir = PROJECT_DIR + "results_scrnaseq/annotation/"

adata_intact_raw = sc.read_h5ad(raw_dir + "adata_qc_intact.h5ad")
# log-normalized data
# adata_intact_seurat = sc.read_h5ad(seurat_dir + "adata_intact_seurat.h5ad")
# NOTE: use the updated annotations
adata_intact_seurat = sc.read_h5ad(PROJECT_DIR + "dataset/data_scrnaseq/seurat_integration/adata_intact_seurat_lt_correct.h5ad")
# save raw count in the seurat adata
adata_intact_raw.obs = adata_intact_seurat.obs[["annot (lt_correct)", "sample", "age", "condition", "genotype", "batch"]]
# load the interest genes
interest_genes = pd.read_csv(PROJECT_DIR + "dataset/markers_info/interest_genes.csv", index_col = 0).index.values
interest_genes = [x for x in interest_genes if (x != "Cxcl11") & (x != "Tnfa") & (x != "Tgfb") & (x != "Il12") & (x != "Pd1") & (x != "Tim3") & (x != "Ccl21")]
adata_intact_seurat.var["interest_gene"] = False
adata_intact_raw.var["interest_gene"] = False
adata_intact_seurat.var.loc[interest_genes, "interest_gene"] = True
adata_intact_raw.var.loc[interest_genes, "interest_gene"] = True

# In[]
# ---------------------------------------------------------------- #
#
# 2. Differential expression analysis across different cell types
# aim to find cell-type-specific DE genes, which includes all genotypes
# Wilcoxon Rank Sum test is used
#
# ---------------------------------------------------------------- #

# NOTE: extract only highly-variable genes for de analysis, this is only valid for between cell type de (whole cell population is used)
# the highly-variable genes where calculated in `script_plots_markers.py` on the whole intact cell population
# incorporate the important marker genes too
adata_intact_seurat.var.loc[interest_genes,"highly_variable"] = True
adata_intact_seurat = adata_intact_seurat[:, adata_intact_seurat.var["highly_variable"]]

# For each cell type, compare the gene expression between the cell type and the remaining cells
# NOTE: tie_correct, correct the tied scores (wilcoxon), pts: bool, compute the fraction of cells expressing the gene
# rankby_abs: rank by the absolute value or signed value of scores
# rank_genes_groups expects log-normed data
sc.tl.rank_genes_groups(adata_intact_seurat, groupby="annot (lt_correct)", method="wilcoxon", reference = "rest", tie_correct = True, pts = True, rankby_abs = False)
# returns
DE_ct_dir = "../results_scrnaseq/DE_CT/"
DE_ct_results = adata_intact_seurat.uns["rank_genes_groups"]
for ct in adata_intact_seurat.obs["annot (lt_correct)"].cat.categories:
    # the genes are ordered according to the z-score, then used to calculated the pvalues
    DE_df = pd.DataFrame(data = 0, columns = ["zscore", "pval", "pval_adj", "log_fold", "pts", "pts_rest", "ensembl", "symbol"], index = DE_ct_results["names"][ct])
    DE_df["zscore"] = DE_ct_results["scores"][ct]
    DE_df["pval"] = DE_ct_results["pvals"][ct]
    DE_df["pval_adj"] = DE_ct_results["pvals_adj"][ct]
    DE_df["log_fold"] = DE_ct_results["logfoldchanges"][ct]
    DE_df["pts"] = DE_ct_results["pts"][ct]
    DE_df["pts_rest"] = DE_ct_results["pts_rest"][ct]
    DE_df["ensembl"] = adata_intact_raw.var.loc[DE_ct_results["names"][ct], "gene_ids"].values.squeeze()
    DE_df["symbol"] = DE_ct_results["names"][ct]
    # need to separate according to the enriched and depleted genes
    # the enriched and depleted genes are separated according to the mean log-fold change
    DE_df_enrich = DE_df[DE_df["log_fold"] >= 0]
    DE_df_deplete = DE_df[DE_df["log_fold"] < 0]

    DE_df_enrich.to_csv(DE_ct_dir + f"DE_{ct}_enrich.csv", sep = ",")
    DE_df_deplete.to_csv(DE_ct_dir + f"DE_{ct}_deplete.csv", sep = ",")

# need to separate according to the enriched and
# In[]
# 2.1. select the marker genes according to the logfold change and pvalues
# draw the volcano plot
DE_ct_dir = "../results_scrnaseq/DE_CT/"
for ct in adata_intact_seurat.obs["annot (lt_correct)"].cat.categories:
    DE_df_enrich = pd.read_csv(DE_ct_dir + f"DE_{ct}_enrich.csv", sep = ",", index_col = 0)
    DE_df_deplete = pd.read_csv(DE_ct_dir + f"DE_{ct}_deplete.csv", sep = ",", index_col = 0)
    DE_df = pd.concat([DE_df_enrich, DE_df_deplete], axis = 0, ignore_index = False)
    
    # # [removed] drop the genes that are not expressed at all in ct/background, possibly technical noise
    # DE_df = DE_df[(DE_df["pts"] > 0) & (DE_df["pts_rest"] > 0)]

    fig, ax = utils.plot_volcano(df = DE_df, x = "log_fold", y = "pval (adj)", x_cutoffs = [-1,1], y_cutoff = 0.01, gene_name = False, ylim = 10e-15, xlim = 15, drop_outlier = True)
    ax.set_title(ct, fontsize = 20)
    fig.savefig(DE_ct_dir + f"volcano_{ct}.png", bbox_inches = "tight", dpi = 150)

# In[]
# 2.2. Heatmap of the enriched genes for each cluster 
DE_ct_dir = "../results_scrnaseq/DE_CT/"
DEs_enriched = []
org_cts = ['Luminal', 'Basal', 'Luminal (Spink1+)', 'Luminal (Tff3+)', 'Endothelial', 'Lymphoid', 'Macrophage', 'Fibroblast', 'Monocytes', 'SV', 'DC']
for ct in org_cts:
    DE_df_enrich = pd.read_csv(DE_ct_dir + f"DE_{ct}_enrich.csv", sep = ",", index_col = 0)
    # # [removed] filter all-zero genes
    # DE_df_enrich = DE_df_enrich[(DE_df_enrich["pts"] > 0) & (DE_df_enrich["pts_rest"] > 0)]
    # filter according to the log-fold change and pvalues
    DE_df_enrich = DE_df_enrich[(DE_df_enrich["log_fold"].values.squeeze() > 2) & (DE_df_enrich["pval (adj)"].values.squeeze() < 0.01)]
    # thresholding extremely small pvalues
    DE_df_enrich.loc[DE_df_enrich["pval (adj)"] < 10e-15, "pval (adj)"] = 10e-15
    # sort according to the pvalues & log-fold change, extract the top-10 genes
    orders = np.lexsort((-DE_df_enrich["log_fold"].values.squeeze(), DE_df_enrich["pval (adj)"].values.squeeze()))[:5]
    DEs_enriched.append(DE_df_enrich.iloc[orders,:].index.values.squeeze())


# re-organize the count by seurat clusters and DE_enriched genes
adata_clusters = []
for ct in org_cts:
    adata_clusters.append(adata_intact_seurat[adata_intact_seurat.obs["annot (lt_correct)"] == ct,:])
adata_merge = anndata.AnnData.concatenate(*adata_clusters, join = "inner")
counts = adata_merge[:,np.concatenate(DEs_enriched, axis = 0)].X.toarray()
# counts = pd.DataFrame(counts, columns = np.concatenate(DEs_enriched, axis = 0))

# z-score
# counts = (counts - np.mean(counts, axis = 1, keepdims = True))/np.sqrt(np.mean((counts - np.mean(counts, axis = 1, keepdims = True))**2, axis = 1, keepdims = True) + 1e-9)

# plot heatmap
plt.rcParams["font.size"] = 10
lut = plt.cm.get_cmap("tab20b", len(org_cts))
yticks = []
yticklabels = []
count = 0
for ct in org_cts:

    yticks.append(count + int(np.sum(adata_merge.obs["annot (lt_correct)"] == ct)/2))
    count += int(np.sum(adata_intact_seurat.obs["annot (lt_correct)"] == ct))
    yticklabels.append(ct)
yticks = np.array(yticks)
yticklabels = np.array(yticklabels)

fig = plt.figure(figsize = (25, 20))
ax = fig.add_subplot()
ax = sns.heatmap(counts, ax = ax)
ax.set_yticks(yticks)
ax.set_xticks(np.arange(np.concatenate(DEs_enriched, axis = 0).shape[0]) + 0.5)
ax.tick_params(axis='y', which='major', pad=30, length=0) # extra padding to leave room for the row colors
ax.tick_params(axis='both', which='major', labelsize = 15) # extra padding to leave room for the row colors
ax.set_yticklabels(yticklabels, rotation=0)
ax.set_xticklabels(np.concatenate(DEs_enriched, axis = 0), rotation = 90)

count = 0
for i, ct in enumerate(org_cts):
    ax.add_patch(plt.Rectangle(xy=(-0.007, count), width=0.007, height=int(np.sum(adata_intact_seurat.obs["annot (lt_correct)"] == ct)), 
                         color=lut(i), lw=0, transform=ax.get_yaxis_transform(), clip_on=False))
    count += int(np.sum(adata_intact_seurat.obs["annot (lt_correct)"] == ct))

cbar = ax.collections[0].colorbar
cbar.ax.tick_params(labelsize=20)
fig.savefig(DE_ct_dir + "heatmap_annotation.png", bbox_inches = "tight", dpi = 200)
# fig.savefig(DE_ct_dir + "heatmap_annotation.pdf", bbox_inches = "tight")

# In[]
# ---------------------------------------------------------------- #
#
# 3. Differential expression analysis across different genotype
# aim to find the genotype-associated DE genes for each cell type separately
# optional, remove the cell type with not enough number of cells
#
# ---------------------------------------------------------------- #
use_hvgs = True
if use_hvgs:
    DE_gt_dir = PROJECT_DIR + "results_scrnaseq/DE_GT/DE_hvgs/"
else:
    DE_gt_dir = PROJECT_DIR + "results_scrnaseq/DE_GT/DE_full/"


for ct in adata_intact_seurat.obs["annot (lt_correct)"].cat.categories:
    print(ct)
    adata_ct = adata_intact_raw[adata_intact_raw.obs["annot (lt_correct)"] == ct]
    print(f"number of cells: {adata_ct.shape[0]}")
    ncells_pp = adata_ct[adata_ct.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)"].shape[0]
    ncells_ppc = adata_ct[adata_ct.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"].shape[0]
    # smallest population, endothelial, only 41/75 cells
    print(f"number of cells PP: {ncells_pp}")
    print(f"number of cells PPC: {ncells_ppc}")
    
    # should be filtering the gene on both condition jointly
    gene_subset, _ = sc.pp.filter_genes(adata_ct, min_cells = int((ncells_pp + ncells_ppc)/10), inplace = False)
    # include interest genes
    gene_subset |= adata_ct.var["interest_gene"].values.squeeze()
    adata_ct = adata_ct[:, gene_subset]
    print("filter genes, number of genes kept: {:d}".format(adata_ct.shape[1]))
    sc.pp.normalize_per_cell(adata_ct)
    sc.pp.log1p(adata_ct)
    if use_hvgs:
        sc.pp.highly_variable_genes(adata_ct, n_top_genes = 2000)
        # include interest genes
        adata_ct.var.loc[interest_genes,"highly_variable"] = True
        adata_ct = adata_ct[:, adata_ct.var["highly_variable"]]
        
    # conduct cross-genotype comparison for both 12wk and 18wk
    # compare PPC with PP, the background is PP, foreground is PPC
    sc.tl.rank_genes_groups(adata_ct, groupby = "genotype", groups = ["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"], key_added = ct + " (GT)", method = "wilcoxon", 
                            reference = "PbCre(+/-),Pten(-/-),P53(-/-)", tie_correct = True, pts = True, rankby_abs = False)

    DE_results = adata_ct.uns[ct + " (GT)"]
    DE_df = pd.DataFrame(data = 0, columns = ["zscore", "pval", "pval_adj", "log_fold", "pts", "pts_rest", "ensembl", "symbol"], index = DE_results["names"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"])
    DE_df["zscore"] = DE_results["scores"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
    DE_df["pval"] = DE_results["pvals"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
    DE_df["pval_adj"] = DE_results["pvals_adj"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
    DE_df["log_fold"] = DE_results["logfoldchanges"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
    DE_df["pts"] = DE_results["pts"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
    DE_df["ensembl"] = adata_intact_raw.var.loc[DE_results["names"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"], "gene_ids"].values.squeeze()
    DE_df["symbol"] = DE_results["names"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]

    # need to separate according to the enriched and depleted genes
    # the enriched and depleted genes are separated according to the mean log-fold change
    DE_df_enrich = DE_df[DE_df["log_fold"] >= 0]
    DE_df_deplete = DE_df[DE_df["log_fold"] < 0]

    DE_df_enrich.to_csv(DE_gt_dir + f"DE_{ct}_PPC_enrich.csv", sep = ",")
    DE_df_deplete.to_csv(DE_gt_dir + f"DE_{ct}_PPC_deplete.csv", sep = ",")   

# In[]
# draw volcano plot, considering both pval and logfold-change
for ct in adata_intact_seurat.obs["annot (lt_correct)"].cat.categories:
    for use_gene_name in [True, False]:
        DE_df_enrich = pd.read_csv(DE_gt_dir + f"DE_{ct}_PPC_enrich.csv", sep = ",", index_col = 0)
        DE_df_deplete = pd.read_csv(DE_gt_dir + f"DE_{ct}_PPC_deplete.csv", sep = ",", index_col = 0)

        DE_df = pd.concat([DE_df_enrich, DE_df_deplete], axis = 0, ignore_index = False)
        if use_gene_name:
            figsize = (10,7)
        else:
            figsize = (5,5)
        fig, ax = utils.plot_volcano(df = DE_df, x = "log_fold", y = "pval_adj", x_cutoffs = [-1.5,1.5], y_cutoff = 0.01, gene_name = use_gene_name, ylim = 10e-10, xlim = 5, figsize = figsize, drop_outlier = True)
        ax.set_title(ct, fontsize = 20)
        if use_gene_name:
            fig.savefig(DE_gt_dir + f"volcano_{ct}_annot.png", bbox_inches = "tight", dpi = 200)
        else:
            fig.savefig(DE_gt_dir + f"volcano_{ct}_noannot.png", bbox_inches = "tight", dpi = 200)

# In[]
sns.set_theme()
from matplotlib.ticker import FuncFormatter
# select top n
n = 20
for ct in adata_intact_seurat.obs["annot (lt_correct)"].cat.categories:
    for de_type in ["enrich", "deplete"]:
        if os.path.exists(f"../results_scrnaseq/DE_GT/ORA_hvgs/GO_ORA_{ct}_{de_type}.csv"):
            # NOTE: go term is separated into BP, CC, and MF
            # BP (biological process): biological function/pathway that the gene is contributing to (large scale)
            # CC (cellular component): the cellular location where the gene product (protein) is functioning (where)
            # MF (molecular function): the function of protein (detailed)
            go_df = pd.read_csv(f"../results_scrnaseq/DE_GT/ORA_hvgs/GO_ORA_{ct}_{de_type}.csv", sep = "\t")
            go_bp = go_df[go_df["ONTOLOGY"] == "BP"]
            go_bp["GeneRatio"] = [eval(x) for x in go_bp["GeneRatio"]]
            go_bp = go_bp.iloc[:n,:]
            go_bp["log.p.adjust"] = -np.log10(go_bp["p.adjust"].values)
            go_mf = go_df[go_df["ONTOLOGY"] == "MF"]
            go_mf["GeneRatio"] = [eval(x) for x in go_mf["GeneRatio"]]
            go_mf = go_mf.iloc[:n,:]
            go_mf["log.p.adjust"] = -np.log10(go_mf["p.adjust"].values)
            fig = plt.figure(figsize = (30, 10))
            ax = fig.subplots(nrows = 1, ncols = 2)

            if go_bp.shape[0] > 0:
                sns.barplot(data = go_bp, x = "log.p.adjust", y = "Description", ax = ax[0], color = "#2222EE")
                ax[0].set_title(f"GO ORA BP: {ct} ({de_type})", fontsize = 25)
                ax[0].set_xlabel("P-value (-log10)", fontsize = 15)
                # ax[0].set_xscale("log")
                ax[0].set_ylabel(None)
                ax[0].tick_params(axis='both', which='major', labelsize=15)

            if go_mf.shape[0] > 0:
                sns.barplot(data = go_mf, x = "log.p.adjust", y = "Description", ax = ax[1], color = "#2222EE")
                ax[1].set_title(f"GO ORA MF: {ct} ({de_type})", fontsize = 25)
                ax[1].set_xlabel("P-value (-log10)", fontsize = 15)
                # ax[1].set_xscale("log")
                ax[1].set_ylabel(None)
                ax[1].tick_params(axis='both', which='major', labelsize=15)

            plt.tight_layout()
            fig.savefig(f"../results_scrnaseq/DE_GT/ORA_hvgs/GO_ORA_{ct}_{de_type}.png", dpi = 200, bbox_inches = "tight")

            if go_bp.shape[0] > 0:
                g = sns.relplot(data = go_bp, x = "log.p.adjust", y = "ID", hue = "GeneRatio", size = "Count",sizes=(100, 200), aspect = 2.0, height = 6)
                g.ax.set_title(f"GO ORA BP: {ct} ({de_type} in PPC)", fontsize = 15)
                g.ax.set_xlabel("P-value (-log10)", fontsize = 15)
                g.ax.set_ylabel(None)
                leg = g._legend
                for t in leg.texts:
                    # truncate label text to 4 characters
                    if t.get_text() not in ["GeneRatio", "Count"]:
                        # t.set_text(FuncFormatter(lambda x, _: f'{x:.2f}')(eval(t.get_text()), None))
                        if "." in t.get_text():
                            t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])

                # g.ax.set_yticklabels([])
                g.ax.tick_params(axis='both', which='major', labelsize=15)
                g.figure.savefig(f"../results_scrnaseq/DE_GT/ORA_hvgs/GO_ORA_BP_{ct}_{de_type}.png", dpi = 200, bbox_inches = "tight")

            if go_mf.shape[0] > 0:
                g = sns.relplot(data = go_mf, x = "log.p.adjust", y = "ID", hue = "GeneRatio", size = "Count",sizes=(100, 200), aspect = 2.0, height = 6)
                g.ax.set_title(f"GO ORA MF: {ct} ({de_type} in PPC)", fontsize = 15)
                g.ax.set_xlabel("P-value (-log10)", fontsize = 15)
                g.ax.set_ylabel(None)
                leg = g._legend
                for t in leg.texts:
                    # truncate label text to 4 characters
                    if t.get_text() not in ["GeneRatio", "Count"]:
                        # t.set_text(FuncFormatter(lambda x, _: f'{x:.2f}')(eval(t.get_text()), None))
                        if "." in t.get_text():
                            t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])
                        
                g.ax.tick_params(axis='both', which='major', labelsize=15)
                g.figure.savefig(f"../results_scrnaseq/DE_GT/ORA_hvgs/GO_ORA_MF_{ct}_{de_type}.png", dpi = 200, bbox_inches = "tight")

# In[]
n = 5
for ct in adata_intact_seurat.obs["annot (lt_correct)"].cat.categories:
    if os.path.exists(f"../results_scrnaseq/DE_GT/GSEA/GO_GSEA_{ct}.csv"):
        for stat in ["BP", "MF"]:
            go_df = pd.read_csv(f"../results_scrnaseq/DE_GT/GSEA/GO_GSEA_{ct}.csv", sep = "\t")
            go_df = go_df[go_df["ONTOLOGY"] == stat]
            go_df["P-value (-log10)"] = -np.log10(go_df["p.adjust"].values)
            go_df_enrich = go_df[go_df["NES"] >= 0]
            go_df_deplete = go_df[go_df["NES"] < 0]

            go_df_enrich = go_df_enrich.iloc[np.argsort(go_df_enrich["NES"].values)[:-(n+1):-1],:]
            go_df_enrich["Enrichment Score"] = go_df_enrich["enrichmentScore"].values

            go_df_deplete = go_df_deplete.iloc[np.argsort(go_df_deplete["NES"].values)[:n],:]
            go_df_deplete["Enrichment Score"] = go_df_deplete["enrichmentScore"].values

            g = sns.relplot(data = go_df_enrich, x = "NES", y = "Description", hue = "Enrichment Score", size = "P-value (-log10)",sizes=(150, 300), aspect = 1.9, height = 5.5)
            g.ax.set_title(f"GO GSEA {stat}: {ct} (enrich in PPC)", fontsize = 15)
            g.ax.set_xlabel("Normalized Enrichment Score", fontsize = 15)
            g.ax.set_ylabel(None)
            leg = g._legend
            for t in leg.texts:
                # truncate label text to 4 characters
                if t.get_text() not in ["Enrichment Score", "P-value (-log10)"]:
                    if "." in t.get_text():
                        t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])
            g.ax.tick_params(axis='both', which='major', labelsize=15)
            g.figure.savefig(f"../results_scrnaseq/DE_GT/GSEA/GO_GSEA_{ct}_{stat}_enrich.png", dpi = 200, bbox_inches = "tight")

            g = sns.relplot(data = go_df_deplete, x = "NES", y = "Description", hue = "Enrichment Score", size = "P-value (-log10)",sizes=(150, 300), aspect = 1.9, height = 5.5)
            g.ax.set_title(f"GO GSEA {stat}: {ct} (deplete in PPC)", fontsize = 15)
            g.ax.set_xlabel("Normalized Enrichment Score", fontsize = 15)
            g.ax.set_ylabel(None)
            leg = g._legend
            for t in leg.texts:
                # truncate label text to 4 characters
                if t.get_text() not in ["Enrichment Score", "P-value (-log10)"]:
                    if "." in t.get_text():
                        t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])

            g.ax.tick_params(axis='both', which='major', labelsize=15)
            g.figure.savefig(f"../results_scrnaseq/DE_GT/GSEA/GO_GSEA_{ct}_{stat}_deplete.png", dpi = 200, bbox_inches = "tight")

# In[]
n = 5
for ct in adata_intact_seurat.obs["annot (lt_correct)"].cat.categories:

    # if os.path.exists(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}.csv"):
    #     go_df = pd.read_csv(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}.csv", sep = "\t")
    #     go_df = go_df.iloc[:n,:]
    #     go_df["log.p.adjust"] = -np.log10(go_df["p.adjust"].values)

    #     # fig = plt.figure(figsize = (15, 10))
    #     # ax = fig.add_subplot()
    #     # sns.barplot(data = go_df, x = "log.p.adjust", y = "Description", ax = ax, color = "#2222EE")
    #     # ax.set_title(f"HM GSEA: {ct}", fontsize = 25)
    #     # ax.set_xlabel("P-value (-log10)", fontsize = 15)
    #     # # ax.set_xscale("log")
    #     # ax.set_ylabel(None)
    #     # ax.tick_params(axis='both', which='major', labelsize=15)
    #     g = sns.relplot(data = go_df, x = "log.p.adjust", y = "Description", hue = "NES", size = "enrichmentScore",sizes=(50, 200), aspect = 2.0, height = 6)
    #     g.ax.set_title(f"HM GSEA: {ct}", fontsize = 15)
    #     g.ax.set_xlabel("P-value (-log10)", fontsize = 15)
    #     g.ax.set_ylabel(None)
    #     leg = g._legend
    #     for t in leg.texts:
    #         # truncate label text to 4 characters
    #         if t.get_text() not in ["enrichmentScore", "NES"]:
    #             if "." in t.get_text():
    #                 t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])
                
    #     g.ax.tick_params(axis='both', which='major', labelsize=15)
    #     g.figure.savefig(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}.png", dpi = 200, bbox_inches = "tight")

    if os.path.exists(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}.csv"):
        go_df = pd.read_csv(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}.csv", sep = "\t")
        go_df["P-value (-log10)"] = -np.log10(go_df["p.adjust"].values)
        go_df_enrich = go_df[go_df["NES"] >= 0]
        go_df_deplete = go_df[go_df["NES"] < 0]

        go_df_enrich = go_df_enrich.iloc[np.argsort(go_df_enrich["NES"].values)[:-(n+1):-1],:]
        go_df_enrich["Enrichment Score"] = go_df_enrich["enrichmentScore"].values

        go_df_deplete = go_df_deplete.iloc[np.argsort(go_df_deplete["NES"].values)[:n],:]
        go_df_deplete["Enrichment Score"] = go_df_deplete["enrichmentScore"].values
        
        g = sns.relplot(data = go_df_enrich, x = "NES", y = "Description", hue = "Enrichment Score", size = "P-value (-log10)",sizes=(150, 300), aspect = 1.9, height = 5.5)
        g.ax.set_title(f"HM GSEA: {ct} (enrich in PPC)", fontsize = 15)
        g.ax.set_xlabel("Normalized Enrichment Score", fontsize = 15)
        g.ax.set_ylabel(None)
        leg = g._legend
        for t in leg.texts:
            # truncate label text to 4 characters
            if t.get_text() not in ["Enrichment Score", "P-value (-log10)"]:
                if "." in t.get_text():
                    t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])

        g.ax.tick_params(axis='both', which='major', labelsize=15)
        g.figure.savefig(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}_enrich.png", dpi = 200, bbox_inches = "tight")

        g = sns.relplot(data = go_df_deplete, x = "NES", y = "Description", hue = "Enrichment Score", size = "P-value (-log10)",sizes=(150, 300), aspect = 1.9, height = 5.5)
        g.ax.set_title(f"HM GSEA: {ct} (deplete in PPC)", fontsize = 15)
        g.ax.set_xlabel("Normalized Enrichment Score", fontsize = 15)
        g.ax.set_ylabel(None)
        leg = g._legend
        for t in leg.texts:
            # truncate label text to 4 characters
            if t.get_text() not in ["Enrichment Score", "P-value (-log10)"]:
                if "." in t.get_text():
                    t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])
        g.ax.tick_params(axis='both', which='major', labelsize=15)
        g.figure.savefig(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}_deplete.png", dpi = 200, bbox_inches = "tight")


                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     # %%
# In[]
# ---------------------------------------------------------------- #
#
# NOTE: [Additional] DE analysis on some interesting cell types
#
# ---------------------------------------------------------------- #

adata_intact_seurat.obs["annot.epithelial"] = adata_intact_seurat.obs["annot (lt_correct)"].astype(object)
adata_intact_seurat.obs.loc[adata_intact_seurat.obs["annot.epithelial"].isin(["Luminal", "Luminal (Spink1+)", "Club epithelia", "Basal"]), "annot.epithelial"] = "Epithelial"
adata_intact_raw.obs[["annot.epithelial", "annot.level2"]] = adata_intact_seurat.obs[["annot.epithelial", "annot.level2"]]

# In[]
sc.tl.rank_genes_groups(adata_intact_seurat, groupby="annot.epithelial", method="wilcoxon", reference = "rest", tie_correct = True, pts = True, rankby_abs = False)

DE_ct_results = adata_intact_seurat.uns["rank_genes_groups"]

ct = "Epithelial"
# the genes are ordered according to the z-score, then used to calculated the pvalues
DE_df = pd.DataFrame(data = 0, columns = ["zscore", "pval", "pval_adj", "log_fold", "pts", "pts_rest", "ensembl", "symbol"], index = DE_ct_results["names"][ct])
DE_df["zscore"] = DE_ct_results["scores"][ct]
DE_df["pval"] = DE_ct_results["pvals"][ct]
DE_df["pval_adj"] = DE_ct_results["pvals_adj"][ct]
DE_df["log_fold"] = DE_ct_results["logfoldchanges"][ct]
DE_df["pts"] = DE_ct_results["pts"][ct]
DE_df["pts_rest"] = DE_ct_results["pts_rest"][ct]
DE_df["ensembl"] = adata_intact_raw.var.loc[DE_ct_results["names"][ct], "gene_ids"].values.squeeze()
DE_df["symbol"] = DE_ct_results["names"][ct]
DE_df_enrich = DE_df[DE_df["log_fold"] >= 0]
DE_df_deplete = DE_df[DE_df["log_fold"] < 0]
DE_df_enrich.to_csv(DE_ct_dir + f"DE_{ct}_enrich.csv", sep = ",")
DE_df_deplete.to_csv(DE_ct_dir + f"DE_{ct}_deplete.csv", sep = ",")

DE_df = pd.concat([DE_df_enrich, DE_df_deplete], axis = 0, ignore_index = False)
fig, ax = utils.plot_volcano(df = DE_df, x = "log_fold", y = "pval_adj", x_cutoffs = [-10,10], y_cutoff = 1e-8, gene_name = True, ylim = 10e-15, xlim = 15, figsize = (9,6))
ax.set_title(ct, fontsize = 20)
fig.savefig(DE_ct_dir + f"volcano_{ct}.png", bbox_inches = "tight", dpi = 200)

# In[]
# NOTE: DE genes of club epithelial (original) Tff3+ Luminal cells among epithelial cell 
# use raw count
adata_ct = adata_intact_raw[adata_intact_raw.obs["annot.epithelial"] == "Epithelial", :]
gene_subset, _ = sc.pp.filter_genes(adata_ct, min_cells = int(adata_ct.shape[0]/10), inplace = False)
adata_ct = adata_ct[:, gene_subset]
sc.pp.normalize_per_cell(adata_ct)
sc.pp.log1p(adata_ct)
sc.pp.highly_variable_genes(adata_ct, n_top_genes = 2000)
adata_ct = adata_ct[:, adata_ct.var["highly_variable"]]

sc.tl.rank_genes_groups(adata_ct, groupby="annot.level2", method="wilcoxon", reference = "rest", tie_correct = True, pts = True, rankby_abs = False)
DE_ct_results = adata_ct.uns["rank_genes_groups"]
ct = "Club epithelia"
# the genes are ordered according to the z-score, then used to calculated the pvalues
DE_df = pd.DataFrame(data = 0, columns = ["zscore", "pval", "pval_adj", "log_fold", "pts", "pts_rest", "ensembl", "symbol"], index = DE_ct_results["names"][ct])
DE_df["zscore"] = DE_ct_results["scores"][ct]
DE_df["pval"] = DE_ct_results["pvals"][ct]
DE_df["pval_adj"] = DE_ct_results["pvals_adj"][ct]
DE_df["log_fold"] = DE_ct_results["logfoldchanges"][ct]
DE_df["pts"] = DE_ct_results["pts"][ct]
DE_df["pts_rest"] = DE_ct_results["pts_rest"][ct]
DE_df["ensembl"] = adata_intact_raw.var.loc[DE_ct_results["names"][ct], "gene_ids"].values.squeeze()
DE_df["symbol"] = DE_ct_results["names"][ct]
DE_df_enrich = DE_df[DE_df["log_fold"] >= 0]
DE_df_deplete = DE_df[DE_df["log_fold"] < 0]
DE_df_enrich.to_csv(DE_ct_dir + f"DE_epi_subtype_enrich.csv", sep = ",")
DE_df_deplete.to_csv(DE_ct_dir + f"DE_epi_subtype_deplete.csv", sep = ",")


DE_df = pd.concat([DE_df_enrich, DE_df_deplete], axis = 0, ignore_index = False)
fig, ax = utils.plot_volcano(df = DE_df, x = "log_fold", y = "pval_adj", x_cutoffs = [-5,5], y_cutoff = 0.01, gene_name = True, ylim = 10e-15, xlim = 15, figsize = (9,6))
ax.set_title(ct, fontsize = 20)
fig.savefig(DE_ct_dir + f"volcano_epi_subtype.png", bbox_inches = "tight", dpi = 200)

# In[]
# Above only include the hvgs, now include all genes
adata_ct = adata_intact_raw[adata_intact_raw.obs["annot.epithelial"] == "Epithelial", :]
gene_subset, _ = sc.pp.filter_genes(adata_ct, min_cells = int(adata_ct.shape[0]/10), inplace = False)
adata_ct = adata_ct[:, gene_subset]
sc.pp.normalize_per_cell(adata_ct)
sc.pp.log1p(adata_ct)

sc.tl.rank_genes_groups(adata_ct, groupby="annot.level2", method="wilcoxon", reference = "rest", tie_correct = True, pts = True, rankby_abs = False)
DE_ct_results = adata_ct.uns["rank_genes_groups"]
ct = "Club epithelia"
# the genes are ordered according to the z-score, then used to calculated the pvalues
DE_df = pd.DataFrame(data = 0, columns = ["zscore", "pval", "pval_adj", "log_fold", "pts", "pts_rest", "ensembl", "symbol"], index = DE_ct_results["names"][ct])
DE_df["zscore"] = DE_ct_results["scores"][ct]
DE_df["pval"] = DE_ct_results["pvals"][ct]
DE_df["pval_adj"] = DE_ct_results["pvals_adj"][ct]
DE_df["log_fold"] = DE_ct_results["logfoldchanges"][ct]
DE_df["pts"] = DE_ct_results["pts"][ct]
DE_df["pts_rest"] = DE_ct_results["pts_rest"][ct]
DE_df["ensembl"] = adata_intact_raw.var.loc[DE_ct_results["names"][ct], "gene_ids"].values.squeeze()
DE_df["symbol"] = DE_ct_results["names"][ct]
DE_df.to_csv(DE_ct_dir + f"DE_epi_subtype_full.csv", sep = ",")

# In[]
# DE analysis on epithelial cells across genotypes
ct = "Epithelial"
use_hvgs = True
if use_hvgs:
    DE_gt_dir = "../results_scrnaseq/DE_GT/DE_hvgs/"
else:
    DE_gt_dir = "../results_scrnaseq/DE_GT/DE_full/"

adata_ct = adata_intact_raw[adata_intact_raw.obs["annot.epithelial"] == "Epithelial", :]
ncells_pp = adata_ct[adata_ct.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)"].shape[0]
ncells_ppc = adata_ct[adata_ct.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"].shape[0]

gene_subset, _ = sc.pp.filter_genes(adata_ct, min_cells = int((ncells_pp + ncells_ppc)/10), inplace = False)
gene_subset |= adata_ct.var["interest_gene"].values.squeeze()
adata_ct = adata_ct[:, gene_subset]
print("filter genes, number of genes kept: {:d}".format(adata_ct.shape[1]))
sc.pp.normalize_per_cell(adata_ct)
sc.pp.log1p(adata_ct)
if use_hvgs:
    sc.pp.highly_variable_genes(adata_ct, n_top_genes = 2000)
    adata_ct = adata_ct[:, adata_ct.var["highly_variable"]]

sc.tl.rank_genes_groups(adata_ct, groupby = "genotype", groups = ["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"], key_added = ct + " (GT)", method = "wilcoxon", 
                        reference = "PbCre(+/-),Pten(-/-),P53(-/-)", tie_correct = True, pts = True, rankby_abs = False)

DE_results = adata_ct.uns[ct + " (GT)"]
DE_df = pd.DataFrame(data = 0, columns = ["zscore", "pval", "pval_adj", "log_fold", "pts", "pts_rest", "ensembl", "symbol"], index = DE_results["names"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"])
DE_df["zscore"] = DE_results["scores"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
DE_df["pval"] = DE_results["pvals"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
DE_df["pval_adj"] = DE_results["pvals_adj"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
DE_df["log_fold"] = DE_results["logfoldchanges"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
DE_df["pts"] = DE_results["pts"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]
DE_df["ensembl"] = adata_intact_raw.var.loc[DE_results["names"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"], "gene_ids"].values.squeeze()
DE_df["symbol"] = DE_results["names"]["PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)"]

# need to separate according to the enriched and depleted genes
# the enriched and depleted genes are separated according to the mean log-fold change
DE_df_enrich = DE_df[DE_df["log_fold"] >= 0]
DE_df_deplete = DE_df[DE_df["log_fold"] < 0]

DE_df_enrich.to_csv(DE_gt_dir + f"DE_{ct}_PPC_enrich.csv", sep = ",")
DE_df_deplete.to_csv(DE_gt_dir + f"DE_{ct}_PPC_deplete.csv", sep = ",")   


DE_df = pd.concat([DE_df_enrich, DE_df_deplete], axis = 0, ignore_index = False)
fig, ax = utils.plot_volcano(df = DE_df, x = "log_fold", y = "pval_adj", x_cutoffs = [-1.7,1.7], y_cutoff = 0.01, gene_name = True, ylim = 10e-15, xlim = 15, figsize = (9,6))
ax.set_title(ct, fontsize = 20)
fig.savefig(DE_gt_dir + f"volcano_epi.png", bbox_inches = "tight", dpi = 200)


# In[]
# ---------------------------------------------------------------- #
#
# NOTE: Plot gene ontology analysis result
#
# ---------------------------------------------------------------- #

sns.set_theme()
# select top n
n = 20
ct = "Epithelial"
for de_type in ["enrich", "deplete"]:
    if os.path.exists(f"../results_scrnaseq/DE_GT/ORA_hvgs/GO_ORA_{ct}_{de_type}.csv"):
        # NOTE: go term is separated into BP, CC, and MF
        # BP (biological process): biological function/pathway that the gene is contributing to (large scale)
        # CC (cellular component): the cellular location where the gene product (protein) is functioning (where)
        # MF (molecular function): the function of protein (detailed)
        go_df = pd.read_csv(f"../results_scrnaseq/DE_GT/ORA_hvgs/GO_ORA_{ct}_{de_type}.csv", sep = "\t")
        go_bp = go_df[go_df["ONTOLOGY"] == "BP"]
        go_bp = go_bp.iloc[:n,:]
        go_bp["GeneRatio"] = [eval(x) for x in go_bp["GeneRatio"]]
        go_mf = go_df[go_df["ONTOLOGY"] == "MF"]
        go_mf = go_mf.iloc[:n,:]
        go_mf["GeneRatio"] = [eval(x) for x in go_mf["GeneRatio"]]
        fig = plt.figure(figsize = (30, 10))
        ax = fig.subplots(nrows = 1, ncols = 2)

        if go_bp.shape[0] > 0:
            # sns.barplot(data = go_bp, x = "p.adjust", y = "Description", ax = ax[0], color = "#2222EE")
            sns.relplot(data = go_bp, x = "p.adjust", y = "Description", hue = "GeneRatio", size = "Count",sizes=(20, 200), aspect = 1.8, height = 6, ax = ax)

            ax[0].set_title(f"GO ORA BP: {ct} ({de_type})", fontsize = 25)
            ax[0].set_xlabel("P-value (adjusted)", fontsize = 15)
            ax[0].set_xscale("log")
            ax[0].set_ylabel(None)
            ax[0].tick_params(axis='both', which='major', labelsize=15)
        if go_mf.shape[0] > 0:
            sns.barplot(data = go_mf, x = "p.adjust", y = "Description", ax = ax[1], color = "#2222EE")
            ax[1].set_title(f"GO ORA MF: {ct} ({de_type})", fontsize = 25)
            ax[1].set_xlabel("P-value (adjusted)", fontsize = 15)
            ax[1].set_xscale("log")
            ax[1].set_ylabel(None)
            ax[1].tick_params(axis='both', which='major', labelsize=15)

        plt.tight_layout()

        fig.savefig(f"../results_scrnaseq/DE_GT/ORA_hvgs/GO_ORA_{ct}_{de_type}.png", dpi = 200, bbox_inches = "tight")
# In[]
if os.path.exists(f"../results_scrnaseq/DE_GT/GSEA/GO_GSEA_{ct}.csv"):
    for stat in ["BP", "MF"]:
        go_df = pd.read_csv(f"../results_scrnaseq/DE_GT/GSEA/GO_GSEA_{ct}.csv", sep = "\t")

        go_df = go_df[go_df["ONTOLOGY"] == stat]
        go_df["P-value (-log10)"] = -np.log10(go_df["p.adjust"].values)

        # drop taxis
        go_df = go_df[~(go_df["Description"] == "taxis")]
        # drop humoral immune response mediated by circulating immunoglobulin
        go_df = go_df[~(go_df["Description"] == "humoral immune response mediated by circulating immunoglobulin")]
        # drop T cell selection
        go_df = go_df[~(go_df["Description"] == "T cell selection")]
        # drop thymic T cell selection
        go_df = go_df[~(go_df["Description"] == "thymic T cell selection")]
        # drop regulation of cell substrate adhesion
        go_df = go_df[~(go_df["Description"] == "regulation of cell substrate adhesion")]


        go_df_enrich = go_df[go_df["NES"] >= 0]
        go_df_deplete = go_df[go_df["NES"] < 0]

        go_df_enrich = go_df_enrich.iloc[np.argsort(go_df_enrich["NES"].values)[:-(n+1):-1],:]
        go_df_enrich["Enrichment Score"] = go_df_enrich["enrichmentScore"].values

        go_df_deplete = go_df_deplete.iloc[np.argsort(go_df_deplete["NES"].values)[:n],:]
        go_df_deplete["Enrichment Score"] = go_df_deplete["enrichmentScore"].values

        g = sns.relplot(data = go_df_enrich, x = "NES", y = "Description", hue = "Enrichment Score", size = "P-value (-log10)",sizes=(150, 300), aspect = 1.9, height = 5.5)
        g.ax.set_title(f"GO GSEA {stat}: {ct} (enrich in PPC)", fontsize = 15)
        g.ax.set_xlabel("Normalized Enrichment Score", fontsize = 15)
        g.ax.set_ylabel(None)
        leg = g._legend
        for t in leg.texts:
            # truncate label text to 4 characters
            if t.get_text() not in ["Enrichment Score", "P-value (-log10)"]:
                if "." in t.get_text():
                    t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])
        g.ax.tick_params(axis='both', which='major', labelsize=15)
        g.figure.savefig(f"../results_scrnaseq/DE_GT/GSEA/GO_GSEA_{ct}_{stat}_enrich.png", dpi = 200, bbox_inches = "tight")

        g = sns.relplot(data = go_df_deplete, x = "NES", y = "Description", hue = "Enrichment Score", size = "P-value (-log10)",sizes=(150, 300), aspect = 1.9, height = 5.5)
        g.ax.set_title(f"GO GSEA {stat}: {ct} (deplete in PPC)", fontsize = 15)
        g.ax.set_xlabel("Normalized Enrichment Score", fontsize = 15)
        g.ax.set_ylabel(None)
        leg = g._legend
        for t in leg.texts:
            # truncate label text to 4 characters
            if t.get_text() not in ["Enrichment Score", "P-value (-log10)"]:
                if "." in t.get_text():
                    t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])

        g.ax.tick_params(axis='both', which='major', labelsize=15)
        g.figure.savefig(f"../results_scrnaseq/DE_GT/GSEA/GO_GSEA_{ct}_{stat}_deplete.png", dpi = 200, bbox_inches = "tight")

# In[]
if os.path.exists(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}.csv"):
    go_df = pd.read_csv(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}.csv", sep = "\t")
    go_df["P-value (-log10)"] = -np.log10(go_df["p.adjust"].values)
    go_df_enrich = go_df[go_df["NES"] >= 0]
    go_df_deplete = go_df[go_df["NES"] < 0]

    go_df_enrich = go_df_enrich.iloc[np.argsort(go_df_enrich["NES"].values)[:-(n+1):-1],:]
    go_df_enrich["Enrichment Score"] = go_df_enrich["enrichmentScore"].values

    go_df_deplete = go_df_deplete.iloc[np.argsort(go_df_deplete["NES"].values)[:n],:]
    go_df_deplete["Enrichment Score"] = go_df_deplete["enrichmentScore"].values
    
    g = sns.relplot(data = go_df_enrich, x = "NES", y = "Description", hue = "Enrichment Score", size = "P-value (-log10)",sizes=(150, 300), aspect = 1.9, height = 5.5)
    g.ax.set_title(f"HM GSEA: {ct} (enrich in PPC)", fontsize = 15)
    g.ax.set_xlabel("Normalized Enrichment Score", fontsize = 15)
    g.ax.set_ylabel(None)
    leg = g._legend
    for t in leg.texts:
        # truncate label text to 4 characters
        if t.get_text() not in ["Enrichment Score", "P-value (-log10)"]:
            if "." in t.get_text():
                t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])

    g.ax.tick_params(axis='both', which='major', labelsize=15)
    g.figure.savefig(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}_enrich.png", dpi = 200, bbox_inches = "tight")

    g = sns.relplot(data = go_df_deplete, x = "NES", y = "Description", hue = "Enrichment Score", size = "P-value (-log10)",sizes=(150, 300), aspect = 1.9, height = 5.5)
    g.ax.set_title(f"HM GSEA: {ct} (deplete in PPC)", fontsize = 15)
    g.ax.set_xlabel("Normalized Enrichment Score", fontsize = 15)
    g.ax.set_ylabel(None)
    leg = g._legend
    for t in leg.texts:
        # truncate label text to 4 characters
        if t.get_text() not in ["Enrichment Score", "P-value (-log10)"]:
            if "." in t.get_text():
                t.set_text(t.get_text().split(".")[0] + "." + t.get_text().split(".")[1][:2])
    g.ax.tick_params(axis='both', which='major', labelsize=15)
    g.figure.savefig(f"../results_scrnaseq/DE_GT/GSEA/HM_GSEA_{ct}_deplete.png", dpi = 200, bbox_inches = "tight")

# In[]
n = 20
for de_type in ["enrich", "deplete"]:
    if os.path.exists(f"../results_scrnaseq/DE_CT/GO_ORA_epi_subtype_{de_type}.csv"):
        # NOTE: go term is separated into BP, CC, and MF
        # BP (biological process): biological function/pathway that the gene is contributing to (large scale)
        # CC (cellular component): the cellular location where the gene product (protein) is functioning (where)
        # MF (molecular function): the function of protein (detailed)
        go_df = pd.read_csv(f"../results_scrnaseq/DE_CT/GO_ORA_epi_subtype_{de_type}.csv", sep = "\t")
        go_bp = go_df[go_df["ONTOLOGY"] == "BP"]
        go_bp = go_bp.iloc[:n,:]
        go_mf = go_df[go_df["ONTOLOGY"] == "MF"]
        go_mf = go_mf.iloc[:n,:]
        fig = plt.figure(figsize = (30, 10))
        ax = fig.subplots(nrows = 1, ncols = 2)

        if go_bp.shape[0] > 0:
            sns.barplot(data = go_bp, x = "p.adjust", y = "Description", ax = ax[0], color = "#2222EE")
            ax[0].set_title(f"GO ORA BP: tff3+ luminal ({de_type})", fontsize = 25)
            ax[0].set_xlabel("P-value (adjusted)", fontsize = 15)
            ax[0].set_xscale("log")
            ax[0].set_ylabel(None)
            ax[0].tick_params(axis='both', which='major', labelsize=15)
        if go_mf.shape[0] > 0:
            sns.barplot(data = go_mf, x = "p.adjust", y = "Description", ax = ax[1], color = "#2222EE")
            ax[1].set_title(f"GO ORA MF: tff3+ luminal ({de_type})", fontsize = 25)
            ax[1].set_xlabel("P-value (adjusted)", fontsize = 15)
            ax[1].set_xscale("log")
            ax[1].set_ylabel(None)
            ax[1].tick_params(axis='both', which='major', labelsize=15)

        plt.tight_layout()

        fig.savefig(f"../results_scrnaseq/DE_CT/GO_ORA_epi_subtype_{de_type}.png", dpi = 200, bbox_inches = "tight")
# In[]
if os.path.exists(f"../results_scrnaseq/DE_CT/GO_GSEA_epi_subtype.csv"):
    go_df = pd.read_csv(f"../results_scrnaseq/DE_CT/GO_GSEA_epi_subtype.csv", sep = "\t")
    go_bp = go_df[go_df["ONTOLOGY"] == "BP"]
    go_bp = go_bp.iloc[:n,:]
    go_mf = go_df[go_df["ONTOLOGY"] == "MF"]
    go_mf = go_mf.iloc[:n,:]
    fig = plt.figure(figsize = (30, 10))
    ax = fig.subplots(nrows = 1, ncols = 2)

    if go_bp.shape[0] > 0:
        sns.barplot(data = go_bp, x = "p.adjust", y = "Description", ax = ax[0], color = "#2222EE")
        ax[0].set_title(f"GO GSEA BP: tff3+ luminal", fontsize = 25)
        ax[0].set_xlabel("P-value (adjusted)", fontsize = 15)
        ax[0].set_xscale("log")
        ax[0].set_ylabel(None)
        ax[0].tick_params(axis='both', which='major', labelsize=15)
    if go_mf.shape[0] > 0:
        sns.barplot(data = go_mf, x = "p.adjust", y = "Description", ax = ax[1], color = "#2222EE")
        ax[1].set_title(f"GO GSEA MF: tff3+ luminal", fontsize = 25)
        ax[1].set_xlabel("P-value (adjusted)", fontsize = 15)
        ax[1].set_xscale("log")
        ax[1].set_ylabel(None)
        ax[1].tick_params(axis='both', which='major', labelsize=15)

    plt.tight_layout()
    fig.savefig(f"../results_scrnaseq/DE_CT/GO_GSEA_epi_subtype.png", dpi = 200, bbox_inches = "tight")

if os.path.exists(f"../results_scrnaseq/DE_CT/HM_GSEA_epi_subtype.csv"):
    go_df = pd.read_csv(f"../results_scrnaseq/DE_CT/HM_GSEA_epi_subtype.csv", sep = "\t")
    go_df = go_df.iloc[:n,:]

    fig = plt.figure(figsize = (15, 10))
    ax = fig.add_subplot()
    sns.barplot(data = go_df, x = "p.adjust", y = "Description", ax = ax, color = "#2222EE")
    ax.set_title(f"HM GSEA: tff3+ luminal", fontsize = 25)
    ax.set_xlabel("P-value (adjusted)", fontsize = 15)
    ax.set_xscale("log")
    ax.set_ylabel(None)
    ax.tick_params(axis='both', which='major', labelsize=15)
    fig.savefig(f"../results_scrnaseq/DE_CT/HM_GSEA_epi_subtype.png", dpi = 200, bbox_inches = "tight")

# %%
