# In[]
import pandas as pd
import scanpy as sc
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
import matplotlib

import sys
sys.path.append("/project/zzhang834/Prostate_Cancer/")
import utils

# In[]
PROJECT_DIR = "/project/zzhang834/Prostate_Cancer/"
result_dir = PROJECT_DIR + "results_scrnaseq/"
markers = pd.read_csv(PROJECT_DIR + "dataset/markers_info/ifng_markers.txt", header = None).values.squeeze()
# read in the hallmark gene set from MSigDb
hallmark_gene_df = pd.read_csv(PROJECT_DIR + "dataset/hallmark_mm.csv", index_col = 0)


# In[]
adata_intact = sc.read_h5ad(PROJECT_DIR + "dataset/data_scrnaseq/seurat_integration/adata_intact_seurat_lt_correct.h5ad")
# normalize the counts
adata_intact.X = adata_intact.layers["counts"].copy()
sc.pp.normalize_total(adata_intact, target_sum = 10e4)
sc.pp.log1p(adata_intact)

adata_pp = adata_intact[adata_intact.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)", :]
adata_ppc = adata_intact[adata_intact.obs["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-),CXCR7(-/-)", :]

# In[]
# ----------------------------------------------------------------------------------------------
#
# NOTE: IFN-gamma related genes
#  
# ----------------------------------------------------------------------------------------------

gene_list1 = "H2Eb1/Tnfsf10/H2Aa/Cfh/Samd9l/Ifit2/Casp1/Icam1/Cd74/Ddx60/Ifit1bl1/Gbp3/Ifit3/Il4ra/Lgals3bp/Nlrc5/Parp14/Rnf213/H2q7/Oas3/Tap1/Cfb/Oasl1/Ifi44/Znfx1/Ifitm3/Epsti1/Oas2/Stat1/Auts2/Ifih1/Casp4/Sppl2a/Pml/Zbp1/Pla2g4a/Pfkp/Rnf31/Il7/Ifi27l2b/Xaf1/Eif2ak2/Parp12/Sp110/Cmpk2/Dhx58/Herc6/Nfkb1/Casp7/Trim26/Nfkbia/Samhd1/Rsad2/Hif1a/Tapbp/Tnfaip3/Nod1/Irf7/Pnpt1/Cmtr1/Il15/Pim1/Casp8/Adar/Nup93/Eif4e3/Isoc1/Trim25/Nmi"
gene_list2 = "Il6/Pde4b/Oasl1/Casp4/Pfkp/Samd9l/Lgals3bp/Tnfaip3/Epsti1/Ddx60/Mvp/H2q7/Nup93/Cd74/Zbp1/Pim1/Rnf213/Arid5b/Nlrc5/Btg1/Ptpn6/Pml/Il15/Parp14/Ifih1/Trim26/Gbp3/Sp110/Herc6/Irf2/H2DMa/Jak2/Rbck1/Ly6e/Tapbp/H2Q10/Auts2/Casp8/Znfx1/Ncoa3/Tap1/Lysmd2/Psme2/Casp3/Nfkb1/Ripk1/Nfkbia/Isg15/Adar/Il7/Ifitm3/Cmtr1/Ube2l6/Eif2ak2/Stat3/Psme1/Trim25/Irf9/Helz2/Ptpn2/Rapgef6/H2-D1/Il18bp/Stat1/Cmpk2/Peli1/Oas3/Irf7/Rnf31"
gene_list3 = "Tnfsf10/Samd9l/Oas3/Lgals3bp/H2q7/Ddx60/Xaf1/Epsti1/Oas2/Ifit3/Gbp9/Zbp1/Parp14/Ifi44/Rnf213/Ifit2/Nlrc5/Oasl1/Cmpk2/Ifih1/Rtp4/Sp110/Casp7/Irf7/Isg15/Tap1/Nmi/Mt2/Jak2/Parp12/Dhx58/Nod1/Trim25/Isoc1/Stat1/Psmb9/Cd74/Casp4/Stat3/Ifitm3/Tnfaip3/Adar/Eif4e3/Il15ra/Trafd1/Irf1/Helz2/Znfx1/Irf9/Nfkb1/Irf8/Sppl2a/Usp18/Il15/Tapbp/B2m/Tdrd7/Auts2/Btg1/Trim26/Casp8/Eif2ak2/Rsad2/Pml/Cdkn1a/Ifi27/Pfkp/Psmb8"
gene_list4 = markers

gene_list1 = gene_list1.split("/")
gene_list2 = gene_list2.split("/")
gene_list3 = gene_list3.split("/")

# 1. 33 genes
gene_list = set(gene_list1).intersection(set(gene_list2)).intersection(set(gene_list3))
gene_list = list(gene_list.intersection(set([x for x in adata_intact.var.index.values])))

# 2. new gene list
gene_list = gene_list4
# adata_intact is already log-normalized
gene_expr = pd.DataFrame(data = adata_intact[:, gene_list].X.toarray(), columns = gene_list, index = adata_intact.obs.index.values.squeeze())

# use the integrated latent embedding
adata_intact.obsm["X_umap"] = adata_intact.obsm["X_seurat_umap"]
for gene in gene_list:
    fig = plt.figure(figsize = (12, 12))
    ax = fig.subplots(nrows = 2, ncols = 2)
    
    vmax = np.max(adata_intact[:, gene].X.todense())
    vmin = 0.0

    ax[0,0] = sc.pl.umap(adata_intact[adata_intact.obs["sample"] == "M1417-PP12", :], color = gene, color_map = utils.SUPER_MAGMA, ax = ax[0,0], show = False, vmin = vmin, vmax = vmax, size = 7)
    ax[0,1] = sc.pl.umap(adata_intact[adata_intact.obs["sample"] == "M1416-PP18", :], color = gene, color_map = utils.SUPER_MAGMA, ax = ax[0,1], show = False, vmin = vmin, vmax = vmax, size = 7)
    ax[1,0] = sc.pl.umap(adata_intact[adata_intact.obs["sample"] == "M1436-PPC12", :], color = gene, color_map = utils.SUPER_MAGMA, ax = ax[1,0], show = False, vmin = vmin, vmax = vmax, size = 7)
    ax[1,1] = sc.pl.umap(adata_intact[adata_intact.obs["sample"] == "M1437-PPC18", :], color = gene, color_map = utils.SUPER_MAGMA, ax = ax[1,1], show = False, vmin = vmin, vmax = vmax, size = 7)
    ax[0,0].set_title("PP-12wk", fontsize = 20)
    ax[0,1].set_title("PP-18wk", fontsize = 20)
    ax[1,0].set_title("PPC-12wk", fontsize = 20)
    ax[1,1].set_title("PPC-18wk", fontsize = 20)
    ax[0,0].set_xlabel(None)
    ax[0,1].set_xlabel(None)
    ax[1,0].set_xlabel(None)
    ax[1,1].set_xlabel(None)
    ax[0,0].set_ylabel(None)
    ax[0,1].set_ylabel(None)
    ax[1,0].set_ylabel(None)
    ax[1,1].set_ylabel(None)
    fig.suptitle(gene, fontsize = 25)
    fig.tight_layout(rect=[0, 0.03, 1, 0.95])
    plt.show()

    fig.savefig(PROJECT_DIR + f"results_scrnaseq/ifn_gamma_genes/{gene}.png", bbox_inches = "tight", dpi = 150)


# In[]

sns.set_theme()

# DE calculation
adata_intact_12wk = adata_intact[adata_intact.obs["sample"].isin(["M1417-PP12", "M1436-PPC12"])]
adata_intact_18wk = adata_intact[adata_intact.obs["sample"].isin(["M1416-PP18", "M1437-PPC18"])]
sc.tl.rank_genes_groups(adata_intact_12wk, groupby = "sample", method="wilcoxon", reference = "rest", tie_correct = True, pts = True, rankby_abs = False)
sc.tl.rank_genes_groups(adata_intact_18wk, groupby = "sample", method="wilcoxon", reference = "rest", tie_correct = True, pts = True, rankby_abs = False)
DE_ct_12wk = adata_intact_12wk.uns["rank_genes_groups"]
DE_ct_18wk = adata_intact_18wk.uns["rank_genes_groups"]

gene_expr["sample"] = adata_intact.obs["sample"].values.astype(object)
gene_expr["ct"] = adata_intact.obs["annot.level0"].values.astype(object)

gene_expr_12wk = gene_expr[gene_expr["sample"].isin(["M1417-PP12", "M1436-PPC12"])]
gene_expr_18wk = gene_expr[gene_expr["sample"].isin(["M1416-PP18", "M1437-PPC18"])]

fig = plt.figure(figsize = (60, 40))
ax = fig.subplots(nrows = 8, ncols = 4)
for i, gene in enumerate(gene_list):
    logfold = DE_ct_12wk["logfoldchanges"]["M1436-PPC12"][adata_intact_12wk.var.index.values == gene][0]
    sns.violinplot(data = gene_expr_12wk, x = "ct", y = gene, hue = "sample", ax = ax[i//4, i%4])
    ax[i//4, i%4].set_xlabel(None)
    ax[i//4, i%4].set_title(gene + f", logfold: {logfold:.2f}", fontsize = 20)
    ax[i//4, i%4].set_ylabel("Expr", fontsize = 15)
    ax[i//4, i%4].tick_params(axis='x', labelsize=15, rotation = 45)
    ax[i//4, i%4].tick_params(axis='y', labelsize=15)

    leg = ax[i//4, i%4].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))

fig.tight_layout()
fig.savefig(PROJECT_DIR + f"results_scrnaseq/ifn_gamma_genes/violinexpr_12wk_new.png", dpi = 200)

fig = plt.figure(figsize = (60, 40))
ax = fig.subplots(nrows = 8, ncols = 4)
for i, gene in enumerate(gene_list):
    logfold = DE_ct_18wk["logfoldchanges"]["M1437-PPC18"][adata_intact_18wk.var.index.values == gene][0]
    sns.violinplot(data = gene_expr_18wk, x = "ct", y = gene, hue = "sample", ax = ax[i//4, i%4])
    ax[i//4, i%4].set_xlabel(None)
    ax[i//4, i%4].set_title(gene + f", logfold: {logfold:.2f}", fontsize = 20)
    ax[i//4, i%4].set_ylabel("Expr", fontsize = 15)
    ax[i//4, i%4].tick_params(axis='x', labelsize=15, rotation = 45)
    ax[i//4, i%4].tick_params(axis='y', labelsize=15)

    leg = ax[i//4, i%4].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))

fig.tight_layout()
fig.savefig(PROJECT_DIR + f"results_scrnaseq/ifn_gamma_genes/violinexpr_18wk_new.png", dpi = 200)


matplotlib.rc_file_defaults()


# In[]
from scipy.stats import ranksums
import os

# NOTE: TNfsf10 is a gene that encodes TRAIL ligand (a protein that bind to death receptor to kill tumor cells), and it is a effector of the IFN-gamma pathway
# PPC should have stronger immune response, and the TNfsf10 is highly expressed in PPC
hm_res_dir = PROJECT_DIR + "results_scrnaseq/ifn_gamma_genes/hm_ifng/"
if not os.path.exists(hm_res_dir):
    os.makedirs(hm_res_dir)

# find the hall marker genes related to IFNgamma pathway
hm_ifng = hallmark_gene_df.loc[hallmark_gene_df["gs_name"] == "HALLMARK_INTERFERON_GAMMA_RESPONSE", :]
gene_ifng = np.array([x for x in hm_ifng["gene_symbol"].values])
gene_ifng = np.intersect1d(gene_ifng, adata_intact.var.index.values)

pvals_df = pd.DataFrame(data = 0.0, index = gene_ifng, columns = adata_pp.obs["annot.level0"].cat.categories.values)
logfold_df = pd.DataFrame(data = 0.0, index = gene_ifng, columns = adata_pp.obs["annot.level0"].cat.categories.values)

for gene in pvals_df.index.values:
    for ct in pvals_df.columns.values:
        # NOTE: already normalized
        expr_pp = adata_pp[adata_pp.obs["annot.level0"] == ct, gene].X.toarray().squeeze()
        expr_ppc = adata_ppc[adata_ppc.obs["annot.level0"] == ct, gene].X.toarray().squeeze()
        # pp is less than ppc
        _, pvals = ranksums(x = expr_pp, y = expr_ppc, alternative = "less")
        # the log-fold change of ppc over pp
        logfold = np.log2((np.mean(expr_ppc) + 1)/(np.mean(expr_pp) + 1))
        # save the result
        pvals_df.loc[gene, ct] = pvals
        logfold_df.loc[gene, ct] = logfold

pvals_df.to_csv(hm_res_dir + "hm_pval_ct.csv")
logfold_df.to_csv(hm_res_dir + "hm_logfc_ct.csv")

# "TNfsf10"

# In[]
from matplotlib.colors import LogNorm
sns.set_theme(font_scale = 1.5)
neglog_pvals_df_heatmap = pvals_df.copy()
neglog_pvals_df_heatmap[:] = -np.log(pvals_df.values)

PVAL_CUTOFF = True
if PVAL_CUTOFF:
    pvals_df_heatmap = pvals_df.copy()
    pvals_df_heatmap[pvals_df_heatmap > 0.05] = 0.06
    # set large pvals to 0
    neglog_pvals_df_heatmap[pvals_df >= 0.05] = 0.0
    neglog_pvals_df_heatmap[neglog_pvals_df_heatmap >= 300] = 300

fig = plt.figure(figsize = (15, 65))
ax = fig.add_subplot()
_ = sns.heatmap(pvals_df_heatmap, annot = True, ax = ax, cmap = "viridis_r")
ax.set_title("P-values (enriched in PPC) of IFNG hallmark genes", fontsize = 25)
fig.savefig(hm_res_dir + "pvalues_heatmap.png", dpi = 300, bbox_inches = "tight")

# In[]
fig = plt.figure(figsize = (15, 65))
ax = fig.add_subplot()
_ = sns.heatmap(neglog_pvals_df_heatmap, annot = True, ax = ax, cmap = "viridis")
ax.set_title("P-values (Neg-Logged, enriched in PPC) of IFNG hallmark genes", fontsize = 25)
fig.savefig(hm_res_dir + "neglog_pvalues_heatmap.png", dpi = 300, bbox_inches = "tight")


# In[]
# NOTE: log-fold change
fig = plt.figure(figsize = (15, 65))
ax = fig.add_subplot()
_ = sns.heatmap(logfold_df, annot = True, ax = ax, cmap = "viridis")
ax.set_title("Log-fold change (enriched in PPC) of IFNG hallmark genes", fontsize = 25)
fig.savefig(hm_res_dir + "LogFC_heatmap.png", dpi = 300, bbox_inches = "tight")



# %%
