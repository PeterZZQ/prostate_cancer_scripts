# In[]
import sys
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import scanpy as sc
import seaborn as sns
import matplotlib


import warnings
warnings.filterwarnings("ignore")

PROJECT_DIR = "/project/zzhang834/Prostate_Cancer/"
sys.path.append(PROJECT_DIR)

import utils

# In[]
raw_dir = PROJECT_DIR + "dataset/data_scrnaseq/data/qc_data/"
seurat_dir = PROJECT_DIR + "dataset/data_scrnaseq/seurat_integration/"
vis_intact_dir = PROJECT_DIR + "results_scrnaseq/annotation/"

# selected markers
markers = {}
markers["luminal"] = ["Ar", "Krt8", "Cd24a", "Krt18", "Spink1"]
markers["basal"] = ["Trp63", "Krt5", "Krt14"]
# markers["club_epithelia"] = ["Agr2", "Krt7"]
markers["endothelial"] = ["Ackr1", "Cldn5"]
markers["lymphoid"] = ["Cd3e", "Ms4a1", "Klrb1c"]
markers["myeloid"] = ["Ptprc", "Itgam"]
markers["monocytes"] = ["Ptprc", "Itgam", "Cd14", "S100a8", "S100a9"] 
markers["macrophage"] = ["Ptprc", "Itgam", "Adgre1"]
markers["macrophage_m1"] = ["Ptprc", "Itgam", "Adgre1", "Cd68", "Nos2"]
markers["macrophage_m2"] = ["Ptprc", "Itgam", "Adgre1", "Mrc1", "Arg1"]
# markers["mesenchymal"] = ["Fgf10", "Rorb", "Rspo1", "Sult1e1", "Wnt10a", "Wnt2", "Wnt6"]
markers["sv"] = ["Pate4", "Pax2", "Svs2"]

# club epithelial markers
# markers["club_epithelia"].extend(["Scgb1a1", "Scgb3a1", "Pigr", "Ltf", "Mmp7"])
markers["fibroblast"] = ["S100a4", "Pdpn", "Fn1"]
markers["luminal (Tff3+)"] = ["Tff3", "Slc12a8", "Sval1", "Foxp2", "Agt", "Agr2"]

# In[]
# ---------------------------------------------------------------- #
#
# 5. Additional interest genes: ``interest genes.csv'', include both scrna-seq genes and visium genes
#
# ---------------------------------------------------------------- #
#
# Trp53, Pten, Ackr3: perturbed genes
# Cxcr4: interacts
# Cxcl12, Mif: potential ligand
# Spink1: affected
# Mki67: proliferation

# markers for other cell types
# Ptprc: immune cells
# Cd4: CD4+ T cells
# Cd8a: CD8+ T cells
# Foxp3: Treg T cells
# Ctla4: T cells
# Itgax: Myeloid cells (DCs)
# Il2, Il4, Il6: Interleukin
# Cxcl2, Cxcl12: Chemokine Ligand
# Tmprss4: Transmembrane Serine Protease
# Syp, Chga, Sox2, Mycn: NE 
# Dcn, FN1: Fibroblasts
# Nkx3-1, Pbsn: L1
# LGR5: Stem cells
# Ccl21: Endothelial cells
# Cxcr5, Ms4a1: B-cells 
# Klrd1, Klrb1c: NK cell
# Gzmb, Prf1, Tnfa, Ifng, Tgfb, Il6: Cytotoxic

# NOTE: Load the annotated dataset, the data is already normalized
adata_intact = sc.read_h5ad("../dataset/data_scrnaseq/seurat_integration/adata_intact_seurat_lt_correct.h5ad")

# Heatmap
interest_genes = pd.read_csv("../dataset/markers_info/interest_genes.csv", index_col = 0).index.values
functions = pd.read_csv("../dataset/markers_info/interest_genes.csv", index_col = 0)["Note"].values
interest_genes = [x for x in interest_genes if (x != "Cxcl11") & (x != "Tnfa") & (x != "Tgfb") & (x != "Il12") & (x != "Pd1") & (x != "Tim3") & (x != "Ccl21")]
full_names = [x + "_" + y for x,y in zip(interest_genes, functions) if (x != "Cxcl11") & (x != "Tnfa") & (x != "Tgfb") & (x != "Il12") & (x != "Pd1") & (x != "Tim3") & (x != "Ccl21")]

# In[]
# NOTE: correction of annotations, club_epithelia -> luminal (tff3+); mesenchymal -> fibroblast; validation through marker gene expression

# gene_expr_clubepithelial = pd.DataFrame(adata_intact[:, markers["club_epithelia"]].X.toarray(), columns = markers["club_epithelia"])
# fig = utils.plot_embeds_continuous(embed = adata_intact.obsm["X_seurat_umap"], annos = gene_expr_clubepithelial, ncols = 3, figsize = (9,6))
# fig.savefig(vis_intact_dir + f"markers_club_epithelia.png", bbox_inches = "tight", dpi = 150)

# gene_expr_fibro = pd.DataFrame(adata_intact[:, markers["fibroblast"]].X.toarray(), columns = markers["fibroblast"])
# fig = utils.plot_embeds_continuous(embed = adata_intact.obsm["X_seurat_umap"], annos = gene_expr_fibro, ncols = 3, figsize = (9,6))
# fig.savefig(vis_intact_dir + f"markers_fibro.png", bbox_inches = "tight", dpi = 150)

# # Epcam is the marker of all epithelial cells
# gene_expr_epcam = pd.DataFrame(adata_intact[:, "Epcam"].X.toarray(), columns = ["Epcam"])
# fig = utils.plot_embeds_continuous(embed = adata_intact.obsm["X_seurat_umap"], annos = gene_expr_epcam, ncols = 1, figsize = (9,6))
# fig.savefig(vis_intact_dir + f"markers_epithelial.png", bbox_inches = "tight", dpi = 150)


# gene_expr_tff3 = pd.DataFrame(adata_intact[:, de_luminal2].X.toarray(), columns = de_luminal2)
# fig = utils.plot_embeds_continuous(embed = adata_intact.obsm["X_seurat_umap"], annos = gene_expr_tff3, ncols = 3, figsize = (9,6), s = 3)
# fig.savefig(vis_intact_dir + f"tff3.png", bbox_inches = "tight", dpi = 150)


# In[]
# plot the violin plot of marker genes
# custom_params = {"axes.spines.right": False, "axes.spines.top": False}
# sns.set_theme(style="ticks", rc=custom_params, font_scale = 1.5, palette='deep')
# matplotlib.rc_file_defaults()
import matplotlib 
matplotlib.rcParams.update({'font.size': 14})

for ct in markers.keys(): #["basal", "luminal", "luminal (Tff3+)", "lymphoid", "macrophage", "monocytes"]:
    genes = markers[ct]
    # NOTE: adata.X is log-normalized already
    figsize = (8, 1.2 * len(genes))
    fig = plt.figure(figsize = figsize)
    ax = fig.subplots(nrows = 1, ncols = 1)
    sc.pl.stacked_violin(adata_intact, var_names = genes, groupby = "annot.level1", ax = ax, swap_axes = True, figsize = figsize, cmap = "Greys")
    fig.savefig(vis_intact_dir + f"markers_{ct}_violinplot.png", bbox_inches = "tight", dpi = 300)

    df = pd.DataFrame(adata_intact[:, genes].X.toarray(), columns = genes, index = adata_intact.obs.index)
    fig = utils.plot_embeds_continuous(embed = adata_intact.obsm["X_seurat_umap"], annos = df, ncols = 3, figsize = (6,5), s = 3)
    fig.savefig(vis_intact_dir + f"markers_{ct}.png", bbox_inches = "tight")

# In[]
# Summary violin plot
plt.rcParams.update({'font.size': 14})

marker_select = ["Trp63", "Krt5", "Krt14",
                 "Ar", "Krt8",
                 "Tff3", "Agr2", "Spink1",
                 "Cd3e", "Ms4a1", "Klrb1c",
                 "Ptprc", "Itgam", "Adgre1", 
                 "Cd14", "S100a8"]

figsize = (10, 0.7 * len(marker_select))
fig = plt.figure(figsize = figsize)
ax = fig.subplots(nrows = 1, ncols = 1)
sc.pl.stacked_violin(adata_intact, var_names = marker_select, groupby = "annot.level1", ax = ax, swap_axes = True, figsize = figsize, show = False, color = "#5D58E6")
fig.savefig(vis_intact_dir + f"markers_violinplot.png", bbox_inches = "tight", dpi = 200)

# In[]
interest_genes_intact_dir = PROJECT_DIR + "results_scrnaseq/interest_genes_intact/heatmap/"
# use the integrated latent embedding
adata_intact.obsm["X_umap"] = adata_intact.obsm["X_seurat_umap"]
for gene, file in zip(interest_genes, full_names):
    fig = plt.figure(figsize = (12, 12))
    ax = fig.subplots(nrows = 2, ncols = 2)
    # adata_intact is already log-normalized
    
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

    fig.savefig(interest_genes_intact_dir + f"{file}.png", bbox_inches = "tight", dpi = 150)


# In[]
# Boxplot of expression level
interest_genes_intact_dir = PROJECT_DIR + "results_scrnaseq/interest_genes_intact/expr_level/"
sns.set_theme()
for gene, file in zip(interest_genes, full_names):
    fig = plt.figure(figsize = (23, 14))
    ax = fig.subplots(nrows = 2, ncols = 1)

    # only on luminal cells?
    expr_df = pd.DataFrame(columns = ["Expr", "annot", "genotype", "age"])
    
    expr_df["Expr"] = adata_intact[:,gene].X.toarray().squeeze()
    expr_df[["annot", "genotype", "age", "sample"]] = adata_intact.obs[["annot (lt_correct)", "genotype", "age", "sample"]].values
    # NOTE: not interested in SV
    expr_df = expr_df[expr_df["annot"] != "SV"]
    
    # sns.boxplot(data = expr_df[expr_df["age"] == "12wk"], x = "annot", y = "Expr", hue = "genotype", ax =ax[0])
    # leg = ax[0].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
    # ax[0].set_title("12wk", fontsize = 35)
    # ax[0].tick_params(axis='x', labelrotation=45)
    # ax[0].set_xlabel(None)

    # sns.boxplot(data = expr_df[expr_df["age"] == "18wk"], x = "annot", y = "Expr", hue = "genotype", ax =ax[1])
    # leg = ax[1].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
    # ax[1].set_title("18wk", fontsize = 35)
    # ax[1].tick_params(axis='x', labelrotation=45)
    # ax[1].set_xlabel(None)

    sns.boxplot(data = expr_df, x = "annot", y = "Expr", hue = "sample", ax =ax[0],
                order = np.unique(expr_df["annot"].values.squeeze()),
                hue_order = ["M1417-PP12", "M1436-PPC12", "M1416-PP18", "M1437-PPC18"])
    leg = ax[0].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
    # ax[0].set_title("Expr level", fontsize = 35)
    ax[0].tick_params(axis='x', labelrotation = 45)
    ax[0].set_xlabel(None)
    ax[0].set_ylabel("Expr", fontsize = 20)
    ax[0].tick_params(labelsize = 20)
    ax[0].legend(loc='upper left', prop={'size': 20}, frameon = False, bbox_to_anchor=(1.04, 1))

    # Percentage of expression
    expr_bin = expr_df.copy()
    expr_bin["Pct expr"] = (expr_bin["Expr"] > 0).astype(np.float32)
    # calculate the percentage of expression
    expr_bin = expr_bin.drop(["genotype", "age"], axis = 1)
    expr_bin = expr_bin.groupby(["sample", "annot"]).mean().reset_index()

    sns_bar = sns.barplot(expr_bin, x = "annot", y = "Pct expr", hue = "sample", ax = ax[1],
                          hue_order = ["M1417-PP12", "M1436-PPC12", "M1416-PP18", "M1437-PPC18"])
    leg = ax[1].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
    # ax[1].set_title("Expr level", fontsize = 35)
    ax[1].tick_params(axis='x', labelrotation = 45)
    ax[1].set_xlabel(None)
    ax[1].set_ylabel("Pct expr", fontsize = 20)
    ax[1].tick_params(labelsize = 20)
    ax[1].legend(loc='upper left', prop={'size': 20}, frameon = False, bbox_to_anchor=(1.04, 1))
    for bars in sns_bar.containers:
        sns_bar.bar_label(bars, fmt='%.2f', padding=3, fontsize = 15)
    fig.suptitle(gene, fontsize = 30)

    fig.tight_layout()
    plt.show()

    fig.savefig(interest_genes_intact_dir + f"{file}.png", bbox_inches = "tight", dpi = 150)
    
matplotlib.rc_file_defaults()

# In[]
sns.set_theme()
markers_new = ["Ackr3", "Cxcr3", "Cxcr4", "Cxcl11", "Cxcl9", "Cxcl10", "Cxcl12", "Ifng", "Tnfsf10"]
for gene in markers_new:
    # only on luminal cells?
    expr_df = pd.DataFrame(columns = ["Expr", "annot", "genotype", "age"])
    
    if gene not in adata_intact.var_names:
        print(f"{gene} not in adata_intact")
        continue

    fig = plt.figure(figsize = (23, 14))
    ax = fig.subplots(nrows = 2, ncols = 1)

    expr_df["Expr"] = adata_intact[:,gene].X.toarray().squeeze()
    expr_df[["annot", "genotype", "age", "sample"]] = adata_intact.obs[["annot (lt_correct)", "genotype", "age", "sample"]].values
    # NOTE: not interested in SV
    expr_df = expr_df[expr_df["annot"] != "SV"]

    expr_df_12wk = expr_df[expr_df["age"] == "12wk"]
    expr_df_18wk = expr_df[expr_df["age"] == "18wk"]
    
    sns.boxplot(data = expr_df_12wk, x = "annot", y = "Expr", hue = "genotype", ax =ax[0],
                order = np.unique(expr_df["annot"].values.squeeze()))
    
    sns.boxplot(data = expr_df_18wk, x = "annot", y = "Expr", hue = "genotype", ax =ax[1],
                order = np.unique(expr_df["annot"].values.squeeze()))
    
    leg = ax[0].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
    ax[0].tick_params(axis='x', labelrotation = 45)
    ax[0].set_xlabel(None)
    ax[0].set_ylabel("Expr", fontsize = 20)
    ax[0].tick_params(labelsize = 20)
    ax[0].legend(loc='upper left', prop={'size': 20}, frameon = False, bbox_to_anchor=(1.04, 1))

    leg = ax[1].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))
    ax[1].tick_params(axis='x', labelrotation = 45)
    ax[1].set_xlabel(None)
    ax[1].set_ylabel("Expr", fontsize = 20)
    ax[1].tick_params(labelsize = 20)
    ax[1].legend(loc='upper left', prop={'size': 20}, frameon = False, bbox_to_anchor=(1.04, 1))

    fig.suptitle(gene, fontsize = 30)
    fig.tight_layout()
    fig.savefig(PROJECT_DIR + "results_scrnaseq/markers_new/" + f"{gene}.png", bbox_inches = "tight", dpi = 150)

# In[]
# In summary, TFF3+ luminal cells in prostate cancer are associated with more aggressive and potentially treatment-resistant forms of the disease.
# TFF3's role in enhancing cancer cell survival, proliferation, and invasion makes it a promising target for further research in diagnostic and therapeutic strategies for prostate cancer.

# hormone related genes
# female
# check the ER markers of Tff3+ Luminal
ER_markers = ["Esr1", "Esr2", "Pgr", "Gata3", "Foxa1", "Cyp19a1", "Greb1", "Ccnd1", "Bcl2"]
gene_expr_er = pd.DataFrame(adata_intact[:, ER_markers].X.toarray(), columns = ER_markers)
fig = utils.plot_embeds_continuous(embed = adata_intact.obsm["X_seurat_umap"], annos = gene_expr_er, ncols = 3, figsize = (9,6))
fig.savefig(vis_intact_dir + f"er_enriched.png", bbox_inches = "tight", dpi = 150)

# Ar signaling pathway
AR_markers = ["Ar", "Nkx3-1", "Tmprss2", "Fkbp5", "Slc45a3", "Acpp", "Srd5a1", "Srd5a2", "Srd5a3"]
gene_expr_ar = pd.DataFrame(adata_intact[:, AR_markers].X.toarray(), columns = AR_markers)
fig = utils.plot_embeds_continuous(embed = adata_intact.obsm["X_seurat_umap"], annos = gene_expr_ar, ncols = 3, figsize = (9,6))
fig.savefig(vis_intact_dir + f"ar_enriched.png", bbox_inches = "tight", dpi = 150)

gene_expr_ar["annot"] = [x for x in adata_intact.obs["annot (lt_correct)"].values]
gene_expr_ar = gene_expr_ar[gene_expr_ar["annot"].isin(["Luminal", "Luminal (Spink1+)", "Club epithelia", "Basal"])]
fig = plt.figure(figsize = (15, 15))
ax = fig.subplots(nrows = 3, ncols = 2)
sns.boxplot(gene_expr_ar, x = "annot", y = "Ar", ax = ax[0,0])
sns.boxplot(gene_expr_ar, x = "annot", y = "Tmprss2", ax = ax[0,1])
sns.boxplot(gene_expr_ar, x = "annot", y = "Fkbp5", ax = ax[1,0])
sns.boxplot(gene_expr_ar, x = "annot", y = "Slc45a3", ax = ax[1,1])
sns.boxplot(gene_expr_ar, x = "annot", y = "Srd5a3", ax = ax[2,0])
fig.savefig(vis_intact_dir + f"ar_enriched_boxplot.png", bbox_inches = "tight", dpi = 150)

# hormone markers
hormone_markers = ["Agt", "Ramp1", "Plcb1", "Prkca", "Kit", "Naip6", "Nr3c2", "Pik3r3", "Pid1", "Gpam", "Hdac9", "Ppargc1a", "Nucb2", "Nr4a2", "Ddit4", "Nr4a3", "Enpp1", "Sorbs1", "Irs2", "Naip1", "Grb14"]
gene_expr = pd.DataFrame(adata_intact[:, hormone_markers].X.toarray(), columns = hormone_markers)
fig = utils.plot_embeds_continuous(embed = adata_intact.obsm["X_seurat_umap"], annos = gene_expr, ncols = 7, figsize = (9,6))
fig.savefig(vis_intact_dir + f"hormone_enriched.png", bbox_inches = "tight", dpi = 150)


# In[]
# # Percentage of cells with expressed genes 
# interest_genes_intact_dir = "../results_scrnaseq/interest_genes_intact/percent_expr/"

# plt.rcParams["font.size"] = 15

# for gene, file in zip(interest_genes, full_names):

#     # only on luminal cells?
#     expr_df = pd.DataFrame(columns = ["Expr", "annot", "genotype", "age"])
#     expr_df["Expr"] = adata_intact[:,gene].X.toarray().squeeze()
#     expr_df[["annot", "genotype", "age"]] = adata_intact.obs[["annot", "genotype", "age"]].values

#     # calculate the percentage of cells expressing the gene
#     expr_df_pp12 = expr_df[(expr_df["age"] == "12wk") & (expr_df["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)")]
#     expr_df_ppc12 = expr_df[(expr_df["age"] == "12wk") & (expr_df["genotype"] != "PbCre(+/-),Pten(-/-),P53(-/-)")]
#     expr_df_pp18 = expr_df[(expr_df["age"] == "18wk") & (expr_df["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)")]
#     expr_df_ppc18 = expr_df[(expr_df["age"] == "18wk") & (expr_df["genotype"] != "PbCre(+/-),Pten(-/-),P53(-/-)")]

#     percent_expr_pp12 = np.sum(expr_df_pp12["Expr"].values != 0)/expr_df_pp12.shape[0]
#     percent_expr_ppc12 = np.sum(expr_df_ppc12["Expr"].values != 0)/expr_df_ppc12.shape[0]
#     percent_expr_pp18 = np.sum(expr_df_pp18["Expr"].values != 0)/expr_df_pp18.shape[0]
#     percent_expr_ppc18 = np.sum(expr_df_ppc18["Expr"].values != 0)/expr_df_ppc18.shape[0]

#     # calculate the percentage of immune cells expressing the gene
#     expr_df = expr_df[expr_df["annot"].isin(["Lymphoid", "Monocytes", "Macrophage"])]
#     expr_df_pp12 = expr_df[(expr_df["age"] == "12wk") & (expr_df["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)")]
#     expr_df_ppc12 = expr_df[(expr_df["age"] == "12wk") & (expr_df["genotype"] != "PbCre(+/-),Pten(-/-),P53(-/-)")]
#     expr_df_pp18 = expr_df[(expr_df["age"] == "18wk") & (expr_df["genotype"] == "PbCre(+/-),Pten(-/-),P53(-/-)")]
#     expr_df_ppc18 = expr_df[(expr_df["age"] == "18wk") & (expr_df["genotype"] != "PbCre(+/-),Pten(-/-),P53(-/-)")]

#     percent_expr_immune_pp12 = np.sum(expr_df_pp12["Expr"].values != 0)/expr_df_pp12.shape[0]
#     percent_expr_immune_ppc12 = np.sum(expr_df_ppc12["Expr"].values != 0)/expr_df_ppc12.shape[0]
#     percent_expr_immune_pp18 = np.sum(expr_df_pp18["Expr"].values != 0)/expr_df_pp18.shape[0]
#     percent_expr_immune_ppc18 = np.sum(expr_df_ppc18["Expr"].values != 0)/expr_df_ppc18.shape[0]

#     fig = plt.figure(figsize = (12,12))
#     axs = fig.subplots(nrows = 2, ncols = 2)
#     axs[0,0].pie([percent_expr_pp12, 1-percent_expr_pp12], labels = ["Expressed", None], autopct='%.2f%%')
#     axs[0,1].pie([percent_expr_ppc12, 1-percent_expr_ppc12], labels = ["Expressed", None], autopct='%.2f%%')
#     axs[1,0].pie([percent_expr_pp18, 1-percent_expr_pp18], labels = ["Expressed", None], autopct='%.2f%%')
#     axs[1,1].pie([percent_expr_ppc18, 1-percent_expr_ppc18], labels = ["Expressed", None], autopct='%.2f%%')

#     axs[0,0].set_title("CTRL (12wk)")
#     axs[0,1].set_title("CXCR7 KO (12wk)")
#     axs[1,0].set_title("CTRL (18wk)")
#     axs[1,1].set_title("CXCR7 KO (18wk)")

#     fig.suptitle(f"{gene}: percentage of expression", fontsize = 30)
#     fig.tight_layout()
#     fig.savefig(interest_genes_intact_dir + f"all/{file}.png", bbox_inches = "tight", dpi = 150)

#     fig = plt.figure(figsize = (12,12))
#     axs = fig.subplots(nrows = 2, ncols = 2)
#     axs[0,0].pie([percent_expr_immune_pp12, 1-percent_expr_immune_pp12], labels = ["Expressed", None], autopct='%.2f%%')
#     axs[0,1].pie([percent_expr_immune_ppc12, 1-percent_expr_immune_ppc12], labels = ["Expressed", None], autopct='%.2f%%')
#     axs[1,0].pie([percent_expr_immune_pp18, 1-percent_expr_immune_pp18], labels = ["Expressed", None], autopct='%.2f%%')
#     axs[1,1].pie([percent_expr_immune_ppc18, 1-percent_expr_immune_ppc18], labels = ["Expressed", None], autopct='%.2f%%')

#     axs[0,0].set_title("CTRL (12wk)")
#     axs[0,1].set_title("CXCR7 KO (12wk)")
#     axs[1,0].set_title("CTRL (18wk)")
#     axs[1,1].set_title("CXCR7 KO (18wk)")

#     fig.suptitle(f"{gene}: percentage of immune expression", fontsize = 30)
#     fig.tight_layout()
#     fig.savefig(interest_genes_intact_dir + f"immune/immune_{file}.png", bbox_inches = "tight", dpi = 150)


# %%
