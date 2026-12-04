# In[]
import pandas as pd
import numpy as np 
import scanpy as sc
import anndata
import scvi
import sys, os
sys.path.append("../")
import utils
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

from sklearn.metrics import confusion_matrix
import seaborn as sns
from matplotlib.colors import LogNorm
import matplotlib

# In[]
dataset = "merfish0617"
nsamples_scanvi = 300
adata_merfish = sc.read_h5ad(f"../results_merfish/results_{dataset}_proseg/annot_{nsamples_scanvi}_combined/" + "scanvi/adata_merfish_combfilter.h5ad")

# log-normalize the data first, adata.X save the raw count
sc.pp.normalize_total(adata_merfish)
sc.pp.log1p(adata_merfish)

gene_list1 = "H2Eb1/Tnfsf10/H2Aa/Cfh/Samd9l/Ifit2/Casp1/Icam1/Cd74/Ddx60/Ifit1bl1/Gbp3/Ifit3/Il4ra/Lgals3bp/Nlrc5/Parp14/Rnf213/H2q7/Oas3/Tap1/Cfb/Oasl1/Ifi44/Znfx1/Ifitm3/Epsti1/Oas2/Stat1/Auts2/Ifih1/Casp4/Sppl2a/Pml/Zbp1/Pla2g4a/Pfkp/Rnf31/Il7/Ifi27l2b/Xaf1/Eif2ak2/Parp12/Sp110/Cmpk2/Dhx58/Herc6/Nfkb1/Casp7/Trim26/Nfkbia/Samhd1/Rsad2/Hif1a/Tapbp/Tnfaip3/Nod1/Irf7/Pnpt1/Cmtr1/Il15/Pim1/Casp8/Adar/Nup93/Eif4e3/Isoc1/Trim25/Nmi"
gene_list2 = "Il6/Pde4b/Oasl1/Casp4/Pfkp/Samd9l/Lgals3bp/Tnfaip3/Epsti1/Ddx60/Mvp/H2q7/Nup93/Cd74/Zbp1/Pim1/Rnf213/Arid5b/Nlrc5/Btg1/Ptpn6/Pml/Il15/Parp14/Ifih1/Trim26/Gbp3/Sp110/Herc6/Irf2/H2DMa/Jak2/Rbck1/Ly6e/Tapbp/H2Q10/Auts2/Casp8/Znfx1/Ncoa3/Tap1/Lysmd2/Psme2/Casp3/Nfkb1/Ripk1/Nfkbia/Isg15/Adar/Il7/Ifitm3/Cmtr1/Ube2l6/Eif2ak2/Stat3/Psme1/Trim25/Irf9/Helz2/Ptpn2/Rapgef6/H2-D1/Il18bp/Stat1/Cmpk2/Peli1/Oas3/Irf7/Rnf31"
gene_list3 = "Tnfsf10/Samd9l/Oas3/Lgals3bp/H2q7/Ddx60/Xaf1/Epsti1/Oas2/Ifit3/Gbp9/Zbp1/Parp14/Ifi44/Rnf213/Ifit2/Nlrc5/Oasl1/Cmpk2/Ifih1/Rtp4/Sp110/Casp7/Irf7/Isg15/Tap1/Nmi/Mt2/Jak2/Parp12/Dhx58/Nod1/Trim25/Isoc1/Stat1/Psmb9/Cd74/Casp4/Stat3/Ifitm3/Tnfaip3/Adar/Eif4e3/Il15ra/Trafd1/Irf1/Helz2/Znfx1/Irf9/Nfkb1/Irf8/Sppl2a/Usp18/Il15/Tapbp/B2m/Tdrd7/Auts2/Btg1/Trim26/Casp8/Eif2ak2/Rsad2/Pml/Cdkn1a/Ifi27/Pfkp/Psmb8"

gene_list1 = gene_list1.split("/")
gene_list2 = gene_list2.split("/")
gene_list3 = gene_list3.split("/")

# 33 genes
gene_list = set(gene_list1).intersection(set(gene_list2)).intersection(set(gene_list3))

# overlap of merfish and gene_list, only 5 genes
gene_list = list(gene_list.intersection(set([x for x in adata_merfish.var.index.values])))

samples = adata_merfish.obs["sample"].cat.categories

# spatial level
gene_expr = pd.DataFrame(data = adata_merfish[:, gene_list].X.toarray(), columns = gene_list, index = adata_merfish.obs.index.values.squeeze())
# no further log is needed
# gene_expr = pd.DataFrame(data = np.log1p(adata_merfish[:, gene_list].X.toarray()), columns = gene_list, index = adata_merfish.obs.index.values.squeeze())
vmax = [np.max(gene_expr[x].squeeze()) for x in gene_list]

# In[]
for sample in samples:
    fig = utils.plot_embeds_continuous(adata_merfish[adata_merfish.obs["sample"] == sample, :].obsm["spatial"], 
                                                annos = gene_expr.loc[adata_merfish.obs["sample"] == sample, :],
                                                colormap = utils.SUPER_MAGMA, vmax = vmax, figsize = (10,6), ncols = 2, s = 2)
    fig.suptitle(sample, fontsize = 35)
    fig.savefig(f"../results_merfish/results_{dataset}_proseg/ifng_spatial_{sample}.png", dpi = 200)

# umap level
for sample in samples:
    fig = utils.plot_embeds_continuous(adata_merfish[adata_merfish.obs["sample"] == sample, :].obsm["X_scanvi_umap"], 
                                                annos = gene_expr.loc[adata_merfish.obs["sample"] == sample, :],
                                                colormap = utils.SUPER_MAGMA, vmax = vmax, figsize = (10,6), ncols = 2, s = 2)
    fig.suptitle(sample, fontsize = 35)
    fig.savefig(f"../results_merfish/results_{dataset}_proseg/ifng_umap_{sample}.png", dpi = 200)


# In[]
sns.set_theme()
gene_expr["sample"] = adata_merfish.obs["sample"].values
gene_expr["ct"] = adata_merfish.obs["annot_comb"].values
fig = plt.figure(figsize = (30,15))
ax = fig.subplots(nrows = 3, ncols = 2)
for i, gene in enumerate(gene_list):
    sns.violinplot(data = gene_expr, x = "ct", y = gene, hue = "sample", ax = ax[i//2, i%2])
    ax[i//2, i%2].set_xlabel(None)
    ax[i//2, i%2].set_title(gene, fontsize = 20)
    ax[i//2, i%2].set_ylabel("Expr", fontsize = 15)
    ax[i//2, i%2].tick_params(axis='x', labelsize=15, rotation = 45)
    ax[i//2, i%2].tick_params(axis='y', labelsize=15)

    leg = ax[i//2, i%2].legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1))

ax[2,1].axis('off')
fig.tight_layout()
fig.savefig(f"../results_merfish/results_{dataset}_proseg/ifng_violinexpr_{sample}.png", dpi = 200)
matplotlib.rc_file_defaults()
# %%
