
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

# ColorMap
# Define the colormap from grey to white to purple
colors = [(0.7, 0.7, 0.7), (1, 1, 1), (1, 0, 0)]  # Grey to White to Purple
cmap_name = 'grey_to_white_to_purple'
cmap_expr = LinearSegmentedColormap.from_list(cmap_name, colors)
green_red = LinearSegmentedColormap.from_list('green_to_red', [(0, 0.7, 0), (1, 1, 1), (1, 0, 0), (0.5, 0, 0.5)], N=500)
SUPER_MAGMA = LinearSegmentedColormap.from_list('super_magma', colors=['#e0e0e0', '#dedede', '#fff68f', '#ffec8b', '#ffc125', '#ee7600', '#ee5c42', '#cd3278', '#c71585', '#68228b'], N=500)


colors = [
    "#e6194b",  # red
    "#3cb44b",  # green
    "#ffe119",  # yellow
    "#4363d8",  # blue
    "#f58231",  # orange
    "#911eb4",  # purple
    "#46f0f0",  # cyan
    "#f032e6",  # magenta
    "#bcf60c",  # lime
    "#fabebe",  # pink
    "#008080",  # teal
    "#e6beff",  # lavender
    "#9a6324",  # brown
    "#fffac8",  # light yellow
    "#800000"   # maroon
]

# Create a custom colormap using the defined colors
cmap15colors = ListedColormap(colors)


def plot_embeds(embed, annos, figsize = (20,10), axis_label = "Latent", label_inplace = False, legend = True, **kwargs):
    """\
    Description:
    ----------------
        Plot latent space, 
    Parameters
        embed:
            the cell embedding, of the shape (ncells, nembeds)
        annos:
            the data frame of cluster annotations of the cells in `embed'
        save:
            file name for the figure
        figsize:
            figure size

    """
    _kwargs = {
        "s": 10,
        "alpha": 0.5,
        "markerscale": 1,
        "text_size": "large",
        "ncols": None,
        "colormap": None
    }
    _kwargs.update(kwargs)

    if _kwargs["ncols"] is None:
        ncols = annos.shape[1]
    else:
        ncols = _kwargs["ncols"]
    nrows = int(np.ceil(annos.shape[1]/ncols))

    fig = plt.figure(figsize = (figsize[0] * ncols, figsize[1] * nrows), dpi = 300, constrained_layout=True)
    axs = fig.subplots(nrows = nrows, ncols = ncols)
    for idx, anno_name in enumerate(annos.columns):
        unique_anno = annos[anno_name].cat.categories
        anno = np.array(annos[anno_name].values)
        

        if (nrows == 1) & (ncols == 1): 
            ax = axs
        elif (nrows == 1) | (ncols == 1):
            ax = axs[idx]
        else:
            ax = axs[idx//_kwargs["ncols"], idx%_kwargs["ncols"]]

        if _kwargs["colormap"] is None:
            colormap = plt.cm.get_cmap("tab20")
        else:
            colormap = _kwargs["colormap"]

        texts = []
        for i, cluster_type in enumerate(unique_anno):
            # print(np.where(anno == cluster_type)[0])
            if isinstance(_kwargs["s"], list):
                s = _kwargs["s"][i]
            else:
                s = _kwargs["s"]

            if isinstance(_kwargs["alpha"], list):
                alpha = _kwargs["alpha"][i]
            else:
                alpha = _kwargs["alpha"]

            embed_clust = embed[np.where(anno == cluster_type)[0],:]
            ax.scatter(embed_clust[:,0], embed_clust[:,1], color = colormap(i), label = cluster_type, s = s, alpha = alpha)
            # text on plot
            if label_inplace:
                texts.append(ax.text(np.median(embed_clust[:,0]), np.median(embed_clust[:,1]), color = "black", s = unique_anno[i], fontsize = _kwargs["text_size"], weight = 'semibold', in_layout = True))

        if legend:
            leg = ax.legend(loc='upper left', prop={'size': 15}, frameon = False, ncol = (len(unique_anno) // 15) + 1, bbox_to_anchor=(1.04, 1), markerscale = _kwargs["markerscale"])
            for lh in leg.legend_handles: 
                lh.set_alpha(1)
                lh.set_sizes([70])

        ax.tick_params(axis = "both", which = "major", labelsize = 15)

        # ax.set_xlabel(axis_label + " 1", fontsize = 19)
        # ax.set_ylabel(axis_label + " 2", fontsize = 19)
        ax.xaxis.set_major_locator(plt.MaxNLocator(4))
        ax.yaxis.set_major_locator(plt.MaxNLocator(4))
        ax.xaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))
        ax.yaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))

        ax.spines['right'].set_visible(False)
        ax.spines['top'].set_visible(False)

        # remmove tick labels, not useful for visualization
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.set_xticks([])
        ax.set_yticks([])
        # remove axis too
        ax.spines['left'].set_visible(False)
        ax.spines['bottom'].set_visible(False)

        ax.set_title(anno_name, fontsize = 20)
        # adjust position
        # if label_inplace:
        #     adjust_text(texts, only_move={'points':'xy', 'texts':'xy'})

    return fig



def plot_embeds_continuous(embed, annos, figsize = (20,10), axis_label = "Latent", **kwargs):
    """\
    Description:
    ----------------
        Plot latent space, 
    Parameters
        embed:
            the cell embedding, of the shape (ncells, nembeds)
        annos:
            the data frame of cluster annotations of the cells in `embed'
        save:
            file name for the figure
        figsize:
            figure size

    """
    _kwargs = {
        "s": 10,
        "alpha": 0.5,
        "markerscale": 1,
        "text_size": "large",
        "ncols": None,
        "colormap": None,
        "vmax": None,
    }
    _kwargs.update(kwargs)

    if _kwargs["ncols"] is None:
        ncols = annos.shape[1]
    else:
        ncols = _kwargs["ncols"]
    nrows = int(np.ceil(annos.shape[1]/ncols))

    fig = plt.figure(figsize = (figsize[0] * ncols, figsize[1] * nrows), dpi = 300, constrained_layout=True)
    axs = fig.subplots(nrows = nrows, ncols = ncols)
    # for idx, anno_name in enumerate(annos.columns):
    for idx in range(nrows * ncols):
        if (nrows == 1) & (ncols == 1): 
            ax = axs
        elif (nrows == 1) | (ncols == 1):
            ax = axs[idx]
        else:
            ax = axs[idx//_kwargs["ncols"], idx%_kwargs["ncols"]]

        if idx < len(annos.columns):
            anno_name = annos.columns[idx]
            anno = np.array(annos[anno_name].values)

            if _kwargs["colormap"] is None:
                colormap = SUPER_MAGMA
            else:
                colormap = _kwargs["colormap"]

            # sort according to the ascending of color
            p = ax.scatter(embed[np.argsort(anno),0], embed[np.argsort(anno),1], c = anno[np.argsort(anno)], cmap = colormap, s = _kwargs["s"], alpha = _kwargs["alpha"])

            ax.tick_params(axis = "both", which = "major", labelsize = 15)

            # ax.set_xlabel(axis_label + " 1", fontsize = 19)
            # ax.set_ylabel(axis_label + " 2", fontsize = 19)
            ax.xaxis.set_major_locator(plt.MaxNLocator(4))
            ax.yaxis.set_major_locator(plt.MaxNLocator(4))
            ax.xaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))
            ax.yaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))

            cbar = fig.colorbar(p, fraction=0.046, pad=0.04, ax = ax)
            if _kwargs["vmax"] is not None:
                p.set_clim(0, _kwargs["vmax"][idx])
                cbar.update_normal(p)
            cbar.ax.tick_params(labelsize = 20)

            ax.set_title(anno_name, fontsize = 20)
        ax.spines['right'].set_visible(False)
        ax.spines['top'].set_visible(False)

        # remmove tick labels, not useful for visualization
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        # remove axis too
        # ax.spines['left'].set_visible(False)
        # ax.spines['bottom'].set_visible(False)
        ax.set_axis_off()

        # adjust position
        # if label_inplace:
        #     adjust_text(texts, only_move={'points':'xy', 'texts':'xy'})

    return fig


def plot_by_batch(x_rep, annos = None, batches = None, figsize = (20,10), axis_label = "Latent", label_inplace = False, legend = True, **kwargs):
    """\
    Description:
    -------------
        Plot the cell embedding (x_rep) by batches

    Parameters:
    -------------
        x_rep:
            cell representation (ncells, ndims)
        annos:
            cell annotation (ncells,)
        batches:
            cell batches (n_samples,)
        save
            file name for the figure
        figsize
            figure size
    """
    _kwargs = {
        "s": 10,
        "alpha": 0.7,
        "markerscale": 1,
        "text_size": "large",
        "colormap": None,
        "ncols":1,
        "remove_axis": False
    }
    _kwargs.update(kwargs)

    unique_batch = np.unique(batches)
    unique_cluster = np.unique(annos) 

    nrows = int(np.ceil(len(unique_batch)/_kwargs["ncols"]))
    ncols = _kwargs["ncols"]    
    fig = plt.figure(figsize = (figsize[0] * ncols, figsize[1] * nrows), dpi = 300, constrained_layout=True)

    axs = fig.subplots(nrows = nrows, ncols = ncols)

    # load colormap for annos
    if _kwargs["colormap"] is None:
        colormap = plt.cm.get_cmap("tab20", len(unique_cluster))
    else:
        colormap = _kwargs["colormap"]

    # loop through unique batches
    for idx, batch in enumerate(unique_batch):
        x_batch = x_rep[batches == batch]
        annos_batch = annos[batches == batch]
        texts = []
        for j, cluster_type in enumerate(unique_cluster):
            index = np.where(annos_batch == cluster_type)[0]
            if len(index) > 0:
                if (nrows == 1) & (ncols == 1): 
                    ax = axs
                elif (nrows == 1) | (ncols == 1):
                    ax = axs[idx]
                else:
                    ax = axs[idx//_kwargs["ncols"], idx%_kwargs["ncols"]]
                ax.scatter(x_batch[index,0], x_batch[index,1], color = colormap(j), label = cluster_type, s = _kwargs["s"], alpha = _kwargs["alpha"])
                # text on plot
                if label_inplace:
                    # if exist cells
                    if x_batch[index,0].shape[0] > 0:
                        texts.append(ax.text(np.median(x_batch[index,0]), np.median(x_batch[index,1]), color = "black", s = cluster_type, fontsize = _kwargs["text_size"], weight = 'semibold', in_layout = True))
        
        if legend:
            leg = ax.legend(loc='upper left', prop={'size': 15}, frameon = False, ncol = (len(unique_cluster) // 15) + 1, bbox_to_anchor=(1.04, 1), markerscale = _kwargs["markerscale"])
            # for lh in leg.legendHandles: 
            #     lh.set_alpha(1)

            
        ax.set_title(batch, fontsize = 25)

        ax.tick_params(axis = "both", which = "major", labelsize = 15)

        ax.set_xlabel(axis_label + " 1", fontsize = 19)
        ax.set_ylabel(axis_label + " 2", fontsize = 19)

        ax.spines['right'].set_visible(False)
        ax.spines['top'].set_visible(False)  

        ax.set_xlim(np.min(x_batch[:,0]), np.max(x_batch[:,0]))
        ax.set_ylim(np.min(x_batch[:,1]), np.max(x_batch[:,1]))
        ax.xaxis.set_major_locator(plt.MaxNLocator(4))
        ax.yaxis.set_major_locator(plt.MaxNLocator(4))
        ax.xaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))
        ax.yaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))

        # remmove tick labels, not useful for visualization
        if _kwargs["remove_axis"]:
            ax.set_xticklabels([])
            ax.set_yticklabels([])
            # remove axis too
            ax.set_axis_off()
            ax.set_xlabel(None)
            ax.set_ylabel(None)
        # if label_inplace:
        #     adjust_text(texts, only_move={'points':'xy', 'texts':'xy'})        
        plt.tight_layout()
    return fig

# OLD function
def plot_latent(zs, annos = None, batches = None, mode = "annos", save = None, figsize = (20,10), axis_label = "Latent", label_inplace = False, legend = True, **kwargs):
    """\
    Description
        Plot latent space
    Parameters
        z1
            the latent space of first data batch, of the shape (n_samples, n_dimensions)
        z2
            the latent space of the second data batch, of the shape (n_samples, n_dimensions)
        anno1
            the cluster annotation of the first data batch, of the  shape (n_samples,)
        anno2
            the cluster annotation of the second data batch, of the  shape (n_samples,)
        mode
            "joint": plot two latent spaces(from two batches) into one figure
            "separate" plot two latent spaces separately
        save
            file name for the figure
        figsize
            figure size
    """
    _kwargs = {
        "s": 10,
        "alpha": 0.7,
        "markerscale": 1,
        "text_size": "large",
        "colormap": None
    }
    _kwargs.update(kwargs)

    fig = plt.figure(figsize = figsize, dpi = 300, constrained_layout=True)
    if (mode == "annos") | (mode == "batches"):
        ax = fig.add_subplot()
        if mode == "annos":
            unique_cluster = np.unique(annos)
            if _kwargs["colormap"] is None:
                colormap = plt.cm.get_cmap("tab20", len(unique_cluster))
            else:
                colormap = _kwargs["colormap"]
        else:
            unique_cluster = np.unique(batches)
            if _kwargs["colormap"] is None:
                colormap = plt.cm.get_cmap("tab20", len(unique_cluster))
            else:
                colormap = _kwargs["colormap"]

        texts = []
        for i, cluster_type in enumerate(unique_cluster):
            if mode == "annos":
                index = np.where(annos == cluster_type)[0]
            else:
                index = np.where(batches == cluster_type)[0]
            z_clust = zs[index,:]
            ax.scatter(z_clust[:,0], z_clust[:,1], color = colormap(i), label = cluster_type, s = _kwargs["s"], alpha = _kwargs["alpha"])
            # text on plot
            if label_inplace:
                texts.append(ax.text(np.median(z_clust[:,0]), np.median(z_clust[:,1]), color = "black", s = unique_cluster[i], fontsize = _kwargs["text_size"], weight = 'semibold', in_layout = True))
        
        if legend:
            leg = ax.legend(loc='upper left', prop={'size': 15}, frameon = False, ncol = (len(unique_cluster) // 15) + 1, bbox_to_anchor=(1.04, 1), markerscale = _kwargs["markerscale"])
            # for lh in leg.legendHandles: 
            #     lh.set_alpha(1)

        ax.tick_params(axis = "both", which = "major", labelsize = 15)

        ax.set_xlabel(axis_label + " 1", fontsize = 19)
        ax.set_ylabel(axis_label + " 2", fontsize = 19)
        ax.xaxis.set_major_locator(plt.MaxNLocator(4))
        ax.yaxis.set_major_locator(plt.MaxNLocator(4))
        ax.xaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))
        ax.yaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))

        ax.spines['right'].set_visible(False)
        ax.spines['top'].set_visible(False)  
        # adjust position
        # if label_inplace:
        #     adjust_text(texts, only_move={'points':'xy', 'texts':'xy'})

    elif mode == "separate":
        unique_batch = np.unique(batches)
        unique_cluster = np.unique(annos) 
        axs = fig.subplots(len(unique_batch),1)
        if _kwargs["colormap"] is None:
            colormap = plt.cm.get_cmap("tab20", len(unique_cluster))
        else:
            colormap = _kwargs["colormap"]

        for i, batch in enumerate(unique_batch):
            zs_batch = zs[batches == batch]
            annos_batch = annos[batches == batch]
            z_clust = []
            texts = []
            for j, cluster_type in enumerate(unique_cluster):
                index = np.where(annos_batch == cluster_type)[0]
                if len(index) > 0:
                    axs[i].scatter(zs_batch[index,0], zs_batch[index,1], color = colormap(j), label = cluster_type, s = _kwargs["s"], alpha = _kwargs["alpha"])
                    # text on plot
                    if label_inplace:
                        # if exist cells
                        if zs_batch[index,0].shape[0] > 0:
                            texts.append(axs[i].text(np.median(zs_batch[index,0]), np.median(zs_batch[index,1]), color = "black", s = cluster_type, fontsize = _kwargs["text_size"], weight = 'semibold', in_layout = True))
            
            if legend:
                leg = axs[i].legend(loc='upper left', prop={'size': 15}, frameon = False, ncol = (len(unique_cluster) // 15) + 1, bbox_to_anchor=(1.04, 1), markerscale = _kwargs["markerscale"])
                # for lh in leg.legendHandles: 
                #     lh.set_alpha(1)

                
            axs[i].set_title(batch, fontsize = 25)

            axs[i].tick_params(axis = "both", which = "major", labelsize = 15)

            axs[i].set_xlabel(axis_label + " 1", fontsize = 19)
            axs[i].set_ylabel(axis_label + " 2", fontsize = 19)

            axs[i].spines['right'].set_visible(False)
            axs[i].spines['top'].set_visible(False)  

            axs[i].set_xlim(np.min(zs[:,0]), np.max(zs[:,0]))
            axs[i].set_ylim(np.min(zs[:,1]), np.max(zs[:,1]))
            axs[i].xaxis.set_major_locator(plt.MaxNLocator(4))
            axs[i].yaxis.set_major_locator(plt.MaxNLocator(4))
            axs[i].xaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))
            axs[i].yaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))

            # if label_inplace:
            #     adjust_text(texts, only_move={'points':'xy', 'texts':'xy'})        
            plt.tight_layout()
    if save:
        fig.savefig(save, bbox_inches = "tight")





def plot_volcano(df, x = "logFC", y = "adj.P.Val", x_cutoffs = [-np.inf, 2], y_cutoff = 0.01, gene_name = True, ylim = None, xlim = None, figsize = (10, 7), drop_outlier = False):
    from adjustText import adjust_text
    fig = plt.figure(figsize = figsize)
    ax = fig.add_subplot()
    if ylim is None:
        ylim = np.inf
    if xlim is None:
        xlim = np.inf
    else:
        if drop_outlier:
            df = df[(df[x] < xlim) & (df[x] > -xlim)]
        else:
            df.loc[df[x] > xlim, x] = xlim
            df.loc[df[x] < -xlim, x] = -xlim

    ax.scatter(x = df[x], y = df[y].apply(lambda x:-np.log10(max(x, ylim))), s = 1, color = "gray")#, label = "Not significant")
    
    # highlight down- or up- regulated genes
    down = df[(df[x] <= x_cutoffs[0]) & (df[y] <= y_cutoff)]
    up = df[(df[x] >= x_cutoffs[1]) & (df[y] <= y_cutoff)]
    ax.scatter(x = down[x], y = down[y].apply(lambda x:-np.log10(max(x, ylim))), s = 3, label = "Down-regulated", color = "blue")
    ax.scatter(x = up[x], y = up[y].apply(lambda x:-np.log10(max(x, ylim))), s = 3, label = "Up-regulated", color = "red")

    # add legends
    ax.set_xlabel("logFC", fontsize = 15)
    ax.set_ylabel("-logPVal", fontsize = 15)
    ax.set_xlim([-np.max(np.abs(df[x].values)) - 0.5, np.max(np.abs(df[x].values)) + 0.5])
    # ax.set_ylim(-3, 50)
    if len(down) > 0:
        ax.axvline(x_cutoffs[0], color = "grey", linestyle = "--")
    if len(up) > 0:
        ax.axvline(x_cutoffs[1], color = "grey", linestyle = "--")
    ax.axhline(-np.log10(y_cutoff), color = "grey", linestyle = "--")
    leg = ax.legend(loc='upper left', prop={'size': 15}, frameon = False, bbox_to_anchor=(1.04, 1), markerscale = 3)
    # for lh in leg.legendHandles: 
    #     lh.set_alpha(1)

    # add gene names
    if gene_name:
        texts = []
        for i,r in down.iterrows():
            texts.append(plt.text(x = r[x], y = -np.log10(max(r[y], ylim)), s = i, fontsize = 7))

        for i,r in up.iterrows():
            texts.append(plt.text(x = r[x], y = -np.log10(max(r[y], ylim)), s = i, fontsize = 7))
        # # optional, adjust text
        adjust_text(texts)#,arrowprops=dict(arrowstyle="-", color='black', lw=0.5))
    
    return fig, ax


def stack_barplot(data, x, y, hue, colormap = cmap15colors, figsize = (10,7), show_text = False, x_ordered = None, hue_ordered = None):
    """
    Similar to the pie chart
    """
    from adjustText import adjust_text
    import seaborn as sns
    import pandas as pd
    import matplotlib.patches as mpatches
    fig = plt.figure(figsize = figsize)
    ax = fig.add_subplot()
    legend_ct = []
    hue_vals = data[hue].values.squeeze()
    y_vals = data[y].values.squeeze()
    # x should be categorical
    x_vals = data[x].values.squeeze()

    if hue_ordered is None:
        uniq_hue = np.unique(hue_vals)
    else:
        uniq_hue = hue_ordered

    if x_ordered is None:
        uniq_x = np.unique(x_vals)
    else:
        uniq_x = x_ordered

    y_pct_cum = np.array([100] * len(uniq_x))
    for idx, hue_val in enumerate(uniq_hue):
        y_pct_hue = []
        for x_val in uniq_x:
            y_val = y_vals[(hue_vals == hue_val) & (x_vals == x_val)]
            y_pct = y_val/np.sum(y_vals[x_vals == x_val]) * 100
            y_pct_hue.append(y_pct[0])
        y_pct_hue = np.array(y_pct_hue)

        data_hue = pd.DataFrame(columns = [x, y])
        data_hue[x] = uniq_x
        data_hue[y] = y_pct_cum
        data_hue["curr"] = y_pct_hue
        # plot
        bp = sns.barplot(data_hue, x = x, y = y, ax = ax, color = colormap(idx), width = 0.7)

        if show_text:
            texts = []
            for index, row in data_hue.iterrows():
                texts.append(bp.text(row.name, row[y] - row["curr"] * 0.5, str(round(row["curr"], 2)) + "%", color='black', ha="center"))

        # adjust_text(texts, only_move={"text": "y-", "static": "y-", "explode": "y-", "pull": "y-"}, ax = ax)
        y_pct_cum = y_pct_cum - y_pct_hue

        legend_ct.append(mpatches.Patch(color = colormap(idx), label = hue_val))
    ax.legend(loc='upper left', prop={'size': 15}, frameon = False, handles = legend_ct, bbox_to_anchor=(1.04, 1))
    ax.set_ylabel("Percentage", fontsize = 15)
    ax.set_xlabel(None)   

    return fig, ax



def class_infiltration(x_loc, annots, immune_annot, tumor_annot, n_neighbors = 40, thresh = 30):
    """\
        Description:
        ----------------
            Classify if the immune cell infiltrate the tumor or not
        
        Parameters:
        ----------------
            x_loc: the spatial locations of cells
            annots: the annotation of cells (including tumor and immune cell)
            immune_annot: the annotation of immune cell name
            tumor_annot: the annotation of tumor cell name
            n_neighbors: number of neighbors for knn graph construction
            thresh: knn classification threshold
    
    """
    from sklearn.neighbors import NearestNeighbors
    nbrs_full = NearestNeighbors(n_neighbors = n_neighbors).fit(x_loc)
    distances, indices = nbrs_full.kneighbors(x_loc[annots == immune_annot, :])
    infiltration_annot = np.array([f"{immune_annot} (not infil)"] * indices.shape[0], dtype = object)
    for cell in range(indices.shape[0]):
        nbr_cts, nbr_ct_counts = np.unique(annots[indices[cell,:]], return_counts = True)
        if tumor_annot in nbr_cts:
            if nbr_ct_counts[nbr_cts == tumor_annot] > thresh:
                infiltration_annot[cell] = f"{immune_annot} (infil)"
    annots[annots == immune_annot] = infiltration_annot

    return annots


from scipy.stats import ranksums

def compare_infiltration_significance(spatial_loc1, spatial_loc2, windowsize, stepsize, annot_infil1, annot_infil2, name_infil, name_remain, verbose = False):

    xlim1 = [np.min(spatial_loc1[:,0]), np.max(spatial_loc1[:, 0])]
    ylim1 = [np.min(spatial_loc1[:,1]), np.max(spatial_loc1[:, 1])]
    xlim2 = [np.min(spatial_loc2[:,0]), np.max(spatial_loc2[:, 0])]
    ylim2 = [np.min(spatial_loc2[:,1]), np.max(spatial_loc2[:, 1])]


    print("sliding window for dataset 1")
    spatial_loc1_select = []
    prop_infil1 = []
    for window_x in np.arange(xlim1[0], xlim1[1] - windowsize, stepsize):
        for window_y in np.arange(ylim1[0], ylim1[1] - windowsize, stepsize):
            cell_idx = (spatial_loc1[:,0] >= window_x) & (spatial_loc1[:,0] < (window_x + windowsize)) & (spatial_loc1[:,1] >= window_y) & (spatial_loc1[:,1] < (window_y + windowsize))
            num_infil = np.sum(annot_infil1[cell_idx] == name_infil)
            num_remain = np.sum(annot_infil1[cell_idx] == name_remain)
            if (num_infil > 0) & (num_remain > 0):
                spatial_loc1_select.append(spatial_loc1[cell_idx, :])
                if verbose:
                    print(f"window_x: {window_x:.2f} (+ {windowsize}), window_y: {window_y:.2f} (+ {windowsize}), num infil: {num_infil}, num_remain: {num_remain}")
                prop_infil1.append(num_infil/(num_infil + num_remain))

    print("sliding window for dataset 2")
    spatial_loc2_select = []
    prop_infil2 = []
    for window_x in np.arange(xlim2[0], xlim2[1] - windowsize, stepsize):
        for window_y in np.arange(ylim2[0], ylim2[1] - windowsize, stepsize):
            cell_idx = (spatial_loc2[:,0] >= window_x) & (spatial_loc2[:,0] < (window_x + windowsize)) & (spatial_loc2[:,1] >= window_y) & (spatial_loc2[:,1] < (window_y + windowsize))
            num_infil = np.sum(annot_infil2[cell_idx] == name_infil)
            num_remain = np.sum(annot_infil2[cell_idx] == name_remain)
            # if num_infil + num_remain > 0:
            if (num_infil > 0) & (num_remain > 0):
                spatial_loc2_select.append(spatial_loc2[cell_idx, :])
                if verbose:
                    print(f"window_x: {window_x:.2f} (+ {windowsize}), window_y: {window_y:.2f} (+ {windowsize}), num infil: {num_infil}, num_remain: {num_remain}")
                prop_infil2.append(num_infil/(num_infil + num_remain))

    prop_infil1 = np.array(prop_infil1)
    prop_infil2 = np.array(prop_infil2)
    spatial_loc1_select = np.vstack(spatial_loc1_select)
    spatial_loc2_select = np.vstack(spatial_loc2_select)
    
    stat, pval = ranksums(x = prop_infil1, y = prop_infil2, alternative = "greater")
    print(f"pval (1 greater than 2) : {pval:.4f}")
    return pval, prop_infil1, prop_infil2, spatial_loc1_select, spatial_loc2_select

