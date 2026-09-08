#!/usr/bin/env python
# -*- coding: utf-8 -*-
__author__ = "Xian Xia"

import os, glob
import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import anndata
import palantir
import phate
from scipy.stats import pearsonr, fisher_exact

from src import *

## data input ##
# color
color_palette = pd.read_csv("input_per_sample/GroupColor.tsv", sep ='\t', index_col = "Group").to_dict() # for color of each group
color_palette = color_palette["Color"]

branch_color = ["#8C291B", "#BE6530", "#D49773", "#EBCDBD", "#CBDDE5", "#72A7C2", "#21709E", "#1E3F7A"]
branch_cmap = LinearSegmentedColormap.from_list('branch_color', branch_color)

roma_color = ["#263B90", "#2464AD", "#3591C0", "#5EC1D3", "#AADBCD", "#D1E1A2", "#CAB452", "#B1802C", "#995223", "#7D1B16"]
roma_cmap = LinearSegmentedColormap.from_list('roma_color', roma_color)
roma_cmap_half = LinearSegmentedColormap.from_list('roma_color2', roma_color[4:])

adata = sc.read_h5ad("peri_blood_pd.h5ad") # This is the matrix constructed by RNA expression profile from both mouse anchor data and human PD patients on KEGG pathway enrichment level. The enrichment results were obtained from ICFR-fine correction.

## clustering with leiden ##
sc.pp.neighbors(adata, n_pcs=40, n_neighbors=10, use_rep = "X", metric = "cosine") 
for resolution in [0.1, 0.2, 0.3]:
    sc.tl.leiden(adata, resolution=resolution)
    sc.pl.umap(adata, size=80, color=["leiden"], save= '_' + str(resolution) + "_leiden.pdf")
    adata.obs["leiden"].to_csv(str(resolution) + "_leiden.csv")
# tsne
sc.tl.tsne(adata, n_pcs = 40, use_rep = "X", learning_rate = 100)
sc.pl.tsne(adata, size=80, color = "Group", save=".pdf", palette = color_palette) # size=40, 
# umap
sc.tl.umap(adata, maxiter = 3000, spread = 3)
sc.pl.umap(adata, size=80, color = "Group", save=".pdf", palette = color_palette) # size=40, 
# phate
sc.external.tl.phate(adata, n_components=2, k=15, a=100, knn_dist="euclidean", mds_dist='correlation', mds_solver="smacof", verbose = False)
sc.external.pl.phate(adata, color = "Group", palette = color_palette, save="all.pdf", size=30)

## distribution ##
adata.obs["cell_gsea_mean"] = adata.X.mean(axis=1)
adata.obs["cell_gsea_median"] = np.median(adata.X, axis=1)
adata.obs["cell_gsea_abs_mean"] = np.abs(adata.X).mean(axis=1)
adata.obs["cell_gsea_abs_median"] = np.median(np.abs(adata.X), axis=1)
adata.obs["medoid"] = np.sqrt(np.sum( (adata.X - adata.X.mean(axis=0))**2, axis = 1 )) # 距离中点
adata.obs["abs_medoid"] = np.sqrt(np.sum( (np.abs(adata.X) - np.abs(adata.X).mean(axis=0))**2, axis = 1 )) # abs 距离中点

for tmp in ["abs_medoid", "cell_gsea_median", "cell_gsea_mean","cell_gsea_abs_mean","cell_gsea_abs_median", "medoid"]:
    sc.external.pl.phate(adata, size=80, color = tmp, save="{tmp}.pdf".format(tmp=tmp),color_map = roma_cmap)
    sc.pl.umap(adata, size=80, color = tmp, save="{tmp}.pdf".format(tmp=tmp))

## projection ##
start_cell = adata.obs.index[np.argmin(adata.obs["medoid"])]
adata.obsm["X_pca"] = adata.X

dm_res = palantir.utils.run_diffusion_maps(adata, n_components=10, knn=40)
ms_data = palantir.utils.determine_multiscale_space(adata)
pr_res = palantir.core.run_palantir(
    adata, start_cell, num_waypoints=500, 
    knn=15, max_iterations=100, 
    scale_components=False, n_jobs=10, use_early_cell_as_start=False
)
palantir.plot.plot_palantir_results(adata, s=3, embedding_basis="X_phate")
plt.savefig('figures/{k1}_{k2}_pr_res_phate.pdf'.format(k1=40, k2=15))
palantir.plot.plot_palantir_results(adata, s=3, embedding_basis="X_umap")
plt.savefig('figures/{k1}_{k2}_pr_res_umap.pdf'.format(k1=40, k2=15))
masks = palantir.presults.select_branch_cells(adata, q=0.03, eps=0.03)
palantir.plot.plot_branch_selection(adata, embedding_basis="X_phate")
plt.savefig('figures/{k1}_{k2}_branch_phate.pdf'.format(k1=40, k2=15))
palantir.plot.plot_branch_selection(adata, embedding_basis="X_umap") 
plt.savefig('figures/{k1}_{k2}_branch_umap.pdf'.format(k1=40, k2=15))
# hignlight start and end point
terminals = ["e_"+ x for x in adata.obsm["branch_masks"].columns]
palantir.plot.highlight_cells_on_umap(adata, 
    pd.Series(["s_"+start_cell] + terminals, 
        index=[start_cell] + list(adata.obsm["branch_masks"].columns)), 
    embedding_basis="X_phate")
plt.savefig('figures/{k1}_{k2}_terminal.phate.pdf'.format(k1=40, k2=15))
print(["s_"+start_cell] + terminals)

masks = palantir.presults.select_branch_cells(adata, q=0.03, eps=0.03)
palantir.plot.plot_branch_selection(adata, embedding_basis="X_phate")
plt.savefig('figures/branch_phate.pdf')


## branch annotaion with mouse samples ## 
# use fisher's exact test to naming the cluster/branch
ad_mouse = adata[~adata.obs['Experiment'].isna()]
ct = pd.crosstab(ad_mouse.obs['Experiment'], ad_mouse.obs['leiden'])
for exp_name in ct.index:
    print(exp_name)
    subct = pd.concat([ct.loc[[exp_name]], ct.drop(index=exp_name).sum().to_frame().T]).reindex(columns=['1', '0'])
    print(subct)
    res1 = fisher_exact(subct, alternative='greater')

    subct = subct.reindex(columns = ['0', '1'])
    res2 = fisher_exact(subct, alternative='greater')
    print(res1.statistic, res1.pvalue, res2.statistic, res2.pvalue)

# check prob association with mouse age/treatment duration
ad_mouse.obs.to_csv("ad_mouse.obs.csv")
for exp_name in ct.index:
    subad = ad_mouse[ad_mouse.obs['Experiment'] == exp_name]
    print(exp_name, 
        spearmanr(subad.obs['Age'], subad.obs['prob']),
        spearmanr(subad.obs['Age'], subad.obs['palantir_pseudotime']),
        spearmanr(subad.obs['Age'], subad.obs['palantir_entropy']) )

# check overlap with phenotypical subtypes
column_mapping = {"M501":"SNCA", 'PD-PDMK563CM6-BLM0T1':"MPTP"}
adata.obsm["branch_masks"]= pd.DataFrame({'SNCA':adata.obs.leiden=='1', "MPTP":adata.obs.leiden=='0'})

target_index = adata.obs['participant_id']
pace_list = pd.read_csv('pace.txt', sep='\t',comment='#')
for i in range(pace_list.shape[0]):
    df = read_in_pace(pace_list, i)
    category_trajactory(df, pace_list.filename[i])

## feature importance in branch defination ## 
# clustering
gene_trends = palantir.presults.compute_gene_trends(adata) 

communities1 = palantir.presults.cluster_gene_trends(adata, "SNCA", adata.var_names)
palantir.plot.plot_gene_trend_clusters(adata, branch_name="SNCA")
plt.savefig('figures/SNCA_clusters.pdf')

communities2 = palantir.presults.cluster_gene_trends(adata, "MPTP", adata.var_names)
palantir.plot.plot_gene_trend_clusters(adata, branch_name="MPTP")
plt.savefig('figures/MPTP_clusters.pdf')

pcc_result = pd.DataFrame(adata.X).apply(lambda row: pearsonr(row, adata.obs["prob"]), axis=0).T
pcc_result.columns = ["pcc", "pvalue"]
pcc_result.index = adata.var.index
pcc_result.to_csv("figures/pathway.pcc_result.csv")

pcc_result2 = pcc_result.copy()
pcc_result2["statistic_sign"] = [-1 if x <0 else 1 for x in pcc_result['pcc'] ]
pcc_result2.drop("pcc", axis = 1, inplace = True)
pcc_result2.to_csv("figures/pathway.pcc_result2.csv")