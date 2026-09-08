#!/usr/bin/env python
# -*- coding: utf-8 -*-
__author__ = "Xian Xia"

import os, glob
import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import anndata
import palantir
import phate
from scipy.stats import kstest, chisquare, barnard_exact, boschloo_exact, fisher_exact
from scipy.stats.contingency import odds_ratio
from statsmodels.nonparametric.smoothers_lowess import lowess

# help functions used in trajactory projection


def obsm_projection(adata, fname, target_index, out_fname):
    # show a obsm column on phate projection
    df = pd.read_csv(fname, index_col = 0)
    df = df.reindex(target_index)
    df.index = adata.obs.index
    adata.obsm['tmp'] = df
    for i in range(adata.obsm['tmp'].shape[-1]):
        adata.obs['tmp'] = adata.obsm['tmp'].iloc[:, i]
        sc.external.pl.phate(adata, size=80, color = 'tmp', title = adata.obsm['tmp'].columns[i], save='%s_%s.pdf'%(out_fname, str(i))) # on phate 
        sc.pl.umap(adata, size=80, color = 'tmp', title = adata.obsm['tmp'].columns[i], save='%s_%s.pdf'%(out_fname, str(i))) #  on umap


def compute_obsm_trajactory(adata, fname, target_index, out_fname, f_column='all'):
    df = pd.read_csv(fname, index_col = 0)
    df = df.reindex(target_index) 
    df.index = adata.obs.index 
    adata.obsm['tmp'] = df

    # compute and plot trends
    if f_column == 'all':
        f_column = list(range(adata.obsm['tmp'].shape[-1])) # default is to use all possile columns
        tmp_trends = palantir.presults.compute_obsm_trends(adata, obsm_key="tmp", obsm_trend_key="tmp_trends",column_index=f_column)
        palantir.plot.plot_obsm_trends(tmp_trends)
        plt.savefig('figures/%s_%s.pdf'%(out_fname, f_column))
    elif f_column == 'each':
        for i in range(adata.obsm['tmp'].shape[-1]):
            tmp_trends = palantir.presults.compute_obsm_trends(adata, obsm_key="tmp", obsm_trend_key="tmp_trends_"+str(i),column_index=[i])
            palantir.plot.plot_obsm_trends(tmp_trends)
            plt.savefig('figures/%s_%s_%s.pdf'%(out_fname, f_column, str(i)))
    elif type(f_column) == list:
        tmp_trends = palantir.presults.compute_obsm_trends(adata, obsm_key="tmp", obsm_trend_key="tmp_trends",column_index=f_column)
        palantir.plot.plot_obsm_trends(tmp_trends)
        f_column = ''.join([str(x) for x in f_column]) # for output as a name
        plt.savefig('figures/%s_%s.pdf'%(out_fname, f_column))


def category_trajactory(df, out_fname):
    # for trend analysis for categorical data
    res = pd.DataFrame()
    cutoff = 0
    subdf = df[df.palantir_pseudotime >= cutoff * 0.1]
    exp = subdf.cluster.value_counts()
    f_exp = exp / sum(exp)
    obs_snca = pd.crosstab(subdf.cluster, subdf.SNCA).reindex(exp.index)
    obs_snca.columns = [str(x) for x in obs_snca.columns]
    f_obs_snca = obs_snca["True"] / sum(obs_snca["True"])
    obs_mptp = pd.crosstab(subdf.cluster, subdf.MPTP).reindex(exp.index)
    obs_mptp.columns = [str(x) for x in obs_mptp.columns]
    f_obs_mptp = obs_mptp["True"] / sum(obs_mptp["True"])
    
    fisher_res = []
    for i in obs_snca.index:
        remain = obs_snca.drop(i).sum()
        contigency_table = pd.concat( [obs_snca.loc[i], remain], axis = 1 ).reindex(['True', 'False'])
        fisher_res.append([cutoff, i, 'SNCA', odds_ratio(contigency_table).statistic, 
            fisher_exact(contigency_table, alternative='greater').pvalue,
            boschloo_exact(contigency_table, alternative='greater').pvalue, 
            barnard_exact(contigency_table, alternative='greater').pvalue])
            # contigency_table.to_numpy().flatten().tolist() + \
        if fisher_exact(contigency_table, alternative='greater').pvalue < 0.05:
            print(contigency_table)
            print(fisher_res[-1])
    for i in obs_mptp.index:
        remain = obs_mptp.drop(i).sum()
        contigency_table = pd.concat( [obs_mptp.loc[i], remain], axis = 1 ).reindex(['True', 'False'])
        fisher_res.append([cutoff, i, 'MPTP', odds_ratio(contigency_table).statistic, 
            fisher_exact(contigency_table, alternative='greater').pvalue,
            boschloo_exact(contigency_table, alternative='greater').pvalue, 
            barnard_exact(contigency_table, alternative='greater').pvalue])
            # contigency_table.to_numpy().flatten().tolist() + \
        if fisher_exact(contigency_table, alternative='greater').pvalue < 0.05:
            print(contigency_table)
            print(fisher_res[-1])
    res = pd.concat([res, pd.DataFrame(fisher_res, 
            columns=["cutoff", "paper_cluster", "branch", "odds_ratio", "fisher_p", "boschloo_p", "barnard_p"])], 
            axis=0)
        
    res.to_csv("figures/%s.csv"%(out_fname))


def read_in_pace(pace_list, i):
    fname = pace_list.path[i] + pace_list.filename[i]
    df = pd.read_csv(fname, index_col = 0, dtype='category')
    if pace_list.dataset[i] == "PPMI":
        df.index = ['PP-'+str(x) for x in df.index] # for PPMI only
    df.columns = ["cluster"] # 统一column name
    df.cluster = df.cluster.map(dict(zip(pace_list.columns[-3:], pace_list.iloc[i, -3:])))
    df = df.reindex(target_index) # cannot inpalce, matrix大小都有变化
    df.index = adata.obs.index # if added to adata, the index must be the same
    df = pd.concat([df, adata.obs[["participant_id", "palantir_pseudotime"]], adata.obsm["branch_masks"]], axis = 1).rename(
        columns=column_mapping)
    df.dropna(subset=['cluster'], inplace=True)
    return df