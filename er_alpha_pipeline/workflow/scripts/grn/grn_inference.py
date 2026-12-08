# -*- coding: utf-8 -*-
"""
Created on Mon Nov 30 01:10:55 2026

@author: Thiago Pedro-Leray
"""

from grenadine.Inference.inference import score_links, rank_GRN
from grenadine.Inference.regression_predictors import GENIE3

import pandas as pd


df_final = pd.read_csv(snakemake.input.df_final, index_col=0) #index_col =0 pour mettre les genes en indice
    
tfs_triees = list(pd.read_csv(snakemake.input.tfs_triees)["TF"])


# Inférence réseau avec GENIE3
scores = score_links(
    gene_expression_matrix=df_final,
    score_predictor=GENIE3,
    tf_list=tfs_triees,
    tg_list=df_final.index[:10], #TEST A ENLEVER AVANT DE RENDRE
    n_estimators=snakemake.params.n_estimators,
    n_jobs=snakemake.threads,
    random_state= snakemake.params.random_seed
)

ranking = rank_GRN(scores)

cibles_esr1 = ranking[ranking["TF"] == "ESR1"].head(20)
print(cibles_esr1)


ranking.to_csv(snakemake.output.ranking, index=False)