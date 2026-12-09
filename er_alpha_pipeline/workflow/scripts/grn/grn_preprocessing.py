# -*- coding: utf-8 -*-
"""
Created on Mon Nov 30 01:09:07 2026

@author: Thiago Pedro-Leray
"""

# Librairies
import pandas as pd
from scipy.io import mmread
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as scp
import anndata as ad

#questionner l'utilité d'un z-score (voir avec les gars )

from grenadine.Preprocessing.rnaseq_normalization import log


# Importation des données et création d'un dataframe propre

c_matrice = snakemake.input.matrice
c_features = snakemake.input.features
c_barcodes = snakemake.input.barcodes

matrice = mmread(c_matrice).toarray() #matrice est un scipy.sparse._coo.coo_matrix d'où le fait de transformer en array numpy
features = pd.read_csv(c_features, sep="\t", header=None)
barcodes = pd.read_csv(c_barcodes, sep="\t", header=None)

df = pd.DataFrame(
    matrice,
    index=features[1].values,  
    columns=barcodes[0].values 
)

n_genes = (df > 0).sum(axis=0) #calcul le nombre de gènes exprimés dans chaque cellule
total_exp = df.sum(axis=0) #calcul l'expression totale dans chaque cellules (nombre totale de transcripts)

# calcul de la fraction de gènes mitochondriaux 
filtre_mt = df.filter(regex = "^MT-", axis=0)
pct_mt = (filtre_mt.sum() / total_exp * 100).fillna(0)

#Préprocessing 1.2 : filtrage des données ATTENTION : DONNEES EMPIRIQUE A ADAPTER POUR CHAQUE DATAFRAME

#donnees empiriques
min_genes=snakemake.params.min_genes
max_genes=snakemake.params.max_genes
min_exp=snakemake.params.min_exp
max_exp=snakemake.params.max_exp
max_pct_mt=snakemake.params.max_pct_mt
min_cellules_par_gene=snakemake.params.min_cells_par_gene

filtre_gene = (n_genes >= min_genes) & (n_genes <= max_genes) #filtre les cellules exprimant peu ou trop de gènes 
filtre_exp = (total_exp >= min_exp) & (total_exp <= max_exp) #filtre les cellules possedant peu ou trop de transcripts (UMI)
filtre_mito = pct_mt < max_pct_mt   #filtre les ceulles exprimant trop d'ARN mitochondrial 

df_filtre = df.loc[:, filtre_gene & filtre_exp & filtre_mito]

genes_conserves = (df_filtre > 0).sum(axis=1) >= min_cellules_par_gene
df_filtre = df_filtre.loc[genes_conserves, :]

#print de test 
print(f"Avant filtrage : {df.shape[1]} cellules et {df.shape[0]} gènes")
print(f"Après filtrage : {df_filtre.shape[1]} cellules et {df_filtre.shape[0]} gènes")
print("Presence de ESR1", "ESR1" in df_filtre.index)

n_genes_post = (df_filtre > 0).sum(axis=0)
total_exp_post = df_filtre.sum(axis=0)
filtre_mt_post = df_filtre.filter(regex = "^MT-", axis=0)
pct_mt_post = (filtre_mt_post.sum() / total_exp_post * 100).fillna(0)

# 5. Tracé des violin plots après filtrage
fig, axes = plt.subplots(1, 3, figsize=(14, 5))
fig.suptitle("Contrôle qualité après filtrage (GSM6031243)", fontsize=14)

sns.violinplot(y=n_genes_post, ax=axes[0], color="skyblue", inner="quartile")
axes[0].set_title("Nombre de gènes exprimés / cellule")
axes[0].set_ylabel("Nombre de gènes")

sns.violinplot(y=total_exp_post, ax=axes[1], color="lightgreen", inner="quartile")
axes[1].set_title("Nombre total d'UMI / cellule")
axes[1].set_ylabel("Total counts")

sns.violinplot(y=pct_mt_post, ax=axes[2], color="salmon", inner="quartile")
axes[2].set_title("% de gènes mitochondriaux")
axes[2].set_ylabel("% MT-")

plt.tight_layout()
plt.savefig(snakemake.output.grn_qc_plot_post, dpi=300)


# Normalisation et filtrage selon capacité de calcul

df_filtre_T = ad.AnnData(df_filtre.T) #la fonction de normalisation attends un objet AnnData au format cellules:genes
df_filtre_T.var_names_make_unique()
scp.pp.normalize_total(df_filtre_T)

df_norm_scp = df_filtre_T.to_df().T

df_norm = log(df_norm_scp, base=2, pseudocount=1)

n_top_genes = snakemake.params.n_top_genes
tfs_df = pd.read_csv(snakemake.input.tfs, sep="\t")
tfs_list = list(tfs_df["Symbol"])

variances = df_norm.var(axis=1) #variance de chaque gènes

variances_triees = variances.sort_values(ascending=False)

genes_variables = list(variances_triees.index[:n_top_genes])

tfs_triees = [tf for tf in tfs_list if tf in df_norm.index]

df_final = df_norm.loc[list(set(genes_variables).union(set(tfs_triees)))] #on reunit les deux car certains TF important peuvent ne pas a voir de variance grande entre chaque cellules

#sauvegarde des fichiers :
df_final.to_csv(snakemake.output.df_final)

# Sauvegarde de la liste des FT dans un CSV à 1 colonne
pd.DataFrame({"TF": tfs_triees}).to_csv(snakemake.output.tfs_triees, index=False)
