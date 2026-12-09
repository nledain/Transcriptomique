import pandas as pd
from scipy.io import mmread
import matplotlib.pyplot as plt
import seaborn as sns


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


# Préprocessing 1.1 : visualisation des valeurs bruts

n_genes = (df > 0).sum(axis=0) #calcul le nombre de gènes exprimés dans chaque cellule
total_exp = df.sum(axis=0) #calcul l'expression totale dans chaque cellules (nombre totale de transcripts)

# calcul de la fraction de gènes mitochondriaux 
filtre_mt = df.filter(regex = "^MT-", axis=0)
pct_mt = (filtre_mt.sum() / total_exp * 100).fillna(0)

#on regroupe dans un df pour l'affichage
qc = pd.DataFrame({
    "n_genes": n_genes,
    "total_counts": total_exp,
    "pct_mt": pct_mt
})

# 2. Création des 3 violin plots côte à côte 
fig, axes = plt.subplots(1, 3, figsize=(14, 5))

sns.violinplot(y=qc["n_genes"], ax=axes[0], color="skyblue", inner="quartile")
axes[0].set_title("Nombre de gènes exprimés / cellule")
axes[0].set_ylabel("Nombre de gènes")

sns.violinplot(y=qc["total_counts"], ax=axes[1], color="lightgreen", inner="quartile")
axes[1].set_title("Nombre total d'UMI / cellule")
axes[1].set_ylabel("Total counts")

sns.violinplot(y=qc["pct_mt"], ax=axes[2], color="salmon", inner="quartile")
axes[2].set_title("% de gènes mitochondriaux")
axes[2].set_ylabel("% MT-")

plt.tight_layout()
plt.savefig(snakemake.output.grn_qc_plot, dpi=300) 
