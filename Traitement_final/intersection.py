#%%
import pandas as pd, re, gzip
#%%
nom = {}
with gzip.open("gencode.v50.annotation.gtf.gz", "rt") as f:
    for l in f:
        if l.startswith("#"): continue
        c = l.split("\t")
        if c[2] == "gene":
            gid = re.search(r'gene_id "([^"]+)"', c[8]).group(1).split(".")[0]
            m = re.search(r'gene_name "([^"]+)"', c[8])
            if m: nom[gid] = m.group(1)


cols = ["peak_chr", "peak_start", "peak_end", "peak", "peak_score", "peak_strand",
        "fold_enrichment", "neglog10_pvalue", "neglog10_qvalue", "summit_offset",
        "gene_chr", "gene_start", "gene_end", "gene_name", "gene_score",
        "gene_strand", "distance_to_gene"]
peaks = pd.read_csv("Chip_result/peaks_nearest_gene.tsv", sep="\t", header=None, names=cols)

peaks["gene_name"] = [nom.get(g, g) for g in peaks["gene_name"]]

for t in ["2h", "6h", "24h"]:
    de = pd.read_csv(f"Bulk_result/OHT_{t}_vs_Vehicle.csv", index_col=0)
    ids = de.index.str.split(".").str[0]
    de["gene_name"] = [nom.get(i, i) for i in ids]
    inter = de.reset_index(names="gene_id").merge(peaks, on="gene_name", how="inner")
    inter.to_csv(f"intersect/{t}_intersection.csv", index=False)
    print(t, inter["gene_name"].nunique(), "gènes,", len(inter), "lignes (gène x pic)")

#%%

LFC_MIN  = 1       
PADJ_MAX = 0.05
DIST_MAX = 10000


tous = pd.read_csv("Chip_result/peaks_nearest_gene.tsv", sep="\t", header=None)
SCORE_MIN = tous[4].sort_values(ascending=False).iloc[2499]
print("Score minimal des 2500 meilleurs pics :", SCORE_MIN)

for t in ["2h", "6h", "24h"]:
    d = pd.read_csv(f"intersect/{t}_intersection.csv")
    f = d[(d["padj"] < PADJ_MAX)
          & (d["log2FoldChange"].abs() >= LFC_MIN)
          & (d["peak_score"] >= SCORE_MIN)
          & (d["distance_to_gene"] <= DIST_MAX)].copy()
    f["sens"] = f["log2FoldChange"].map(lambda x: "up" if x > 0 else "down")
    f = f.sort_values(["padj", "distance_to_gene"])
    f.to_csv(f"intersect/{t}_intersection_filtree.csv", index=False)
    g = f.drop_duplicates("gene_name")
    print(t, "| avant:", d["gene_name"].nunique(), "gènes | après:", len(g),
          "| up:", (g.sens == "up").sum(), "| down:", (g.sens == "down").sum())

# %%
