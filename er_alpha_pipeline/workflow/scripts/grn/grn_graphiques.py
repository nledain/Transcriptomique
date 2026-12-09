# -*- coding: utf-8 -*-
"""
Created on Mon Nov 30 01:33:46 2026

@author: titi
"""

import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

def tracer_carte_esr1(
    ranking,
    tfs_presents,
    top_n_esr1=20,
    top_n_relais=3,
    fichier_sortie=snakemake.output.carte_regulation
):
    # 1. Liens niveau 1 : meilleures cibles d'ESR1
    liens_n1 = (
        ranking[ranking["TF"] == "ESR1"]
        .sort_values("score", ascending=False)
        .head(top_n_esr1)
    )

    # 2. Identifier les FT relais parmi ces cibles
    tfs_relais = [g for g in liens_n1["TG"] if g in tfs_presents]

    # 3. Liens niveau 2 : meilleures cibles de ces FT relais (cascades)
    liens_n2 = (
        ranking[ranking["TF"].isin(tfs_relais)]
        .sort_values("score", ascending=False)
        .groupby("TF")
        .head(top_n_relais)
    )

    # Fusion des deux niveaux
    tous_liens = (
        liens_n1
        if liens_n2.empty
        else pd.concat([liens_n1, liens_n2]).drop_duplicates(subset=["TF", "TG"])
    )

    # 4. Construction du graphe orienté
    G = nx.DiGraph()
    for _, row in tous_liens.iterrows():
        G.add_edge(row["TF"], row["TG"], weight=row["score"])

    # 5. Couleurs et tailles des nœuds
    couleurs_noeuds, tailles_noeuds = [], []
    for node in G.nodes():
        if node == "ESR1":
            couleurs_noeuds.append("#E63946")   # Rouge : ESR1
            tailles_noeuds.append(1800)
        elif node in tfs_relais:
            couleurs_noeuds.append("#457B9D")   # Bleu foncé : FT relais
            tailles_noeuds.append(1100)
        else:
            couleurs_noeuds.append("#A8DADC")   # Bleu clair : gène cible
            tailles_noeuds.append(700)

    # 6. Séparation des arêtes directes (partant d'ESR1) vs indirectes (partant d'un FT relais)
    aretes_directes = [(u, v) for u, v in G.edges() if u == "ESR1"]
    aretes_indirectes = [(u, v) for u, v in G.edges() if u != "ESR1"]

    scores_tous = [G[u][v]["weight"] for u, v in G.edges()]
    max_score = max(scores_tous) if scores_tous else 1

    epaisseurs_directes = [1 + 4 * (G[u][v]["weight"] / max_score) for u, v in aretes_directes]
    epaisseurs_indirectes = [1 + 4 * (G[u][v]["weight"] / max_score) for u, v in aretes_indirectes]

    # 7. Tracé du réseau
    plt.figure(figsize=(13, 10))
    pos = nx.spring_layout(G, k=0.85, seed=42)

    nx.draw_networkx_nodes(
        G, pos,
        node_color=couleurs_noeuds,
        node_size=tailles_noeuds,
        edgecolors="black",
        linewidths=1
    )

    # Arêtes directes à ESR1 (rouge, trait plein)
    nx.draw_networkx_edges(
        G, pos,
        edgelist=aretes_directes,
        width=epaisseurs_directes,
        edge_color="#E63946",
        alpha=0.85,
        arrows=True,
        arrowsize=16
    )

    # Arêtes indirectes via FT relais (bleu foncé, pointillés)
    nx.draw_networkx_edges(
        G, pos,
        edgelist=aretes_indirectes,
        width=epaisseurs_indirectes,
        edge_color="#457B9D",
        style="dashed",
        alpha=0.75,
        arrows=True,
        arrowsize=14
    )

    nx.draw_networkx_labels(G, pos, font_size=9, font_weight="bold")

    # 8. Légende complète (nœuds + arêtes)
    legende = [
        Patch(facecolor="#E63946", edgecolor="black", label="ESR1 (ERα)"),
        Patch(facecolor="#457B9D", edgecolor="black", label="FT relais"),
        Patch(facecolor="#A8DADC", edgecolor="black", label="Gène cible"),
        Line2D([0], [0], color="#E63946", lw=2.5, label="Lien niveau 1 (depuis ESR1)"),
        Line2D([0], [0], color="#457B9D", lw=2.5, ls="--", label="Lien niveau 2 (via FT relais)")
    ]
    plt.legend(handles=legende, loc="upper left", frameon=True, fontsize=10)

    plt.title(f"Sous-réseau de co-régulation centré sur ESR1 (Top {top_n_esr1} + FT relais)", fontsize=14)
    plt.axis("off")
    plt.tight_layout()
    plt.savefig(fichier_sortie, dpi=300)


    # Export avec colonne "type_lien" pour Cytoscape
    tous_liens["type_lien"] = tous_liens["TF"].apply(lambda tf: "direct_ESR1" if tf == "ESR1" else "indirect_relais")
    tous_liens.to_csv(snakemake.output.liens, index=False)
    print(f"FT relais détectés dans le top {top_n_esr1} : {tfs_relais}")


def tracer_courbe_scores_esr1(ranking,fichier_sortie, top_n=20, max_genes=None,):
    # 1. Filtrer les cibles d'ESR1 et trier du score le plus fort au plus faible
    esr1 = ranking[ranking["TF"] == "ESR1"].sort_values("score", ascending=False).reset_index(drop=True)
    
    # Optionnel : zoomer sur les X premiers gènes si la courbe est trop écrasée
    if max_genes is not None:
        esr1 = esr1.head(max_genes)
        
    rangs = range(1, len(esr1) + 1)

    # 2. Tracé de la courbe
    plt.figure(figsize=(10, 5))
    plt.plot(rangs, esr1["score"], color="#E63946", linewidth=2)
    
    # Ligne verticale pour visualiser la coupure du Top N
    plt.axvline(x=top_n, color="black", linestyle="--", label=f"Seuil Top {top_n}")
    
    plt.title("Décroissance des scores GENIE3 pour ESR1")
    plt.xlabel("Rang du gène cible")
    plt.ylabel("Score d'importance GENIE3")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(fichier_sortie, dpi=300)

    
    
# --- Appel ---
ranking = pd.read_csv(snakemake.input.ranking)
tfs_triees = list(pd.read_csv(snakemake.input.tfs_triees)["TF"])
tracer_carte_esr1(ranking, tfs_triees, top_n_esr1=20, top_n_relais=3)


# --- Appels ---
# Vue globale (tous les gènes)
tracer_courbe_scores_esr1(ranking,snakemake.output.courbe, top_n=20)

# Vue zoomée sur les 150 premiers gènes (souvent plus lisible pour voir la cassure)
tracer_courbe_scores_esr1(ranking,snakemake.output.zoom, top_n=20, max_genes=150)