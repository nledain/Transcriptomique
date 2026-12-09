import csv
import math
import os

#Script Python pour effectuer un trie des genes a partir de
#leurs valeurs de log2FoldChange, fait par IA car repetitif
#et pas de choix biologique ou d'architecture, simple trie par seuil


# Recuperer le seuil defini dans config.yaml
threshold = float(snakemake.params.seuil)

# Convertir le facteur de variation en seuil log2
log2_threshold = math.log2(threshold)

# Lire le fichier CSV produit par DESeq2
with open(snakemake.input[0], "r", newline="") as file:
    reader = csv.DictReader(file)
    columns = reader.fieldnames

    # Verifier que la colonne log2FoldChange existe
    if "log2FoldChange" not in columns:
        raise ValueError("Colonne log2FoldChange absente du fichier.")

    # Conserver uniquement les genes depassant le seuil
    filtered_rows = []

    for row in reader:

        value = row["log2FoldChange"]

        # Ignorer les valeurs manquantes
        if value == "" or value == "NA":
            continue

        log2fc = float(value)

        if abs(log2fc) >= log2_threshold:
            filtered_rows.append(row)


# Creer le repertoire de sortie
os.makedirs(os.path.dirname(snakemake.output[0]), exist_ok=True)

# Exporter les resultats filtres
with open(snakemake.output[0], "w", newline="") as file:
    writer = csv.DictWriter(file, fieldnames=columns)

    writer.writeheader()
    writer.writerows(filtered_rows)
