import csv
import os
#Script de la creation de la matrice de comptages
with open(snakemake.input.counts, "r") as f:
	#Ignore les lignes de commentaires, la premiere avec les annotations des colonnes notamment
	lines=[line for line in f if not line.startswith("#")]

#vu que le tableau qui sort est un tsv
reader=csv.DictReader(lines, delimiter="\t")

#Recuperation des colonnes du feature_counts
columns=reader.fieldnames

#On ne prends que les colonnes qui donnent les nombres de reads par gene, pas les premiere d'annotations
count_colonnes=columns[6:]

#on remplace le nom de la colonne par le nom du fichier total
sample_names=[os.path.basename(col).replace(".sorted.bam","") for col in count_colonnes]


#la matrice
with open(snakemake.output.matrice, "w", newline="") as f:
	#on ecrit en tsv dans f
	writer=csv.writer(f, delimiter="\t")
	#fait la ligne d'en-tete, 1:id des genes, 2:+:noms des samples
	writer.writerow(["Geneid"]+sample_names)
	#pour chaque gene annote, row est un dict {colonne:valeur}
	for row in reader:
		#counts est une ligne qui compte les nb de reads par fichiers bam (nb colonnes)
		counts=[row[col] for col in count_colonnes]
		#ecris  dans la  matrice l'id du gene puis ses valeurs de comptages
		#on recup l'id du gene par rapport au tableau de base
		writer.writerow([row["Geneid"]]+counts)
