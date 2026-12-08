# Caractérisation de biomarqueurs oncologiques pour les caners du sein ER+.

> Groupe 6 : Ugo Lessire, Adil Dekari, Thiago Pedro-Leray, Ledain Nael.

## Table des matières : 

1. [Introduction](#introduction)
2. [Bulk RNA-seq](#bulk-rna-seq)
3. [ChIP-seq](#chip-seq)
4. [GRN](#grn)
5. [Structure du dépôt](#structure-du-dépôt)
6. [Reproductibilité](#reproductibilité)

---

## Introduction et contexte biologique : 

> La protéine ER_alpha est un facteur de transcription sensible aux oestrogènes. Il est notamment reconnu comme moteur des cancers luminaux (sensibles aux oestrogènes) et ce type de cancer est majoritairement traité au tamoxifène qui est connu pour bloquer l'activité transcriptionnelle de ER_alpha. Durant toute l'analyse nous considérerons qu'un gène est régulé directement par ER_alpha si son expression varie en faisant varier ER_alpha et si ER_alpha se lie physiquement proche de ce gène.

### Question de recherche

> Quels gènes sont des cibles directs ou indirects de ER_alpha parmi les gènes dont l'expression changent sous tamoxifène ?
### Données utilisées

| Jeu de données | Type | Accession | Conditions | Réplicats |
|---|---|---|---|---|
| GSE104872 | Bulk RNAseq | Illumina HiSeq 4000, single-end 50 pb | OHT 100 nM à 2 h, 6 h et 24 h ; véhicule (éthanol) 24 h | 6 |
| GSE115607 | Chip RNAseq | Illumina's NextSeq 500, single-end, 75 pb | OHT 100nm à 45 minutes | 1 |
||||||
### Vue d'ensemble de l'analyse

---

## Bulk RNA-seq

> À remplir.

### Données

### Méthode

### Limites

---

## ChIP-seq

> La méthode consiste à fixer les interactions ADN-Protéine, à lyser l'ADN, à immunoprécipiter l'ADN-Protéine avec un anticorps spécifique à nôtre protéine d’intérêt. Nous pouvons alors séquencer l'ADN ainsi précipiter et l'aligner sur une séquence de référence pour connaitre des sites de fixations de la protéine d’intérêt. La technique un contrôle appelé INPUT permettant de soustraire le bruit biologique et de la technique elle même.

### Données

| Échantillon | Fichier FASTQ | Contrôle (input) |
|---|---|---|
| GSM3184881 | INPUT_Chip.fastq | - |
| GSM3184878 | Tam_Chip.fastq | INPUT_Chip.fastq |

### Méthode

| Étape | Outil | Version |
|---|---|---|---|
| Contrôle qualité | fastqc | | |
| Trimming | fastp | | |
| Alignement | bowtie2 | | |
| Filtrage | samtools | | |
| Appel de pics | macs3 | | |
| Blacklist | bedtools | | |
| Annotation | nearest_gene | | |

### Limites

>Le jeu de données ne présente pas de replicats, ainsi il est impossible de donner une réponse statistique précise ou de comparer les pics entre les différentes conditions. L'analyse permet néanmoins d'avoir une ébauche de liste de gènes affectés par ER_alpha sous tamoxifène à confirmer via une étude statistique rigoureuse.

---

## GRN

> À remplir.

### Objectif

### Données d'entrée

### Méthode

### Limites

---

## Structure du snakemake

```
.
├── config/      # paramètres (config.yaml) et tables d'échantillons(sample.tsv)
├── data/        # FASTQ
├── logs/        # journaux des règles
├── resources/   # génome, index, annotation, blacklist
├── results/     # sorties du pipeline
├── scripts/     # scripts d'analyse
└── workflow/    # Snakefile, règles et environnements
```
