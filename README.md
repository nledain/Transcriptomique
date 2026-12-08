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

> La protéine ER_alpha est un facteur de transcription sensible aux oestrogènes. Il est notamment reconnu comme moteur des cancers luminaux (sensibles aux oestrogènes)et ce type de cancer est majoritairement traité au tamoxifène qui bloque l'activité transcriptionnelle de ER_alpha.

### Question de recherche

> Quels gènes sont des cibles directs ou indirects de ER_alpha parmi les gènes dont l'expression changent sous tamoxifène ?
### Données utilisées

| Jeu de données | Type | Accession | Conditions | Réplicats |
|---|---|---|---|---|
| | | | | |

### Vue d'ensemble de l'analyse

---

## Bulk RNA-seq

> À remplir.

### Données

### Méthode

### Résultats

### Limites

---

## ChIP-seq

> À remplir.

### Données

| Échantillon | Fichier FASTQ | Contrôle (input) |
|---|---|---|
| | | |

### Méthode

| Étape | Outil | Version | Paramètres |
|---|---|---|---|
| Contrôle qualité | | | |
| Trimming | | | |
| Alignement | | | |
| Filtrage | | | |
| Appel de pics | | | |
| Blacklist | | | |
| Annotation | | | |

### Contrôles qualité

| Mesure | E2 | Input |
|---|---|---|
| Reads alignés | | |
| FRiP (%) | | |

### Résultats

### Limites

---

## GRN

> À remplir.

### Objectif

### Données d'entrée

### Méthode

### Résultats

### Limites

---

## Structure du dépôt

```
.
├── config/      # paramètres et tables d'échantillons
├── data/        # FASTQ (non versionnés)
├── logs/        # journaux des règles
├── resources/   # génome, index, annotation, blacklist
├── results/     # sorties du pipeline
├── scripts/     # scripts d'analyse
└── workflow/    # Snakefile, règles et environnements
```

## Reproductibilité

```bash
conda activate snakemake
snakemake -n -p
snakemake -j 8 --use-conda
```
