# Titre du projet

> Caractérisation des gènes régulés directements et indirectements par ER_alpha. Ugo Lessire, Adil Dekari, Thiago Pedro-Leray, Ledain Nael.

## Table des matières

1. [Introduction](#introduction)
2. [Bulk RNA-seq](#bulk-rna-seq)
3. [ChIP-seq](#chip-seq)
4. [GRN](#grn)
5. [Structure du dépôt](#structure-du-dépôt)
6. [Reproductibilité](#reproductibilité)

---

## Introduction

> À remplir.

### Contexte biologique

### Question de recherche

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
