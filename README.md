>Ce projet d'analyses de données de Transcriptomiques fait partit d'un projet scolaire centré sur le traitement au tamoxifène utilisé lors de cancer du sein. C'est une pipeline Snakemake pas tout à fait fonctionnelle, elle témoigne des avancées plus ou moins grandes qui ont été faites avec le groupe lors de ce projet.

# Caractérisation de biomarqueurs oncologiques pour les cancers du sein ER+.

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

> La méthode consiste à étudier la quantification de différence d'expressions des gènes sous une condition particulière, ici l'effet du tamoxifen. On regarde cette différence d'expression dans le cas d'un tissu complet, sans regarder les différentes inter-cellulaires. Pour ce faire, l'adn du tissu à été lysé, pour libérer les ARN circulants, qui ont été isolés, puis enrichi et fragmentés. On effectue alors une transcriptase inverse sur ces fragment d'ARN, en les marquant avec des adaptateurs, et lorsqu'ils sont prêt, ils sont amplifiés par PCR. Enfin ils sont séquencés, et vient alors l'analyse des données que nous avons effectué.

### Données
(exemple raccourci, voir samples_rnaseq.tsv pour le tableau complet)
|Echantillons|Fichier FASTQ (concatené)|Condition|
|-|-|-|
|SRR6163826|single_SRR6163826.fastq.gz|controle|
|SRR6163869|single_SRR6163869.fastq.gz|tamoxifen_6h|

### Méthode
|Etape|Outil|
|-|-|
|Contrôle qualité|fastqc/multiqc|
|Trimming|fastp|
|Alignement/Indexation|Hisat2|
|Statistiques alignement|Samtools|
|Quantification|FeatureCounts|
|Analyse statistique|DESeq2|


### Limites

>Les données sont de grandes qualitées, l'alignement présente des statistiques suffisantes (98% de reads mappés), et la présence de 6 réplicat par condition permet une analyse statistique précise. Mais lors de l'annotation, nous n'avons eu qu'environ 60% de reads assignés, dû à une grosse partie de multi-mapping, ce qui évite un biais mais baisse la quantité de résultat qui peuvent continuer l'analyse.
---

## ChIP-seq

> La méthode consiste à fixer les interactions ADN-Protéine, à lyser l'ADN, à immunoprécipiter l'ADN-Protéine avec un anticorps spécifique à nôtre protéine d’intérêt. Nous pouvons alors séquencer l'ADN ainsi précipiter et l'aligner sur une séquence de référence pour connaitre des sites de fixations de la protéine d’intérêt. La technique utilise un contrôle appelé INPUT permettant de soustraire le bruit biologique et de la technique elle même.

### Données

| Échantillon | Fichier FASTQ | Contrôle (input) |
|---|---|---|
| GSM3184881 | INPUT_Chip.fastq | - |
| GSM3184878 | Tam_Chip.fastq | INPUT_Chip.fastq |

### Méthode

| Étape | Outil |
|---|---|
| Contrôle qualité | fastqc |
| Trimming | fastp |
| Alignement | bowtie2 |
| Filtrage | samtools |
| Appel de pics | macs3 |
| Blacklist | bedtools |
| Annotation | nearest_gene |

### Limites

>Le jeu de données ne présente pas de replicats, ainsi il est impossible de donner une réponse statistique précise ou de comparer les pics entre les différentes conditions. L'analyse permet néanmoins d'avoir une ébauche de liste de gènes affectés par ER_alpha sous tamoxifène à confirmer via une étude statistique rigoureuse.

---

## GRN

> La méthode consiste à étudier les interactions entre facteurs de transcription et gènes.un inférence statistiques est alors réalisé afin de prédire ces interactions.Ici, linférence est réalisé avec des données d'expression single-cell par la méthode GENIE3.

### Objectif
L'objectif est de fournir une première approche stochastique afin de proposer des gènes candidats régulés par  dans un contexte de cellules exposé à E2.
### Données d'entrée
Le jeu de données est au format 10X Genomics.
|reference|fichiers|Condition|
|-|-|-|
|GSM6031243|GSM6031243_matrix.mtx.gz|E2 10nM|
|GSM6031243|GSM6031243_features.tsv.gz|E2 10nM|
|GSM6031243|GSM6031243_barcodes.tsv.gz|E2 10nM|
|AnimalTFDB4|Homo_sapiens_TF.txt||
### Méthode
|Etape|Détail|
|-|-|
|plot|Violin plots (gènes par cellules, UMI par cellules, pourcentage mitochondrial)|
|Preprocessing|Filtrage et normalisation du dataframe|
|Inférence|Genie3 (forêts aléatoire) via Grenadine|
|graphiques de résultats|carte de régulation de gènes candidatats et histogramme de scores des gènes pour ESR1|

### Limites
concernant le jeu de données: 
-Le jeu de contient qu'un seul réplicat.
-Pas de test avec une réponse au tamoxifène.
concernant la méthode d'inférence:
-Montre un score de co-expression et non une régulation avérée.
-Ne permet pas de donner le type de régulation (activation ou répression).
-Ne donne aucune information sur les motifs de régulation.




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


