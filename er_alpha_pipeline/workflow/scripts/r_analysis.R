library(DESeq2)
library(ggplot2)

#les donnees
count=snakemake@input[["matrice"]]
sample=snakemake@input[["samples"]]

#charge en dataframe la matrice
#premiere ligne : noms des colonnes
#premiere colonne: noms des lignes
#tsv donc separateur tab
#check.names=FALSE, securite pour eviter la normalisation des noms
matrice_comptage=read.table(count,header=TRUE,row.names=1, sep="\t", check.names=FALSE)
#pas besoin de virer certaines colonnes, on a deja nettoye la matrice

sample_table=read.table(sample, header=TRUE, sep="\t")

#on met dans le meme ordre les colonnes du tsv avec la matrice
sample_table=sample_table[match(colnames(matrice_comptage), sample_table$sample_id

#definit le noms des lignes du tsv
rownames(sample_table)=sample_table$sample_id

#on passe en vrai matrice le tableau (matrice) de comptage
matrice_comptage=as.matrix(matrice_comptage)

#definition des experiences
#on doit faire une seule colonne qui regroupe l'info tamoxifen ou pas et l'heure 
sample_table$group=ifelse(sample_table$condition=="vehicule","vehicule", paste0(sample_table$condition, "_", sample_table$time_h, "h"))

#on definit les groupes experimentaux:
#group en facteurs
sample_table$group=factor(sample_table$group)

#definir la ref
sample_table$group=relevel(sample_table$group,ref="vehicule")

#recup les autres groupes
group_levels=levels(sample_table$group)

#objet DESeq2

dds=DESeqDataSetFromMatrix(countData=matrice_comptage,colData=sample_table,design=~group)


#on filtre les genes avec plus de 10 reads (voir TP)
keep=rowSums(counts(dds)>10)>0

dds_filtered=dds[keep,]

#analyse diff
dds=DESeq(dds_filtered)

#on definit le groupe controle en l'isolant des autres
conditions_groups=setdiff(group_levels, "vehicule")


#Fonction pour generer un volcano_plot qui aide a visualiser
#Faites par une IA, adapte au code:
volcano_plot <- function(res, group_name) {

    # Convertir les resultats en dataframe
    data <- as.data.frame(res)

    # Ajouter une colonne pour classifier les genes
    data$expression <- "Non significatif"

    data$expression[
        !is.na(data$padj) &
        data$padj < 0.05 &
        data$log2FoldChange > 0
    ] <- "Surexprime"

    data$expression[
        !is.na(data$padj) &
        data$padj < 0.05 &
        data$log2FoldChange < 0
    ] <- "Sous-exprime"

    # Creer le graphique
    p <- ggplot(data, aes(
        x = log2FoldChange,
        y = -log10(padj),
        color = expression
    )) +
        geom_point(alpha = 0.6, size = 1) +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
        geom_vline(xintercept = 0, linetype = "dashed") +
        labs(
            title = paste("Volcano plot :", group_name, "vs vehicule"),
            x = "log2 Fold Change",
            y = "-log10 adjusted p-value",
            color = "Expression"
        ) +
        theme_classic()

    # Exporter le graphique
	#chemin adapte au projet ici
    ggsave(
        filename = paste0(
            "results/rnaseq/deseq2/volcano_",
            group_name,
            ".png"
        ),
        plot = p,
        width = 8,
        height = 6
    )
}


#comparaison des conditions au controle
for (test in conditions_groups) {
	ctrl="vehicule"
	res=results(dds_filtered,contrast=c("group",test,ctrl),alpha=0,05)
	
	#volcano_plot des resultats
	volcano_plot(res,test)
	#trie des genes par pvalue adj
	res=res[order(res$padj),]
	
	#on envoie la liste de gene en csv
	write.csv(as.data.frame(res), file=paste0("results/rnaseq/deseq2/", test, "_vs_",ctrl,".csv"))
	}
