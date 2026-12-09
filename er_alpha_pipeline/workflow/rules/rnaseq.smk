import csv


#Lecture du tableau des echantillons en dico python
with open(config["rnaseq"]["samples"], newline="") as file:
    rnaseq_SAMPLES = {
       row["sample_id"]: row
        for row in csv.DictReader(file, delimiter="\t")}

#identifie les groupes experimentaux par snakemake pour DESeq2 plus loin
groupes={
    "vehicule" if sample["condition"] == "vehicule"
    else f'{sample["condition"]}_{sample["time_h"]}h'
    for sample in rnaseq_SAMPLES.values()}
#On sort le controle des comparaisons
groupes_exp=sorted(groupes - {"vehicule"})


def get_fastqs(wildcards):
    sample = rnaseq_SAMPLES[wildcards.sample]
    if sample["lane1"] and sample["lane2"]:
        return [
            config["fastq_dir"]+"/"+sample["lane1"],
            config["fastq_dir"]+"/"+sample["lane2"]
        ]
    elif sample["lane1"]:
        return [config["fastq_dir"] + "/" + sample["lane1"]]
    elif sample["lane2"]:
        return [config["fastq_dir"] + "/" + sample["lane2"]]

#la regle fait la concatenation si 2 lanes sont renseigne pour un meme echantillon, sinon il prends la seule lane
#dispo, comme ca, si le prochain jeu de donnees n'a qu'une seule lane (pas illumina par exemple), ca pose pas prb 

rule concatenate_lanes:
    input:
        get_fastqs
    output:
        "results/rnaseq/concatenate/single_{sample}.fastq.gz"
    log:
        "logs/rnaseq/concatenate/single_{sample}.log"
    threads: 1
    shell:
        """
        cat {input} > {output}  2> {log};
        """

rule rnaseq_fastqc:
        input:
                "results/rnaseq/concatenate/single_{sample}.fastq.gz"
        output:
                html="results/rnaseq/fastqc/{sample}_fastqc.html",
                zip="results/rnaseq/fastqc/{sample}_fastqc.zip"
        log:
                "logs/rnaseq/fastqc/{sample}_fastqc.log"
        params:
                chemin="results/rnaseq/fastqc/chemin_{sample}"
        threads: 2
        conda:
                "../envs/rnaseq.yaml"
        shell:
                """
        rm -rf {params.chemin}
        mkdir -p {params.chemin}
        fastqc -t {threads} --outdir {params.chemin} {input} > {log} 2>&1
        mv {params.chemin}/*_fastqc.html {output.html}
        mv {params.chemin}/*_fastqc.zip {output.zip}
        rmdir {params.chemin}
        """

#rule fastqc et multiqc reprisent et adapte a partir du fichier chipseq.smk, voir fonctionnement avec ugo

rule rnaseq_multiqc:
    input:
        expand("results/rnaseq/fastqc/{sample}_fastqc.zip", sample=rnaseq_SAMPLES.keys())
    output:
        html="results/rnaseq/multiqc/multiqc_rnaseq_fastqc.html"
    log:
        "logs/rnaseq/multiqc/multiqc_rnaseq.log"
    params:
        chemin="results/rnaseq/multiqc/"
    conda:
        "../envs/rnaseq.yaml"
    threads: 1
    shell:
        """
        multiqc -f --no-data-dir -o {params.chemin} -n multiqc_rnaseq.html {input} > {log} 2>&1
        """

#fait un trimming selon le choix de l'utilisateur (dans config.yaml), apres analyse du multiqc
def get_liste_trimmed(wildcards):
    sample = rnaseq_SAMPLES[wildcards.sample]
    if config["rnaseq"]["trimming"]["enabled"]=="true":
        if  not config["rnaseq"]["trimming"]["samples"]:
            return True
        elif sample["sample_id"] in config["rnaseq"]["trimming"]["samples"]:
            return True
        else:
            return False
    else:
        return False
        
rule rnaseq_trimming:
    input:
        "results/rnaseq/concatenate/single_{sample}.fastq.gz"
    output:
        "results/rnaseq/trimming/{sample}_trim.fastq.gz"
    log:
        "logs/rnaseq/trimming/{sample}_trim.log"
    params:
        trimming=get_liste_trimmed,
    threads: 4
    conda:
        "../envs/rnaseq.yaml"
    shell:
        """
        #explications des parametres:
        #
        #
        #15: score phred minimal de chaque base
        #40: Sort un read si 40% de ses bases ont un score insufisant (score decide precedement)
        #36: Sort les reads de longueur <36
        #les parametres sont des valeurs par defaults
        if [ "{params.trimming}" == "True" ]; then
            fastp --in1 {input} --out1 {output} --thread {threads}  --detect_adapter_for_se --qualified_quality_phred 15 --unqualified_percent_limit 40 --length_required 36 > {log} 2>&1
                else
                        cp {input} {output} > {log} 2>&1
        fi
        """


rule index_hisat2:
    input:
        fasta=config["rnaseq"]["genome_fasta"]
    output:
        #l'index est stocke en 8 fichiers pas un seul, d'ou l'output bizarre
        expand(config["rnaseq"]["prefixe_index_hisat2"]+".{i}.ht2", i=range(1,9))
    log:
        "logs/rnaseq/hisat2/index.log"
    params:
        chemin=config["rnaseq"]["prefixe_index_hisat2"]
    conda:
        "../envs/rnaseq.yaml"
    threads: 8
    shell:
        """
        hisat2-build -p {threads} {input.fasta} {params.chemin} > {log} 2>&1
        """

#fais l'alignement, le trie et l'indexation des bam
rule hist2_align:
    input:
        fastq="results/rnaseq/trimming/{sample}_trim.fastq.gz",
        index=expand(config["rnaseq"]["prefixe_index_hisat2"]+".{i}.ht2", i=range(1,9))
    output:
        bam="results/rnaseq/hisat2/{sample}.sorted.bam",
        bai="results/rnaseq/hisat2/{sample}.sorted.bam.bai"
    log:
        "logs/rnaseq/hisat2/{sample}.log"
    params: 
        index_prefix=config["rnaseq"]["prefixe_index_hisat2"]
    threads: 4
    conda:
        "../envs/rnaseq.yaml"
    shell:
        """
        #cree les dossiers parents si pas deja fait
        mkdir -p $(dirname {output.bam}) $(dirname {log})
        
        #faut que hisat2 ET samtools sort marchent sinon la rule
        #marche pas
        set -o pipefail

        #alignement hisat2+ tri samtools:
                #-U: vu qu'on est en unpaired (si on a le temps, deviendra un parametre modifiable pour gerer des donnes paired)
                #2> {log}: pour envoyer que les logs dans {log} et les fichiers de sortie peuvent etre envoye dans la suite de la commande
                # |: envoie les resultats de l'alignement pour le tri, pas de fichier intermediaire (pas le choix vu taille et quantite de fichiers)
                #- (a la fin de samtools): pour qu'il prenne en entree la sortie de la commande juste avant
                #le tri samtools est par position genomique
        hisat2 -p {threads} -x {params.index_prefix} -U {input.fastq} 2> {log} \
        | samtools sort -o {output.bam} -
        
        #indexation des alignements dans le bam
        #le arobase c'est le marqueur de samtools pour les threads
        samtools index -@ {threads} {output.bam} {output.bai}
        """

#donne des stats detailles sur l'alignement de chaque fichier, a regarder de facon individuelle si le multiqc va pas bien
rule stats_alignement:
    input:
        bam="results/rnaseq/hisat2/{sample}.sorted.bam",
        bai="results/rnaseq/hisat2/{sample}.sorted.bam.bai"
    output:
        flagstat="results/rnaseq/stat_alignement/{sample}.flagstat.txt",
        stats="results/rnaseq/stat_alignement/{sample}.stats.txt",
        idxstats="results/rnaseq/stat_alignement/{sample}.idxstats.txt"
    log:
        "logs/rnaseq/stat_alignement/{sample}.log"
    conda:
        "../envs/rnaseq.yaml"
    threads: 2
    shell:
        """
        #creer le dossier s'il existe pas deja
        mkdir -p $(dirname {output.flagstat}) $(dirname {log})
        
        #stat generales sur l'alignement (rapide)
        samtools flagstat -@ {threads} {input.bam} > {output.flagstat} 2> {log}
        
        #metriques detaille, utile utile pour le multiqc
        # le 2>> {log} c'est pour que les log soient ajoute au meme fichier, pas en faire 15 pour rien
        samtools stats -@ {threads} {input.bam} > {output.stats} 2>> {log}
    
        #Regarde la repartition chromosomique: nb_read par chromosome (voir si y'a pas de prb)
        samtools idxstats {input.bam} > {output.idxstats} 2>> {log}
        """



rule multiqc_alignement:
    input:
        flagstats=expand("results/rnaseq/stat_alignement/{sample}.flagstat.txt", sample=rnaseq_SAMPLES.keys()),
        stats=expand("results/rnaseq/stat_alignement/{sample}.stats.txt", sample=rnaseq_SAMPLES.keys()),
        idxstats=expand("results/rnaseq/stat_alignement/{sample}.idxstats.txt", sample=rnaseq_SAMPLES.keys()),
        hisat2=expand("logs/rnaseq/hisat2/{sample}.log", sample=rnaseq_SAMPLES.keys())
        
    output:
        html="results/rnaseq/multiqc/multiqc_alignement.html"
    params:
        chemin="results/rnaseq/stat_alignement/"
    log:
        "logs/rnaseq/stat_alignement/multiqc_alignement.log"
    conda:
        "../envs/rnaseq.yaml"
    threads: 1
    shell:
        """
        mkdir -p $(dirname {output.html}) $(dirname {log})
        
        #-f pour forceer la reecriture si y'a deja un html au meme nom, utile si on refait l'alignement parcque ca va pas et qu'on refait un multiqc, faut qu'il ai le meme nom
        #--no-data empeche la creation de dossier parasites dont on aurait pas besoin
        multiqc -f --no-data-dir -o {params.chemin} -n multiqc_alignement.html {input.flagstats} {input.stats} {input.idxstats} {input.hisat2} > {log} 2>&1
        """


rule quantification:
    input:
        bams=expand("results/rnaseq/hisat2/{sample}.sorted.bam", sample=rnaseq_SAMPLES.keys()),
        gtf=config["rnaseq"]["gtf"]
    output:
        counts="results/rnaseq/counts/gene_counts.txt",
        summary="results/rnaseq/counts/gene_counts.txt.summary"
    log:
        "logs/rnaseq/counts/featurecounts.log"
    conda:
        "../envs/rnaseq.yaml"
    params:
        strandedness=config["rnaseq"]["strandedness"]
    threads: 4
    shell:
        """
        mkdir -p $(dirname {output.counts}) $(dirname {log})

        #parametres:
        #-s {params.strandedness}:2 Reverse stranded ici(normal avec Illumina TRueSeq, qui amplifie le brin complémentaires du transcrit de base)
        #-t exon: on regarde les annotations des exons dans le gtf, on s'en fiche du reste
        #-g gene_id: on regroupe les lecture par l'id des genes qu'elles representent
 
        featureCounts -T {threads} -s {params.strandedness} -t exon -g gene_id -a {input.gtf} -o {output.counts} {input.bams} > {log} 2>&1
        """


rule count_matrix:
    input:
        counts="results/rnaseq/counts/gene_counts.txt"
    output:
        matrice="results/rnaseq/counts/counts_matrix.txt"
    conda:
        "../envs/rnaseq.yaml"
    script:
        "../scripts/count_matrix.py"

rule DESeq2:
    input:
        matrice="results/rnaseq/counts/counts_matrix.txt",
        samples=config["rnaseq"]["samples"]
    output:
        #utilise les groupes exp_vs_ctrl forme plus haut pour le noms
        #la creation des plots utilise aussi ces groupes
        results=expand("results/rnaseq/deseq2/{group}_vs_vehicule.csv",group=groupes_exp),
        volcano=expand("results/rnaseq/deseq2/volcano_{group}.png",group=groupes_exp)
    log:
        "logs/rnaseq/deseq2/deseq2.log"
    conda:
        "../envs/r_analysis.yaml"
    script:
        "../scripts/r_analysis.R"

rule Filtre_log2:
    input:
        "results/rnaseq/deseq2/{group}_vs_vehicule.csv"
    output:
        "results/rnaseq/deseq2/{group}_vs_vehicule_filtered.csv"
    params:
        seuil=config["rnaseq"]["deseq2"]["fold_change_seuil"]
    log:
        "logs/rnaseq/deseq2/filter_{group}.log"
    conda:
        "../envs/rnaseq.yaml"
    script:	
        "../scripts/filtre_log2.py"
