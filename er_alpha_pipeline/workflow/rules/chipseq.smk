##Fonctions utilitaires / facilitantes

##Recupére les fichiers fastq bruts et trimés selon le config.yaml
IDX = config["bowtie2_index"]
BT2 = multiext(IDX, ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2")
FAI = config["genome_fasta"] + ".fai"
TRIM = config.get("trim", True)

def raw_fastq(wc):
    return f"{config['fastq_dir']}/{SAMPLES.loc[wc.sample, 'fastq']}"

def align_fastq(wc):
    return f"results/chipseq/trimmed/{wc.sample}.fastq.gz" if TRIM else raw_fastq(wc)

def ctrl_name(wc):
    return SAMPLES.loc[wc.sample, "input_associe"]

def ctrl_files(wc):
    c = ctrl_name(wc)
    return [] if c == "-" else [f"results/chipseq/filtrage/{c}.bam",
                                f"results/chipseq/filtrage/{c}.bam.bai"]

def ctrl_arg(wc):
    c = ctrl_name(wc)
    return "" if c == "-" else f"-c results/chipseq/filtrage/{c}.bam"

def labels(wc):
    return f"{wc.sample} {ctrl_name(wc)}"

##Etude QC sur les fastq brut 
rule fastqc:
    input: raw_fastq
    output:
        html="results/chipseq/qc/fastqc/{sample}_fastqc.html",
        zip="results/chipseq/qc/fastqc/{sample}_fastqc.zip"
    params: tmp="results/chipseq/qc/fastqc/tmp_{sample}"
    log: "logs/chipseq/qc/fastqc/{sample}_fastqc.log"
    threads: 2
    conda: "../envs/qc.yaml"
    shell:
        """
        rm -rf {params.tmp} 
        mkdir -p {params.tmp}  
        fastqc -t {threads} --outdir {params.tmp} {input} > {log} 2>&1
        mv {params.tmp}/*_fastqc.html {output.html}
        mv {params.tmp}/*_fastqc.zip {output.zip}
        rmdir {params.tmp}
        """
        ### Utilisation d'un fichier temp car fastqc ne permet pas de choisir nom de la sortie
        ### rm -rf {params.tmp} : supprime le dossier temporaire s'il existe déjà
        ### mkdir -p {params.tmp} : crée le dossier temporaire
        ### fastqc -t (nombre de threads) --outdir (dossier de sortie) (fichier fastq) > (fichier log) 2>&1 (evite dafficher sortie dans le terminal) 2>&1 = canal 2 au même endroit que canal 1 (canal2 = erreur)
        ### mv {params.tmp}/*_fastqc.html {output.html} : déplace le fichier HTML généré par FastQC vers le dossier de sortie final et le renomme
        ### mv {params.tmp}/*_fastqc.zip {output.zip} : idem pour le zip 
## Trimming (choix par utilisateur dans le fichier config.yaml avec "trimming:true/false")

rule trimming:
    input: raw_fastq
    output:
        fq="results/chipseq/trimmed/{sample}.fastq.gz",
        html="results/chipseq/qc/fastp/{sample}_fastp.html",
        json="results/chipseq/qc/fastp/{sample}_fastp.json"
    params:
        qual=config.get("trim_qual", 20),
        minlen=config.get("trim_minlen", 25)
    log: "logs/chipseq/trimming/{sample}_fastp.log"
    threads: 2
    conda: "../envs/chipseq.yaml"
    shell:
        """
        fastp -i {input} -o {output.fq} --thread {threads} \
            --qualified_quality_phred {params.qual} --length_required {params.minlen} \
            --html {output.html} --json {output.json} > {log} 2>&1
        """
    
    ### fastp -i (fichier entrée) -o (fichier sortie) --thread (nombre de coeurs) 
    ### --qualified_quality_phred (qualité minimale exigée) --length_required (longueur min pour garder une lecture) 
    ### --html (fichier HTML de sortie)
#verification si index existe sion construction avec bowtie2
if config.get("build_index", False):
    rule bowtie2_build:
        input: config["genome_fasta"]
        output: BT2
        log: "logs/chipseq/bowtie2/bwt_build.log"
        params: prefix=IDX
        threads: 2
        conda: "../envs/chipseq.yaml"
        shell: 
            """
            bowtie2-build --threads {threads} {input} {params.prefix} > {log} 2>&1
            """
            ### bowtie2-build --threads (nombre de coeurs) (fichier fasta d'entrée) 
##Alignelment avec bowtie2 et filtrage avec samtools
rule bowtie2:
    input:
        fastq=align_fastq,
        index=BT2
        ### inutile pour la règle mais verifie juste l'existance de l'index
    output: "results/chipseq/bowtie2/{sample}.bam"
    params: idx=IDX
    log: "logs/chipseq/bowtie2/align_{sample}.log"
    threads: config.get("threads_align", 2)
    conda: "../envs/chipseq.yaml"
    shell:
        """
        bowtie2 -x {params.idx} -U {input.fastq} -p {threads} 2> {log} \
          | samtools sort -@ {threads} -o {output} -
        """
        ### bowtie2 -x (index) -U (fichier fastq) -p (nombre de coeurs) 2> (fichier log)
        ### samtools sort -@ (nombre de coeurs) -o (fichier bam de sortie) - (lecture depuis l'entrée avec le pipe |) 

rule filtrage:
    input: "results/chipseq/bowtie2/{sample}.bam"
    output:
        bam="results/chipseq/filtrage/{sample}.bam",
        bai="results/chipseq/filtrage/{sample}.bam.bai"
    params: mapq=config["mapq"]
        ### qualité minimale pour filtrer les reads donné par utilisateur dans config.yaml
    log:
        bam="logs/chipseq/filtrage/{sample}_bam.log",
        bai="logs/chipseq/filtrage/{sample}_bai.log"
    threads: 2
    conda: "../envs/chipseq.yaml"
    shell:
        """
        samtools view -b -q {params.mapq} -F 2308 -@ {threads} -o {output.bam} {input} > {log.bam} 2>&1
        samtools index -@ {threads} {output.bam} {output.bai} > {log.bai} 2>&1
        """
        ### samtools view -b -q (qualité minimale) -F (flag à exclure) -@ (nombre de coeurs) -o (fichier bam de sortie)
        ### samtools index -@ (nombre de coeurs) (fichier bam d'entrée) (fichier bam.bai de sortie)

## QC avec samtools et multiqc
rule flagstat:
    input: "results/chipseq/{stage}/{sample}.bam"
    output: "results/chipseq/qc/samtools/{sample}.{stage}.flagstat.txt"
    log: "logs/chipseq/qc/samtools/{sample}.{stage}.flagstat.log"
    threads: 2
    conda: "../envs/chipseq.yaml"
    shell: 
        """samtools flagstat -@ {threads} {input} > {output} 2> {log}
        """
    ### samtools flagstat -@ (nombre de coeurs) (fichier bam d'entrée) > (fichier de sortie) cas special pour flagstat
    ### car sa sortie est dans le terminal et ne peut pas être redirigée vers un fichier précis

rule idxstats:
    input:
        bam="results/chipseq/filtrage/{sample}.bam",
        bai="results/chipseq/filtrage/{sample}.bam.bai"
    output: "results/chipseq/qc/samtools/{sample}.idxstats.txt"
    log: "logs/chipseq/qc/samtools/{sample}.idxstats.log"
    threads: 2
    conda: "../envs/chipseq.yaml"
    shell: 
        """samtools idxstats -@ {threads} {input.bam} > {output} 2> {log}
        """
        ### samtools idxstats -@ (nombre de coeurs) (fichier bam d'entrée) > (fichier de sortie) idem que flagstat



rule multiqc:
    input:
        expand("results/chipseq/qc/fastqc/{sample}_fastqc.zip", sample=ALL),
        expand("results/chipseq/qc/fastp/{sample}_fastp.json", sample=ALL) if TRIM else [],
        expand("results/chipseq/qc/samtools/{sample}.{stage}.flagstat.txt", sample=ALL, stage=["bowtie2", "filtrage"]),
        expand("results/chipseq/qc/samtools/{sample}.idxstats.txt", sample=ALL),
        expand("logs/chipseq/bowtie2/align_{sample}.log", sample=ALL)
    output: "results/chipseq/qc/multiqc/multiqc.html"
    log: "logs/chipseq/qc/multiqc/multiqc.log"
    conda: "../envs/qc.yaml"
    shell: 
        """multiqc -f --no-data-dir -o results/chipseq/qc/multiqc/ -n multiqc.html {input} > {log} 2>&1
        """
        ### multiqc -f (force overwrite) --no-data-dir (ne pas créer de dossier data) -o (dossier de sortie) -n (nom du fichier html de sortie) (dossier entré)


##CONFIG POUR CHIPSEQ##
# Chemins relatifs à la racine du projet /Er_alpha_pipeline/
samples: "config/samples_chipseq.tsv"
fastq_dir: "data"
bowtie2_index: resources/index/bowtie2/bwt  # préfixe, sans .1.bt2, .2.bt2, et tout 
blacklist: resources/reference/toy_blacklist.bed
gtf: resources/reference/toy.gtf
genome_fasta: resources/toy_genome.fa   

# A modifier après lecture du rapport MultiQC
trimming: false
exclure: []

build_index: true 
mapq : 30

#mapq : donne la limite de qualité tolérée
macs_q :  0.01
#macs_q : seuil de significativité pour la p-value

macs_gsize: 200000
#macs_gsize : taille du génome pour MACS3
macs_extra: "--nomodel --extsize 200"
#macs_extra : paramètre qui défini la taille des fragments

##Peak calling MACS3
rule peak_calling:
    input:
        bam="results/chipseq/filtrage/{sample}.bam",
        bai="results/chipseq/filtrage/{sample}.bam.bai",
        ctrl=ctrl_files
    output:
        peaks="results/chipseq/peak_calling/{sample}_peaks.narrowPeak",
        summits="results/chipseq/peak_calling/{sample}_summits.bed"
    params:
        c=ctrl_arg,
        q=config["macs_q"],
        g=config.get("macs_gsize", "hs"),
        extra=config.get("macs_extra", "")
    log: "logs/chipseq/peak_calling/{sample}_peaks.log"
    conda: "../envs/chipseq.yaml"
    shell:
        """
        macs3 callpeak -t {input.bam} {params.c} -f BAM -g {params.g} -n {wildcards.sample} \
            -q {params.q} {params.extra} --outdir results/chipseq/peak_calling/ > {log} 2>&1
        """
        ### macs3 callpeak -t (fichier bam d'entrée) {params.c} (option de contrôle si présent) -f BAM (format d'entrée) -g (taille du génome) -n (nom de sortie) -q (seuil q-value) {params.extra} (options supplémentaires) --outdir (dossier de sortie)

rule blacklist_filter:
    input:
        peaks="results/chipseq/peak_calling/{sample}_peaks.narrowPeak",
        bl=config["blacklist"]
    output: "results/chipseq/peaks/{sample}_peaks.filtered.bed"
    log: "logs/chipseq/peaks/{sample}_blacklist.log"
    conda: "../envs/chipseq.yaml"
    shell: 
        """bedtools intersect -v -a {input.peaks} -b {input.bl} > {output} 2> {log}
        """
        ### bedtools intersect -v (option pour exclure les régions) -a (fichier d'entrée) -b (fichier de blacklist) canal 1 dans le fichier de sortie et canal 2 dans le fichier log

### transforme l'annotation gtf en bed car pas de .bed directement téléchargeable 
rule genes_bed:
    input: config["gtf"]
    output: "resources/genes.bed"
    conda: "../envs/chipseq.yaml"
    shell:
        """
        awk 'BEGIN{{OFS="\\t"}} $3=="gene" {{
            match($0,/gene_name "[^"]+"/); n=substr($0,RSTART+11,RLENGTH-12);
            print $1,$4-1,$5,n,".",$7 }}' {input} | sort -k1,1 -k2,2n > {output}
        """
        ### On fixe le séparateur de champs à la tabulation avec OFS="\t"
        ### On filtre les lignes où la troisième colonne est "gene" avec $3=="gene"
        ### On utilise la fonction match pour trouver le motif "gene_name" suivi d'un nom de gène entre guillemets
        ### On extrait le nom du gène avec substr et on l'assigne à la variable
        ### On imprime les colonnes souhaitées pour créer le fichier BED avec print $1,$4-1,$5,n,".",$7
        ### On trie le fichier BED par chromosome et position de début avec sort -k1,1 -k2,2n
    
### Annotation des pics avec le gène le plus proche
rule nearest_gene:
    input:
        peaks="results/chipseq/peaks/{sample}_peaks.filtered.bed",
        genes="resources/genes.bed"
    output: "results/chipseq/annotation/{sample}_peaks_nearest_gene.tsv"
    log: "logs/chipseq/annotation/{sample}_closest.log"
    conda: "../envs/chipseq.yaml"
    shell:
        """
        sort -k1,1 -k2,2n {input.peaks} \
          | bedtools closest -a - -b {input.genes} -d -t first > {output} 2> {log}
        """
        ### On trie le fichier de pics par chromosome et position de début avec sort -k1,1 -k2,2n car bedtools a besoin d'entrées triées 
        ### On utilise bedtools closest pour trouver le gène le plus proche de chaque pic 
        ### -a - : utilise le fichier de pics trié comme entrée pour l'option -a
        ### -b {input.genes} : on utilise le fichier de gènes comme entrée
        ### -d : demande à bedtools d'ajouter une colonne avec la distance entre le pic et le gène le plus proche
        ### -t first : on ne garde que le premier gène le plus proche en cas d'égalité
    
###Fraction of Reads in Peaks
rule frip:
    input:
        bam="results/chipseq/filtrage/{sample}.bam",
        peaks="results/chipseq/peaks/{sample}_peaks.filtered.bed"
    output: "results/chipseq/qc/frip/{sample}_frip.txt"
    conda: "../envs/chipseq.yaml"
    shell:
        """
        IN=$(samtools view -c -L {input.peaks} {input.bam})
        TOT=$(samtools view -c {input.bam})
        echo "{wildcards.sample} $IN $TOT" \
          | awk '{{printf "%s\\t%d\\t%d\\t%.2f\\n",$1,$2,$3,($3>0)?100*$2/$3:0}}' > {output}
        """
        ### samtools view -c -L (fichier de pics) (fichier bam) : compte le nombre de reads dans les pics
        ### samtools view -c (fichier bam) : compte le nombre total de reads dans le fichier bam
        ### awk : calcule le pourcentage de reads dans les pics et formate la sortie avec printf
        ### awk écrit dans le terminal dirigeable vers un fichier spé 

### Extraction des seq autour des peaks pour recherche de motifs 

rule faidx:
    input: config["genome_fasta"]
    output: FAI
    log: "logs/chipseq/genome/faidx.log"
    conda: "../envs/chipseq.yaml"
    shell: 
        """
        samtools faidx {input} > {log} 2>&1
        """
        ### samtools faidx (fichier fasta) : crée un index du fichier fasta pour permettre un accès rapide aux séquences

rule summits200:
    input:
        peaks="results/chipseq/peaks/{sample}_peaks.filtered.bed",
        fai=FAI
    output: "results/chipseq/motifs/{sample}_summits200.bed"
    params: flank=config.get("summit_flank", 100)
    log: "logs/chipseq/motifs/{sample}_summits200.log"
    conda: "../envs/chipseq.yaml"
    shell:
        """
        awk 'BEGIN{{OFS="\\t"}} {{s=$2+$10; print $1, s, s+1, $4}}' {input.peaks} \
          | bedtools slop -i - -g {input.fai} -b {params.flank} > {output} 2> {log}
        """
        ### awk : calcule pos du peak avec $2 + $10 (start + summit) et crée un fichier 
        ### chromose, position du peak, position du peak + 1, nom du pic
        ### bedtools slop : ajoute un flanking autour des positions spécifiées

###Seq autour des peaks pour rech de motifs
rule summits_fasta:
    input:
        bed="results/chipseq/motifs/{sample}_summits200.bed",
        fasta=config["genome_fasta"],
        fai=FAI
    output: "results/chipseq/motifs/{sample}_summits200.fa"
    log: "logs/chipseq/motifs/{sample}_summits_fasta.log"
    conda: "../envs/chipseq.yaml"
    shell: 
        """
        bedtools getfasta -fi {input.fasta} -bed {input.bed} -name 2> {log} | sed 's/::.*//' > {output}"
        """
        ### bedtools getfasta : -fi (fichier fasta d'entrée) -bed (fichier bed d'entrée) -name (utilise le nom du pic comme nom de séquence)
        ### sed 's/::.*//' : supprime les informations après "::" ce qui permet de garder que le nom du peak 

###Visualisation graph
rule bigwig:
    input:
        bam="results/chipseq/filtrage/{sample}.bam",
        bai="results/chipseq/filtrage/{sample}.bam.bai"
    output: "results/chipseq/bigwig/{sample}.bw"
    log: "logs/chipseq/bigwig/{sample}.log"
    threads: 2
    conda: "../envs/chipseq.yaml"
    shell:
        """
        bamCoverage -b {input.bam} -o {output} --binSize 50 \
            --normalizeUsing CPM --extendReads 200 -p {threads} > {log} 2>&1
        """
        ### bamCoverage : -b (fichier bam d'entrée) -o (fichier bigwig de sortie) --binSize (taille des bins pour le calcul de la couverture) 
        ###--normalizeUsing CPM (normalisation par million de reads) --extendReads (étend les reads à une longueur spécifiée) -p (nombre de coeurs)

rule fingerprint:
    input:
        chip="results/chipseq/filtrage/{sample}.bam",
        chip_bai="results/chipseq/filtrage/{sample}.bam.bai",
        ctrl=lambda wc: f"results/chipseq/filtrage/{ctrl_name(wc)}.bam",
        ctrl_bai=lambda wc: f"results/chipseq/filtrage/{ctrl_name(wc)}.bam.bai"
    output:
        png="results/chipseq/plots/{sample}_fingerprint.png",
        metrics="results/chipseq/plots/{sample}_fingerprint_metrics.txt"
    params: labels=labels
    log: "logs/chipseq/plots/{sample}_fingerprint.log"
    threads: 2
    conda: "../envs/chipseq.yaml"
    shell:
        """
        plotFingerprint -b {input.chip} {input.ctrl} --labels {params.labels} -p {threads} \
            --skipZeros -plot {output.png} --outQualityMetrics {output.metrics} > {log} 2>&1
        """
        ### plotFingerprint : -b (fichiers bam d'entrée) --labels (étiquettes pour les fichiers bam) -p (nombre de coeurs) 
        ### --skipZeros (ignore les bins avec zéro reads) -plot (fichier png de sortie) --outQualityMetrics (fichier txt de métriques de qualité)

rule compute_matrix:
    input:
        chip="results/chipseq/bigwig/{sample}.bw",
        ctrl=lambda wc: f"results/chipseq/bigwig/{ctrl_name(wc)}.bw",
        peaks="results/chipseq/peaks/{sample}_peaks.filtered.bed"
    output: "results/chipseq/plots/{sample}_matrix.gz"
    params: flank=config.get("matrix_flank", 2000)
    log: "logs/chipseq/plots/{sample}_matrix.log"
    threads: 2
    conda: "../envs/chipseq.yaml"
    shell:
        """
        cut -f1-6 {input.peaks} > {output}.regions.bed
        computeMatrix reference-point -S {input.chip} {input.ctrl} -R {output}.regions.bed \
            --referencePoint center -b {params.flank} -a {params.flank} \
            --skipZeros -p {threads} -o {output} > {log} 2>&1
        rm -f {output}.regions.bed
        """
        ### cut -f1-6 (extrait les 6 premières colonnes du fichier de peaks pour créer un fichier bed temporaire)
        ### computeMatrix reference-point : -S (fichiers bigwig d'entrée .chip) (2ème fichier bigwig .ctrl) -R (fichier bed d'entrée) 
        ### --referencePoint center (centre des peaks comme point de référence) -b (flanc gauche) -a (flanc droit) 
        ###--skipZeros (ignore les bins avec zéro reads) -p (nombre de coeurs) -o (fichier de sortie gz)


rule plot_profile:
    input: "results/chipseq/plots/{sample}_matrix.gz"
    output: "results/chipseq/plots/{sample}_profile.png"
    params: labels=labels
    log: "logs/chipseq/plots/{sample}_profile.log"
    conda: "../envs/chipseq.yaml"
    shell:
        """
        plotProfile -m {input} -o {output} --perGroup --samplesLabel {params.labels} \
            --refPointLabel center --plotTitle "{wildcards.sample}" > {log} 2>&1
        """
        ### plotProfile : -m (fichier matrix d'entrée) -o (fichier png de sortie) --perGroup (trace les profils par groupe) --samplesLabel (étiquettes pour les fichiers bigwig)
        ### --refPointLabel (étiquette pour le point de référence) --plotTitle (titre du graphique)

rule plot_heatmap:
    input: "results/chipseq/plots/{sample}_matrix.gz"
    output: "results/chipseq/plots/{sample}_heatmap.png"
    params: labels=labels
    log: "logs/chipseq/plots/{sample}_heatmap.log"
    conda: "../envs/chipseq.yaml"
    shell:
        """
        plotHeatmap -m {input} -o {output} --samplesLabel {params.labels} \
            --refPointLabel center --colorMap Blues --sortUsing mean > {log} 2>&1
        """
        ### plotHeatmap : -m (fichier matrix d'entrée) -o (fichier png de sortie) --samplesLabel (étiquettes pour les fichiers bigwig)
        ### --refPointLabel (étiquette pour le point de référence) --colorMap (couleur de la carte) --sortUsing (méthode de tri)