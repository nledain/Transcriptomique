SAMPLES = config["samples"]
GENOME_DIR = config["reference"]["genome_dir"]
GTF = config["reference"]["gtf"]
THREADS = config.get("params", {}).get("threads", 4)


rule fastqc_rnaseq:
    input:
        fastq = "data/rnaseq/fastq/{sample}.fastq.gz"
    output:
        html = "results/rnaseq/qc/{sample}_fastqc.html",
        zip = "results/rnaseq/qc/{sample}_fastqc.zip"
    threads: 2
    shell:
        """
        mkdir -p results/rnaseq/qc
        fastqc -t {threads} -o results/rnaseq/qc {input.fastq}
        """


rule align_star_rnaseq:
    input:
        fastq = "data/rnaseq/fastq/{sample}.fastq.gz",
        genome_dir = GENOME_DIR
    output:
        bam = "results/rnaseq/bam/{sample}.Aligned.sortedByCoord.out.bam"
    threads: THREADS
    shell:
        """
        mkdir -p results/rnaseq/bam/{wildcards.sample}
        STAR --runThreadN {threads} \
             --genomeDir {input.genome_dir} \
             --readFilesIn {input.fastq} \
             --readFilesCommand zcat \
             --outSAMtype BAM SortedByCoordinate \
             --outFileNamePrefix results/rnaseq/bam/{wildcards.sample}/{wildcards.sample}.
        mv results/rnaseq/bam/{wildcards.sample}/{wildcards.sample}.Aligned.sortedByCoord.out.bam {output.bam}
        """


rule index_bam_rnaseq:
    input:
        bam = "results/rnaseq/bam/{sample}.Aligned.sortedByCoord.out.bam"
    output:
        bai = "results/rnaseq/bam/{sample}.Aligned.sortedByCoord.out.bam.bai"
    shell:
        """
        samtools index {input.bam}
        """


rule count_features_rnaseq:
    input:
        bam = "results/rnaseq/bam/{sample}.Aligned.sortedByCoord.out.bam",
        bai = "results/rnaseq/bam/{sample}.Aligned.sortedByCoord.out.bam.bai",
        gtf = GTF
    output:
        counts = "results/rnaseq/counts/{sample}.counts.txt"
    threads: 2
    shell:
        """
        mkdir -p results/rnaseq/counts
        featureCounts -T {threads} \
                      -t exon \
                      -g gene_id \
                      -a {input.gtf} \
                      -o {output.counts} \
                      {input.bam}
        """
