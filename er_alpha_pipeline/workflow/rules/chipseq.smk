rule fastqc:
    input:
        lambda wc: f"{config['fastq_dir']}/{SAMPLES.loc[wc.sample, 'fastq']}"
    output:
        html="results/chipseq/qc/fastqc/{sample}_fastqc.html",
        zip="results/chipseq/qc/fastqc/{sample}_fastqc.zip"
    params:
        tmp="results/chipseq/qc/fastqc/tmp_{sample}"
    log:
        "logs/chipseq/qc/fastqc/{sample}_fastqc.log"
    threads: 2
    conda:
        "../envs/qc.yaml"
    shell:
        """
        rm -rf {params.tmp}
        mkdir -p {params.tmp}
        fastqc -t {threads} --outdir {params.tmp} {input} > {log} 2>&1
        mv {params.tmp}/*_fastqc.html {output.html}
        mv {params.tmp}/*_fastqc.zip {output.zip}
        rmdir {params.tmp}
        """


rule multiqc:
    input:
        expand("results/chipseq/qc/fastqc/{sample}_fastqc.zip", sample=SAMPLES.index)
    output:
        html="results/chipseq/qc/multiqc/multiqc.html"
    log:
        "logs/chipseq/qc/multiqc/multiqc.log"
    threads: 1
	
    conda:
        "../envs/qc.yaml"
    shell:
        """
        multiqc -f --no-data-dir -o results/chipseq/qc/multiqc/ -n multiqc.html {input} > {log} 2>&1
        """
        

rule bowtie2_build : 
	input : 
		"resources/toy_genome.fa"
		
	output : 
		BWT = expand("resources/bowtie2/bwt.{suffixe}.bt2", suffixe = ["1","2","3","4","rev.1","rev.2"])
	
	log :
		"logs/chipseq/bowtie2/bwt_build.log"
	
	threads : 2
	
	conda : 
		"../envs/chipseq.yaml"
	
	shell :
		"""
		bowtie2-build --threads {threads} {input} resources/bowtie2/bwt > {log} 2>&1 
		""" 
		
rule bowtie2 : 
	input :	
		fastq = lambda wc: f"{config['fastq_dir']}/{SAMPLES.loc[wc.sample, 'fastq']}",
		index = expand("resources/bowtie2/bwt.{suffixe}.bt2", suffixe = ["1","2","3","4","rev.1","rev.2"]),
	output : 
		"results/chipseq/bowtie2/{sample}.bam"
	
	log : 
		"logs/chipseq/bowtie2/align_{sample}.log"
	
	threads : 2
	
	conda :
		"../envs/chipseq.yaml"
	
	shell : 
		"""
		bowtie2 -x resources/bowtie2/bwt -U {input.fastq} -p {threads} 2> {log} | samtools sort -@ {threads} -o {output} - 
		"""
		
	
rule index : 
	input : 
		"results/chipseq/bowtie2/{sample}.bam"
	output : 
		"results/chipseq/index/{sample}.bam.bai"
	
	log :
		"logs/chipseq/index/index_{sample}.log"
	
	threads : 2 
		
	conda :
		"../envs/chipseq.yaml"
	
	shell : 
		"""
		samtools index -@ {threads} {input} {output} > {log} 2>&1
		"""

rule filtrage :
	input : 
		"results/chipseq/bowtie2/{sample}.bam"
		
	output :  
		bam = "results/chipseq/filtrage/{sample}.bam",
		bai = "results/chipseq/filtrage/{sample}.bam.bai"
	
	log : 
		bam = "logs/chipseq/filtrage/{sample}_bam.log",
		bai = "logs/chipseq/filtrage/{sample}_bai.log"

		
	threads : 2
	
	conda : 
		"../envs/chipseq.yaml"
	
	params : 
		mapq = config["mapq"]
		
	shell :
		"""
		samtools view -b -q {params.mapq} -F 2308 -@ {threads} -o {output.bam} {input} > {log.bam} 2>&1
		samtools index -@ {threads} {output.bam} {output.bai} > {log.bai} 2>&1
		"""

def ctrl_files(wc):
    c = SAMPLES.loc[wc.sample, "input_associe"]
    return [] if c == "-" else [f"results/chipseq/filtrage/{c}.bam",
                                f"results/chipseq/filtrage/{c}.bam.bai"]

def ctrl_arg(wc):
    c = SAMPLES.loc[wc.sample, "input_associe"]
    return "" if c == "-" else f"-c results/chipseq/filtrage/{c}.bam"


rule peak_calling:
    input:
        bam="results/chipseq/filtrage/{sample}.bam",
        bai="results/chipseq/filtrage/{sample}.bam.bai",
        ctrl=ctrl_files

    output:
        "results/chipseq/peak_calling/{sample}_peaks.narrowPeak"

    params:
        c=ctrl_arg,
        q=config["macs_q"]            # 0.01

    log: "logs/chipseq/peak_calling/{sample}_peaks.log"

    conda: "../envs/chipseq.yaml"

    shell:
        """
        macs3 callpeak -t {input.bam} {params.c} -f BAM -g hs -n {wildcards.sample} \
            -q {params.q} --outdir results/chipseq/peak_calling/ > {log} 2>&1
        """

rule blacklist_filter:
    input:
        peaks="results/chipseq/peak_calling/{sample}_peaks.narrowPeak",
        bl=config["blacklist"]

    output: "results/chipseq/peaks/{sample}_peaks.filtered.bed"

    log: "logs/chipseq/peaks/{sample}_blacklist.log"

    conda: "../envs/chipseq.yaml"

    shell: "bedtools intersect -v -a {input.peaks} -b {input.bl} > {output} 2> {log}"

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

rule bigwig:
    input:
        bam="results/chipseq/filtrage/{sample}.bam",
        bai="results/chipseq/filtrage/{sample}.bam.bai"

    output: "results/chipseq/bigwig/{sample}.bw"

    threads: 4

    log: "logs/chipseq/bigwig/{sample}.log"

    conda: "../envs/chipseq.yaml"

    shell:
        """
        bamCoverage -b {input.bam} -o {output} --binSize 50 \
            --normalizeUsing CPM --extendReads 200 -p {threads} > {log} 2>&1
        """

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
          | awk '{{printf "%s\\t%d\\t%d\\t%.2f\\n",$1,$2,$3,100*$2/$3}}' > {output}
        """

rule flagstat:
    input: "results/chipseq/filtrage/{sample}.bam"

    output: "results/chipseq/qc/samtools/{sample}.flagstat.txt"

    conda: "../envs/chipseq.yaml"
	
    shell: "samtools flagstat {input} > {output}"
