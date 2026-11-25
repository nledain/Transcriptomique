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