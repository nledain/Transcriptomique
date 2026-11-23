rule fastqc :

	input :
		lambda wc : f"{config['fastq_dir']}/{SAMPLES.loc[wc.sample,'fastq']}"
		
	output :
		html = "results/chipseq/qc/fastqc/{sample}_fastqc.html",
		zip = "results/chipseq/qc/fastqc/{sample}_fastqc.zip"
		
	params : 
		tmp = "results/chipseq/qc/fastqc/tmp_{sample}"
		
	log :
		"logs/chipseq/qc/fastqc/{sample}_fastqc.log"
	
	threads : 2 
	
	conda : 
		"../envs/qc.yaml"
		
	shell :
	 	"""
	 	mkdir -p {params.tmp}
	 	fastqc -t {threads} -o {params.tmp} {input} >{log} 2>&1
	 	mv {params.tmp}/*_fastqc.html {output.html}
	 	mv {params.tmp}/*_fastqc.zip {output.zip}
	 	rmdir {params.tmp}
	 	"""
	 	
	 	
	
rule multiqc : 
	
	input : 	
		expand("results/chipseq/qc/fastqc/{sample}_fastqc.zip", sample = SAMPLES.index )

	
	output : 
		html = "results/chipseq/qc/multiqc/multiqc.html"
	
	
	log : 
	
	
		"logs/chipseq/qc/multiqc/multiqc.log"

	threads : 1 

	conda :

		"../envs/qc.yaml"

	shell :
 
		"""
		multiqc -f -o results/chipseq/qc/multiqc/ -n multiqc.html {input} >{log} 2>&1 
		
		"""



	
