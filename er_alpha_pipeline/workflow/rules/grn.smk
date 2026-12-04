rule qc:
    input:
        matrice = config["grn"]["matrice"],
        features = config["grn"]["features"],
        barcodes = config["grn"]["barcodes"]
    output:
        qc_plot = "results/grn/violin_plots_qc.png"
    script:
        "../scripts/qc.py"

rule preprocessing:
    input:
        matrice = config["grn"]["input_matrice"],
        features = config["grn"]["input_features"],
        barcodes = config["grn"]["input_barcodes"],
        tfs = config["grn"]["Tfs"],
        qc_plot = rules.grn_qc.output.qc_plot
    output:
        df_final = "results/grn/df_final.csv",
        tfs_triees = "results/grn/tfs_triees.csv"
    params:
        min_genes = config["grn"]["min_genes"],
        max_genes = config["grn"]["max_genes"],
        max_pct_mt = config["grn"]["max_pct_mt"],
        min_cells = config["grn"]["min_cells"],
        n_top_genes = config["grn"]["n_top_genes"]
    script:
        "../scripts/preprocessing.py"
        
rule inference:
    input:
        df_final = rules.preprocessing.output.df_final,
        tfs_triees = rules.preprocess.output.tfs_triees
    output:
        ranking = "results/grn/ranking_genie3.csv"
    output:
        ranking = "results/grn/ranking_genie3.csv"
    
    params:
        n_estimators = config["grn"]["n_estimators"],
         max_features= config["grn"]["max_features"],
         random_state = config["grn"]["random_state"],
         threads = config["grn"]["threads"]
    script:
        "../scripts/inference.py"