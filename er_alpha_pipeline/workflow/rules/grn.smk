rule grn_qc:
    input:
        matrice = config["grn"]["matrice"],
        features = config["grn"]["features"],
        barcodes = config["grn"]["barcodes"]
    output:
        grn_qc_plot = "results/grn/violin_plots_grn_qc.png"
    log: 
        "logs/grn/grn_qc.log"
    conda:
        "../envs/grn.yaml"
        
    script:
        "../scripts/grn/grn_qc.py"

rule grn_preprocessing:
    input:
        matrice = config["grn"]["matrice"],
        features = config["grn"]["features"],
        barcodes = config["grn"]["barcodes"],
        tfs = config["grn"]["Tfs"],
        qc_plot = rules.grn_qc.output.grn_qc_plot #utile pour créer la dépendance : obligation d'un controle qualité avant.
    output:
        df_final = "results/grn/df_final.csv",
        tfs_triees = "results/grn/tfs_triees.csv",
        grn_qc_plot_post = "results/grn/violin_plots_qc_post_filtrage.png"
    log: 
        "logs/grn/grn_preprocessing.log"
    conda:
        "../envs/grn.yaml"
    params:
        min_genes = config["grn"]["min_genes"],
        max_genes = config["grn"]["max_genes"],
        max_pct_mt = config["grn"]["max_pct_mt"],
        min_cells_par_gene = config["grn"]["min_cells_par_gene"],
        min_exp = config["grn"]["min_exp"],
        max_exp = config["grn"]["max_exp"],
        n_top_genes = config["grn"]["n_top_genes"]
    script:
        "../scripts/grn/grn_preprocessing.py"
        
rule grn_inference:
    input:
        df_final = rules.grn_preprocessing.output.df_final,
        tfs_triees = rules.grn_preprocessing.output.tfs_triees
    output:
        ranking = "results/grn/ranking_genie3.csv"
    log: 
        "logs/grn/grn_inference.log"
    conda:
        "../envs/grn.yaml"
    params:
        n_estimators = config["grn"]["n_estimators"],
        max_features= config["grn"]["max_features"],
        random_seed = config["grn"]["random_seed"],
    threads:
        config["grn"]["threads"]
    script:
        "../scripts/grn/grn_inference.py"

rule grn_graphiques:
    input:
        ranking = rules.grn_inference.output.ranking,
        tfs_triees = rules.grn_preprocessing.output.tfs_triees
    output:
        carte_regulation = "results/grn/carte_regulation_ESR1.png",
        courbe = "results/grn/courbe_scores_ESR1.png",
        zoom = "results/grn/courbe_scores_ESR1_top150.png",
        liens = "results/grn/liens_ESR1_cytoscape.csv"

    log:
        "logs/grn/grn_graphiques.log"
    conda:
        "../envs/grn.yaml"
    script:
        "../scripts/grn/grn_graphiques.py"