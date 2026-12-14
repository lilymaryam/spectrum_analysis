import os
import glob

configfile: "config.yaml"

#trees too big to finish 1000 bootstrap replicates inside the 12h medium partition.
#these get the long partition instead. add virus names here if others time out.
LONG_RUNNING = {"Human_immunodeficiency_virus_1"}

REROOT_TYPES = {
    "refseq": "optimized.pb.gz",
    "midpoint": "midpoint_rerooted.pb.gz",
    "outgroup": "rerooted_no_outgroup_optimized.pb.gz",
    "timetree": "timetree_rerooted.pb.gz"
}

FASTA_REF_NAMES = {
    "refseq": "refseq.fa",
    "midpoint": "midpoint_rerooted.fa",
    "outgroup": "outgroup_rerooted.fa",
    "timetree": "treetime_rerooted.fa"
}

#viruses = os.listdir("/private/groups/corbettlab/lily/spectrumSplits/viral_usher_trees_rerooting/trees/")
#if we want to only run on viruses with all 3 reroots
#no longer only tree files in dir
#viruses = [v for v in os.listdir("/private/groups/corbettlab/lily/spectrumSplits/viral_usher_trees_rerooting/trees/")
#           if len(os.listdir(os.path.join("/private/groups/corbettlab/lily/spectrumSplits/viral_usher_trees_rerooting/trees/", v))) == 3]

with open("/private/groups/corbettlab/lily/spectrumSplits/viral_usher_trees_rerooting/trees_with_all_3_methods.txt") as f:
    viruses = [line.strip() for line in f if line.strip()]

rule all:
    input:
        expand("alt_reroots/pruned/{virus}_{reroot_type}_to_prune.txt", virus=viruses, reroot_type=REROOT_TYPES.keys()),
        expand("alt_reroots/pruned/{virus}_{reroot_type}_pruned.pb.gz", virus=viruses, reroot_type=REROOT_TYPES.keys()),
        expand("alt_reroots/pruned/{virus}_{reroot_type}_pruned_masked.pb.gz", virus=viruses, reroot_type=REROOT_TYPES.keys()),
        expand("alt_reroots/pruned/{virus}_{reroot_type}_pruned_masked.jsonl.gz", virus=viruses, reroot_type=REROOT_TYPES.keys()),
        expand("alt_reroots/reports/{virus}_{reroot_type}_single_split_report.txt", virus=viruses, reroot_type=REROOT_TYPES.keys()),
        expand("alt_reroots/data/{reroot_type}_dedup_list.txt", reroot_type=REROOT_TYPES.keys()),
        "alt_reroots/data/baselines.tsv",
        expand("alt_reroots/data/{reroot_type}_merged_data.tsv", reroot_type=REROOT_TYPES.keys()),
        #expand("alt_reroots/data/{reroot_type}_baselines.tsv", reroot_type=REROOT_TYPES.keys()),
        expand("alt_reroots/data/{reroot_type}_normalized_spectra.tsv", reroot_type=REROOT_TYPES.keys()),
        expand("alt_reroots/results/{reroot_type}_pca.png", reroot_type=REROOT_TYPES.keys()),
        expand("alt_reroots/results/{reroot_type}_pca.html", reroot_type=REROOT_TYPES.keys()),
        expand("alt_reroots/results/{reroot_type}_merged_dataset.tsv", reroot_type=REROOT_TYPES.keys()),
        expand("alt_reroots/results/{virus}_cosine_distance.tsv", virus=viruses),
        "alt_reroots/results/rooting_cosine.png"

        #expand("visuals/{virus}_split_visualization.jsonl.gz", virus=config["viruses"]),
        #expand("reports/{virus}_bootstrap_report.tsv", virus=config["viruses"]),
        #"reports/split_parent_distance.tsv",
        #expand("reports/{virus}_multi_split_report.txt", virus=config["viruses"]),
        #expand("reports/{virus}_multi_split_report_chis.txt", virus=config["viruses"]),
        #single_split_pca takes every single split report as input, so asking for the
        #plot pulls in reports/{virus}_single_split_report.txt for the whole config list
        #"reports/single_split_pca_better.png",
        #expand("pruned/{virus}_pruned_masked.pb.gz", virus=config["viruses"][:100])
        #"reports/{virus}_bootstrap_report.txt
        #expand("reports/{virus}_multi_split_report.txt", virus=config["viruses"])
        #expand("reports/{virus}_single_split_report.txt", virus=config["viruses"])
        #expand("pruned/{virus}_final_pruned_masked.jsonl.gz", virus=config["viruses"])
        #"pruned/Measles_morbillivirus_final_pruned_masked.jsonl.gz"
        #expand("pruned/{virus}_pruned_masked.pb.gz", virus=config["viruses"])
        #do pruning only
        #expand("pruned/{virus}_final_pruned.jsonl.gz", virus=config["viruses"])

rule prune_rerooted:
    input:
        tree=lambda wildcards: os.path.join(config["alt_reroot_dir"], f"{wildcards.virus}/{REROOT_TYPES[wildcards.reroot_type]}")
    output:
        prune_list="alt_reroots/pruned/{virus}_{reroot_type}_to_prune.txt"
    log:
        "alt_reroots/logs/{virus}_{reroot_type}_prune.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium",
        #slurm_extra="--export=ALL",
    shell:
        """
        mkdir -p alt_reroots
        mkdir -p alt_reroots/pruned
        python3 spectrumSplits/qc/prune_mutation_sample_ratio.py --input_tree {input.tree} --output_tree test --prune_list {output.prune_list} > {log} 2>&1
        """

rule matUtils:
    input:
        tree=lambda wildcards: os.path.join(config["alt_reroot_dir"], f"{wildcards.virus}/{REROOT_TYPES[wildcards.reroot_type]}"), prunelist= lambda wildcards: os.path.join("alt_reroots/pruned", f"{wildcards.virus}_{wildcards.reroot_type}_to_prune.txt")
    output:
        pruned_tree="alt_reroots/pruned/{virus}_{reroot_type}_pruned.pb.gz",
        muts="alt_reroots/data/{virus}_{reroot_type}_muts.txt"
    threads:
        config["threads"]
    log:
        "alt_reroots/logs/{virus}_{reroot_type}_matutils.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium",
        #slurm_extra="--export=ALL",
    shell:
        """
        mkdir -p alt_reroots
        mkdir -p alt_reroots/logs
        mkdir -p alt_reroots/pruned
        mkdir -p alt_reroots/data
        mkdir -p alt_reroots/redflags
        matUtils extract -i {input.tree} -u alt_reroots/pruned/{wildcards.virus}.samples > {log} 2>&1
        total=$(wc -l < alt_reroots/pruned/{wildcards.virus}.samples)
        pruned=$(wc -l < {input.prunelist})
        echo "Total samples: $total" >> {log}
        echo "Samples to prune: $pruned" >> {log}
        echo "Pruning percentage: $(echo "scale=2; ($pruned / $total) * 100" | bc)% " >> {log}
        ratio=$(echo "$pruned / $total" | bc -l)
        if (( $(echo "$ratio > 0.1" | bc -l) )); then
            echo "More than 10% samples to be pruned, exiting." > alt_reroots/redflags/{wildcards.virus}.txt
        fi
        if [ ! -s {input.prunelist} ]; then
            echo "Prunelist is empty, copying input tree to output." >> {log}
            cp {input.tree} {output.pruned_tree}
        else
            matUtils extract -i {input.tree} -s {input.prunelist} -p -o {output.pruned_tree} -T {threads} >> {log} 2>&1
        fi
        matUtils summary -i {output.pruned_tree} -m {output.muts} -T {threads}
        """

rule mask_muts:
    input:
        pruned_tree="alt_reroots/pruned/{virus}_{reroot_type}_pruned.pb.gz"
    output:
        masked_tree="alt_reroots/pruned/{virus}_{reroot_type}_pruned_masked.pb.gz"
    threads:
        config["threads"]
    log:
        "alt_reroots/logs/{virus}_{reroot_type}_mask.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium",
        #slurm_extra="--export=ALL",
    shell:
        """
        python3 spectrumSplits/qc/mask_site_splits.py --input_tree {input.pruned_tree} --output_tree {output.masked_tree} --calculate_max_chi --calculate_min_mutations --nthreads {threads} > {log} 2>&1
        """

rule convert_masked:
    input:
        masked_tree="alt_reroots/pruned/{virus}_{reroot_type}_pruned_masked.pb.gz"
    output:
        final_tree="alt_reroots/pruned/{virus}_{reroot_type}_pruned_masked.jsonl.gz"
    log:
        "alt_reroots/logs/{virus}_{reroot_type}_convert_masked.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium",
        #slurm_extra="--export=ALL",
    shell:
        """
        usher_to_taxonium -i {input.masked_tree} -t {wildcards.virus} -o {output.final_tree} > {log} 2>&1
        """

rule check_single_split_spectra:
    input:
        masked_tree="alt_reroots/pruned/{virus}_{reroot_type}_pruned_masked.pb.gz"
    output:
        split_report="alt_reroots/reports/{virus}_{reroot_type}_single_split_report.txt"
    threads:
        config["threads"]
    log:
        "alt_reroots/logs/{virus}_{reroot_type}_check_single_split_spectra.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium",
        #slurm_extra="--export=ALL",
    shell:
        """
        mkdir -p alt_reroots/reports
        python3 spectrumSplits/spectrumSplits.py --input_tree {input.masked_tree} --output_spectrum {output.split_report} --min_chi 100000 > {log} 2>&1
        """

'''
rule single_split_pca:
    input:
        expand("reports/{virus}_single_split_report.txt", virus=config["viruses"]), metadata=os.path.join(config["data_dir"], "../tree_metadata.tsv")
    output:
        #pca_plot is only produced by the commented-out PCA.py step below. leaving it
        #declared made snakemake fail the rule and delete the plot that did get made.
        better_pca_plot="reports/single_split_pca_better.png"
    log:
        "logs/single_split_pca.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium",
        #slurm_extra="--export=ALL",
    shell:
        """
        python3 scripts/combine_single_splits.py --reports-dir ./reports --output ./reports/combined_single_splits.txt > logs/combine_single_splits.log 2>&1
        python3 spectrumSplits/misc/PCA_single_split.py --input reports/combined_single_splits.txt --output {output.better_pca_plot} --metadata {input.metadata} --results reports/single_split_pca_coordinates.txt > logs/single_split_pca_coordinates.log 2>&1
        """
        #python3 spectrumSplits/misc/PCA.py --input reports/combined_single_splits.txt --output {output.pca_plot} > {log} 2>&1
'''

#dedup will be the essentially the same every time, but the trees are already separated out into difference 
#methods so it makes sense to run for each method separately.
rule dedup:
    input:
        masked_trees=lambda wildcards: [f"alt_reroots/pruned/{v}_{wildcards.reroot_type}_pruned_masked.pb.gz" for v in viruses]
        #masked_trees=lambda wildcards: glob.glob(f"alt_reroots/pruned/*_{wildcards.reroot_type}_pruned_masked.pb.gz")
    output:
        dedup_list="alt_reroots/data/{reroot_type}_dedup_list.txt"
    log:
        "alt_reroots/logs/{reroot_type}_dedup.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium"
    shell:
        """
        python3 viralUSherSpectra/dedup.py -i {input.masked_trees} -o {output.dedup_list} > {log} 2>&1
        """

'''
rule count_nt:
    input:
        fastas=lambda wildcards: os.path.join(config["alt_reroot_dir"], f"{wildcards.virus}/{FASTA_REF_NAMES[wildcards.reroot_type]}")
    output:
        baselines="alt_reroots/data/baselines.tsv"
    log:
        "alt_reroots/logs/baselines.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium"
    params:
        pattern= os.path.join(config["alt_reroot_dir"], f"{wildcards.virus}/*.fa")
    shell:
        """
        python3 viralUSherSpectra/count_nt.py --pattern "{params.pattern}" > {output.baselines} 2>&1 {log}
        """
'''

rule count_nt:
    #how do i confirm that all of these files are present 
    #input:
    #    fastas=[os.path.join(config["alt_reroot_dir"], v, FASTA_REF_NAMES[r]) for v in viruses for r in FASTA_REF_NAMES]
    output:
        baselines="alt_reroots/data/baselines.tsv"
    log:
        "alt_reroots/logs/baselines.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium"
    params:
        pattern=os.path.join(config["alt_reroot_dir"], "**", "*.fa")
    shell:
        """
        python3 viralUSherSpectra/count_nts.py --pattern "{params.pattern}" > {output.baselines} 2> {log}
        """

rule merge_data:
    input:
        split_report=lambda wildcards: [os.path.join("alt_reroots/reports", f"{v}_{wildcards.reroot_type}_single_split_report.txt") for v in viruses],
        dedup_lists= lambda wildcards: os.path.join("alt_reroots/data", f"{wildcards.reroot_type}_dedup_list.txt")
    #fix below
    output:
        merged_data="alt_reroots/data/{reroot_type}_merged_data.tsv"
    log:
        "alt_reroots/logs/merge_data_{reroot_type}.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium"
    shell:
        """
        python3 viralUSherSpectra/combine_split_reports.py --dedup {input.dedup_lists} --reports-dir alt_reroots/reports/ --output {output.merged_data} 2> {log}
        """

rule normalize_spectra:
    input:
        baselines="alt_reroots/data/baselines.tsv",
        dedup_lists="alt_reroots/data/{reroot_type}_dedup_list.txt",
        merged_data="alt_reroots/data/{reroot_type}_merged_data.tsv",
        #fastas=[os.path.join(config["alt_reroot_dir"], v, FASTA_REF_NAMES[r]) for v in viruses for r in FASTA_REF_NAMES]
    output:
        baselines="alt_reroots/data/{reroot_type}_baselines.tsv",
        normalized_spectra="alt_reroots/data/{reroot_type}_normalized_spectra.tsv"
    params:
        ref_sequence=lambda wildcards: FASTA_REF_NAMES[wildcards.reroot_type]
    log:
        "alt_reroots/logs/normalize_spectra_{reroot_type}.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium"
    shell:
        """
        mkdir -p alt_reroots/data
        awk -F'\t' 'NR==1 || $2=="{params.ref_sequence}"' alt_reroots/data/baselines.tsv > {output.baselines}
        python3 viralUSherSpectra/normalize_spectra.py -s {input.merged_data} -n {output.baselines} --spectra-key virus -o {output.normalized_spectra}
        """

rule spectra_pca:
    input:
        norm_spectra="alt_reroots/data/{reroot_type}_normalized_spectra.tsv",
        #baselines="alt_reroots/data/baselines.tsv",
        #dedup_lists="alt_reroots/data/{reroot_type}_dedup_list.txt",
        merged_data="alt_reroots/data/{reroot_type}_merged_data.tsv",
        #fastas=[os.path.join(config["alt_reroot_dir"], v, FASTA_REF_NAMES[r]) for v in viruses for r in FASTA_REF_NAMES]
    output:
        pca="alt_reroots/results/{reroot_type}_pca.png",
        html="alt_reroots/results/{reroot_type}_pca.html",
        merged="alt_reroots/results/{reroot_type}_merged_dataset.tsv"
    log:
        "alt_reroots/logs/spectra_pca_{reroot_type}.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium"
    shell:
        """
        mkdir -p alt_reroots/results
        python3 viralUSherSpectra/spectra_pca.py -s {input.norm_spectra} -b viralUSherSpectra/baltimore_classification.tsv  -o {output.pca} --html {output.html} --dump-merged {output.merged} --spectra-key virus
        """

rule plot_cosine:
    input:
        cosine=expand("alt_reroots/results/{virus}_cosine_distance.tsv", virus=viruses)
    output:
        plot="alt_reroots/results/rooting_cosine.png"
    log:
        "alt_reroots/logs/plot_cosine.log"
    shell:
        """
        python3 viralUSherSpectra/plot_rooting_cosine.py --inputs {input.cosine} --output {output.plot} 2> {log}
        """

rule spectra_cosine:
    input:
        norm_spectra=expand("alt_reroots/data/{reroot_type}_normalized_spectra.tsv", reroot_type=FASTA_REF_NAMES.keys()),
        #baselines="alt_reroots/data/baselines.tsv",
        #dedup_lists="alt_reroots/data/{reroot_type}_dedup_list.txt",
        #merged_data="alt_reroots/data/{reroot_type}_merged_data.tsv",
        #fastas=[os.path.join(config["alt_reroot_dir"], v, FASTA_REF_NAMES[r]) for v in viruses for r in FASTA_REF_NAMES]
    output:
        cosine="alt_reroots/results/{virus}_cosine_distance.tsv"
    log:
        "alt_reroots/logs/spectra_cosine_{virus}.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium"
    params:
        virus=lambda wildcards: wildcards.virus,
        methods=" ".join(FASTA_REF_NAMES.keys())
    shell:
        """
        python3 viralUSherSpectra/rooting_cosine.py --virus {params.virus} --methods {params.methods} --data-dir alt_reroots/data --output {output.cosine} 2> {log}
        """



'''       
rule check_multi_split_spectra:
    input:
        masked_tree="pruned/{virus}_pruned_masked.pb.gz"
    output:
        split_report="reports/{virus}_multi_split_report.txt",
        #declared so snakemake knows this rule creates it and runs check_bootstraps after.
        #note snakemake clears this directory before a rerun and on failure.
        bootstrap_dir=directory("bootstraps/{virus}"),
        chis="reports/{virus}_multi_split_report_chis.txt"
    params:
        bootstrap_splits=config["bootstrap_replicates"]
    threads:
        config["threads"]
    log:
        "logs/{virus}_check_multi_split_spectra.log"
    resources:
        mem_mb=4000,
        #HIV-1 is by far the largest tree here (~1.5M mutations, ~34k tips) and needs
        #roughly 54h for 1000 bootstrap replicates, well past the 12h medium cap.
        runtime=lambda wildcards: 10080 if wildcards.virus in LONG_RUNNING else 720,
        slurm_partition=lambda wildcards: "long" if wildcards.virus in LONG_RUNNING else "medium",
        #slurm_extra="--export=ALL",
    shell:
        """
        mkdir -p bootstraps
        mkdir -p bootstraps/{wildcards.virus}
        mkdir -p reports
        python3 spectrumSplits/spectrumSplits.py --input_tree {input.masked_tree} --output_spectrum {output.split_report} --bootstrap_splits {params.bootstrap_splits} --bootstrap_dir bootstraps/{wildcards.virus} --nthreads {threads} --calculate_min_chi --min_mutations 1000 > {log} 2>&1
        """
'''

'''
rule check_bootstraps:
    input:
        bootstrap_directory="bootstraps/{virus}", input_tree="pruned/{virus}_pruned_masked.pb.gz"
    output:
        bootstrap_report="reports/{virus}_bootstrap_report.tsv"
    params:
        bootstrap_splits=config["bootstrap_replicates"]
    threads:
        config["threads"]
    log:
        "logs/{virus}_check_bootstraps.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium",
        #slurm_extra="--export=ALL",
    shell:
        """
        mkdir -p reports
        python3 spectrumSplits/misc/process_bootstraps.py --bootstrap_directory {input.bootstrap_directory} --spectrum_file reports/{wildcards.virus}_multi_split_report.txt --output_file {output.bootstrap_report} --input_tree {input.input_tree} > {log} 2>&1
       """
'''

'''
rule summarize_bootstraps:
    input:
        bootstrap_reports=expand("reports/{virus}_bootstrap_report.tsv", virus=config["viruses"]),
        reportdir="reports"
    output:
        summary="reports/bootstrap_summary.tsv"
    log:
        "logs/summarize_bootstraps.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium",
        #slurm_extra="--export=ALL",
    shell:
        """
        mkdir -p reports
        python3 scripts/bootstrap_summary.py -r reports > {output.summary} 2> {log}
       """
'''

'''
rule visualize_splits:
    input:
        masked_tree="pruned/{virus}_pruned_masked.pb.gz", spectrum_file="reports/{virus}_multi_split_report.txt"
    output:
        metadata="visuals/{virus}_metadata.tsv", json="visuals/{virus}_metadata.json", split_viz="visuals/{virus}_split_visualization.jsonl.gz"
    log:
        "logs/{virus}_visualize_splits.log"
    resources:
        mem_mb=4000,
        runtime=720,
        slurm_partition="medium",
        #slurm_extra="--export=ALL",
    shell:
        """
        mkdir -p visuals
        python3 spectrumSplits/misc/annotate_nodes.py --spectrum_file {input.spectrum_file} --input_tree {input.masked_tree} --metadata_output {output.metadata}
        python3 scripts/create_json.py --metadata_file {output.metadata} --output_file {output.json}
        usher_to_taxonium --input {input.masked_tree} --output {output.split_viz}  --metadata {output.metadata}  -j {output.json} --columns SpectrumRoot,AC,AG,AT,CA,CG,CT,GA,GC,GT,TA,TC,TG > {log} 2>&1
        """
'''
'''   
rule split_parent_distance:
    input:
        reports=expand("reports/{virus}_multi_split_report.txt", virus=config["viruses"]),
        trees=expand("pruned/{virus}_pruned_masked.pb.gz", virus=config["viruses"])
    output:
        table="reports/split_parent_distance.tsv"
    params:
        pseudocount=0.5
    log:
        "logs/split_parent_distance.log"
    resources:
        mem_mb=4000,
        runtime=120,
        slurm_partition="medium",
    shell:
        """
        mkdir -p reports
        python3 scripts/split_parent_distance.py \
            --all \
            --reports reports \
            --trees pruned \
            --pseudocount {params.pseudocount} \
            --output {output.table} 2> {log}
        """
'''

