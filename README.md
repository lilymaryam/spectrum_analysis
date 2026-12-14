# spectrumSplits analysis for viral_usher_trees
## Set Up 
This pipeline was run on a Linux HPC cluster. Snakemake and Slurm were used to distribute computing resources. 

usher was compiled with a conda local build v0.7.0. local build instructions explained here: https://usher-wiki.readthedocs.io/en/latest/Installation.html. 

conda environment was activated before running snakemake pipeline with slurm executor. `./envs/splits.yaml`

Need to download viral_usher_trees data. Git clone the github to a dir with sufficient space. Save the path to `viral_usher_trees/trees` in `data_dir` within `config.yaml`. 
Note that viral_usher_trees updates every month. Manually Git pull every month or automate data update. 

The viruses that will be run through the pipeline need to be listed in viruses in `config.yaml`. If new viruses are added to viral usher trees they must be added to `config.yaml`.

This codebase builds upon the code and analysis created by Russell Corbett-Detig in (spectrumSplits)[https://github.com/russcd/spectrumSplits]. I have copied relevant files from commit 74049f7. This is a clean copy. My spectrumSplits subdir contains scripts from this commit and modified for its own purposes. These files are no longer tracked to the original repo and are now a component of this repo and version controlled to this repository. 

## Data Processing and Analysis
These are the steps of the analysis explained. Data processing is all connected through a snakemake pipeline `analyze.smk` which is used to run everything consecutively. 
The command to run snakemake on the HPC cluster I used is `snakemake -s analyze.smk --executor slurm -j {number of jobs}` which will run all viruses in `config.yaml`. 

### Preprocessing 

#### Prune errant samples 
Within the pipeline analyze.smk, `spectrumSplits/qc/prune_mutation_sample_ratio.py` is used as in the original SARS-CoV-2 analysis. This code is very similar to the original codebase 
with 2 main exceptions:

The first is that the threshold calculated for mutation/leaf ratio is 3 standard deviations above the mean instead of 2 (np.mean(ratios) + np.std(ratios) * 3) because these datasets 
are much smaller than the SARS-CoV-2 dataset.

The second is that the script no longer prunes the tree within the code using bte. This has been moved to a subsequent snakemake rule which uses matUtils extract for pruning to protect 
the pipeline from pruning edge cases in bte. 

#### Mask aberrant mutations 
After sample pruning, check for mutation positions that occur frequently and non uniformly across the tree. This code is adapted from `spectrumSplits/qc/mask_site_splits.py` in 
https://github.com/russcd/spectrumSplits (the original spectrumSplits database). It was written for SARS-CoV-2 and the default parameters are not going to work on the smaller viral datasets. 

For this reason, `--calculate_min_mutations` `--calculate_max_chi` are additional flags that have been added to the script and should be flagged in the command for running  mutation masking: 
`python3 spectrumSplits/qc/mask_site_splits.py --input_tree {path to tree that has had errant samples pruned (previous step)}` 

These 2 flags will change the minimum number of mutations needed to inspect a node (minimum will never be lower than 10) and chi threshold used to identify nodes where spectra changes. 

### Call spectrumSplits 
After pruning and masking, spectrum splits may be called, however, the same issue persists where the original code makes assumptions about the dataset and hardcodes cutoffs. To adjust the 
algorithm to the datasets in viral_usher_trees  `--calculate_min_chi` must be called to overwrite default cutoff values intended for the 8M sample SARS-CoV-2 tree. `python3 spectrumSplits/spectrumSplits.py  --input_tree {path to processed tree} --output_spectrum {path to spectrum} --calculate_min_chi`. Current version of script has min_mutations set to 1000. 

#### Identify single mutation spectra of tree from root node
For each viral tree, the mutation spectra of the root node (representing the tree as a whole) is calculating, restricting subsequent splits. The purpose of this is to get a sense of each dataset as a whole. 
These overall spectra are compared to each other in a PCA (`spectrumSplits/misc/PCA_single_split.py`). 

##### Bootstraps
To examine the validity of the splits identified, bootstraps are highly recommended. I chose 1000. For some datasets, split identification will likely not be exact to the same node but similarity 
can be measured through jaccard similarity (spectra difference) and node distance. Bootstrap analysis is done with `/spectrumSplits/misc/process_bootstraps.py` which is highly similar to the original 
version found in https://github.com/russcd/spectrumSplits.






