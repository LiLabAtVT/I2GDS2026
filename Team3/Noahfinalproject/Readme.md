The folder in this repository recreates the machine learning step in Figure 3 of 
Wang A, Gan Q, Xin Y, Deng Y, Han X, Lu Y. Cross-species dissection of saline-related genes by genetically deciphering a euryhaline microalga Chlorella sp. Nature Communications. 2026;17(1):1577.

# Research Question
This paper studies Chlorella Sp. MEM25, a euryhaline alga that can grow in salinity ranges of 0-105ppt with best growth found to be at 70ppt. The authors of this paper created a presence-absence matrix utilizing 39321 orthogroups across 46 species; the result was 138 families with strong ties to habitat selection split across 44 saltwater and 94 freshwater. These orthogroups were then utilized to create a Principal component analysis(PCA) 

## Research Question for this project
This Folder aims to recreate the PCA utilized within the paper. This folder more specifically aims to recreate the paper's most successful iteration of machine learning utilizing [Random Forest](https://link.springer.com/article/10.1023/A:1010933404324) and [Elastic Net](https://academic.oup.com/jrsssb/article/67/2/301/7109482). Within the paper, the combination of Random Forest and elastic net kept 138 gene families and reported a 97% accuracy. The PCA built on these families showed that their species of interest, Chlorella sp. MEM25 was the marine species with the closest relation to the freshwater cluster. 


This question has been broadly clustered into two stages
### Random forest only
Does Running Random Forest match the published lists from the paper?
### Random forest + Elastic Net
Does adding the author's second stage of elastic net match the 138 gene family model?

# Input data and downloads
All input data is public. Steps 1 and 2 download it

# Step 1 orthofinder dowload
| File | Contents | Used by |
| --- | --- | --- |
| Orthofinder46.zip -> Sequence Id's.txt, SpeciesIDs46.txt | geneID-> species index -> name | 3, 6, 11 |
| Orthogroup_sequence.tar.gz | all Orthogroups (very large file) | 3 |
| log_orthofinder.txt | run log(564,873 genes in 39321 orthogroups) | used for coding step 3 to check rebuilt matrix | 

as an aside the methods section menthioned they used Orthofinder 2.5.2 however log_orthofinder.txt comes from Orthofinder 2.5.4 both report 39321 orthogroups however.

# step 2 download paper supplamentary files
| File | Contents | Used by |
| --- | --- | --- |
| 	41467_2026_68287_MOESM3_ESM.xlsx | supplamentary data 1-20 data 4 contains species, phylum, and habitat. 7 contains the 138 orthogroups the author found. 8 contains 6124 families from a 60% cutoff method (less stringent method  | 4 uses data 4, 6 uses data 7 and 8, 7 uses data 7, 11 uses data 7 |
| 	41467_2026_68287_MOESM6_ESM.zip| source data. unzipped into source data | 3 |
| Sourcedata->surSigEXP-all.txt | authors machine learning input matrix | 3, 4, 5 |
| Sourcedata->species_group.txt | fresh/sea orthougroup labels | 4, 5|
| Sourcedata->model_results.txt | gene lists and accuracies of the 86 models | 6, 9 |

# processed data the pipeline makes and utilizes 
| File | Made by  | Contents | used by |
| --- | --- | --- | --- |
| species_metadata.tsv | 4 | cotains phylum, and habitat data | 5,6,7,9,10,11 |
|presence_absence_46species.tsv.gz | 5 | 46 species x ~39k orthogroups, 0,1 presence absence matrix | 6, 7,9,10,11 |
# pipeline
| Step | Script name |
| --- | --- |
| 0 | 00_setup_dirs.sh |
| 1 | 01_download_orthofinder.sh |
| 2 | 02_download_supplementary.sh |
| 3 | 03_build_and_verify_matrix.py |
| 4 | 04_species_labels.py |
| 5 | 05_random_forest.py and 05_random_forest.slurm |
| 6 | 06_compare_to_authors.py |
| 7 | 07_pca_and_figures.py |
| 8 | claude code documenting outputs no script |
| 9 | 09_stage2_rf_preselection.py and 09_stage2_rf_preselection.slurm |
| 10 | 	10_stage2_enet.R and 	10_stage2_enet.slurm |
| 11 | 	11_stage2_compare_and_figures.py |

## what each script does

### 0
makes nessesary folders 
### 1
downloads Figshare metadata then checks each fiels MD5

### 2
downloads supplamentery data and unzips data. this supplies species table, the authors feature list, and the exact ML matrix the authors used.

### 3

- Read every FASTA header
- Normalize gene ID's from OrthoFinder and maps them to species in SequenceID's.txt
- It was found that a large portion of orthofinders output contained unlabeled single genes so those were removed
matches species columns to an authors column to check for the correct downloaded data and output

### 4
finds all chlrophyta species data and writes a species table containing the 23 freshwater and 12 saltwater species

### 5
- Runs Random forest

- Input: surSigEXP-all.txt 

- Model: Random forest (default settings)

- Repeated stratified 5-fold CV x 10: important note that the author states that a "5-fold cross-validation method was employed" but not the exact method (stratified or repeated).

- Nested top-K curve: features ranked inside each training fold, then a new forest is trained on the top K

- Final importance Ranking: mean decrease in Gini(how mixed a group of species is) over 5 seeds x 2000 trees on all 36 species. 

- also records:

  - direction

  - stability

  - CV top 200 frequency:

  - whether Mem25 and C primus have each family:

  - permutation test: 200 label shuffles

  - Hyperparameter sensitivity: class weight x max_features

- Secondary run: the authors also have a 45-species approach using an outgroup

Huge note: neither the paper nor any of the data presented by the authors specify Rf settings, K rule(how many top ranked families to keep), or direction of importance(whether a kept orthogroup counts as being saltwater or freshwater).

### 6
- Checks how well Random Forest results agree with the paper's results
- Simple overlap checks run for data

### 7
- Creation of PCA for Random Forest data

- 3D, PC1 vs PC2, and PC1 v PC3

- Also contained here is a check for MEM25 to test the paper's claim that MEM25 is the closest saltwater alga related to freshwater algae.

### 9 (for simplicity will still be labeled script 9)
- writes label files and plain text copies of the author's lists
- Full-data ranking: claude decided to add the saline  freshwater and outgroup set into this one so new RF iteration
- Fold wise rankings: 50 new RF's one per training fold for cross validation

### 10

- Elastic net is a model that penalizes mixtures that do not fit guidelines. author states 0.6 mixture is the threshold for penalty
- Author does not state the level of penalty λ
  - Most likely why the results of this step were severely different
- alpha grid 0.1-0.9 compared with authors family count at each apha
- sensitivity of the primary ru

### 11
- each selection measured against the authors 138 model and RF only top 20 overlap
- provisionally annotates data
- Figures produced
  - PCA for each design, a-grid figure, accuracy figure

### helper scripts

| Script | What it does |
| --- | --- |
| env.sh | loads python modules and activates environment |
| env_stage2.sh | 2nv.sh + R4.4.2 installs glmnet into the environments R library |



# Manual inputs to change in scripts
| # | What | Where |
| --- | --- | --- |
| 1 | Project root path | the P= in each script |
| 2 | Slurm log path | # Sbatch -- output= |
| 3 | Slurm account | #Sbatch -- account |
| 4 | Software modules | module load lines if not using cluster |
# How my analysis differs from the author

the paper names the model families, 5-fold CV, and "batches of 50 genes" but doesnt give
- Random forest settings
- how many RF features go to elastic net
- the λ rule
- the folds or seeds
- which species and labels entered each model
- the PCA scaling

# figures

<img width="3000" height="1000" alt="pca_stage2_primary_chl36" src="https://github.com/user-attachments/assets/b76b960e-8e09-488c-ba88-8e45dd63b50a" />
<img width="1520" height="960" alt="accuracy_comparison" src="https://github.com/user-attachments/assets/fc2fdb25-0d7d-42b5-b629-660e5ebbaa6c" />
<img width="1440" height="840" alt="alpha_grid_counts" src="https://github.com/user-attachments/assets/3adda5c6-5c0e-4c88-89c6-aefbaa845dc1" />

# running just the PCA 

To run just the PCA, download all files from the inputdata directory.
The Python script also requires Python 3 with numpy, pandas, matplotlib, and scikit-learn dependencies.

env_stage2.sh takes care of creating the dependencies in a subcluster environment.

python -P run_final_pca.py


# References
Cross-species dissection of saline-related genes by genetically deciphering a euryhaline microalga Chlorella sp

- Wang, Aoqi. et al. Nature Communications 2026 17:1. 2026-01-13. DOI: 10.1038/s41467-026-68287-6.



- Sequences included in the comparative genomic and phylogenetic analysis of MEM25 Wang, Aq. DOI: 10.6084/m9.figshare.30811226.v1.

- Random Forests Breiman, Leo, Breiman, Leo. Machine Learning 2001 45:1. 2001/10. DOI: 10.1023/A:1010933404324.
- Regularization and Variable Selection Via the Elastic Net Zou, Hui, Hastie, Trevor. Journal of the Royal Statistical Society Series B: Statistical Methodology. 2005/04/01. DOI: 10.1111/j.1467-9868.2005.00503.x.
- Friedman, J. H., Hastie, T., & Tibshirani, R. (2010). Regularization Paths for Generalized Linear Models via Coordinate Descent. Journal of Statistical Software, 33(1), 1–22. https://doi.org/10.18637/jss.v033.i01
