# Source data

One folder per figure and one CSV per panel or group of panels, in UTF-8 with a header row. A missing value is an empty field. The numbers are the values that the figures draw. Some come from summary tables in which they were rounded (for example to one decimal), and they are given as drawn. `<figure>_values.csv` holds numbers that a figure prints in labels or titles, or that set its layout.

These files are licensed under CC BY 4.0 (see `LICENSE-DATA`).

## Keys used across files

Models trained in this work, named as in the weights table of the scpfn repository:

| Key | Model |
|---|---|
| `G1v2p` | scPFN: scPrior in its full configuration, with the gene-gene operator |
| `C1v2p` | scPFN without the gene-gene operator, scPrior in its full configuration |
| `C0` | scPFN without the gene-gene operator, scPrior in its base configuration |
| `c2b40k` | TabICLv2 + scPrior: TabICLv2 fine-tuned on scPrior |
| `k2b_l40k` | Kumo-L + scPrior: Kumo-L fine-tuned on scPrior |

Published models and baselines: `tabpfn35` TabPFN-3.5, `tabicl_v2` TabICLv2, `kumo_large` Kumo-L, `kumo_medium` Kumo-M, `kumo_small_ref` Kumo-S, `tabpfn_wide` TabPFN-Wide, `geneicl` GeneICL, `uce_33l` UCE, `tf_metazoa` and `tf_sapiens` TranscriptFormer Metazoa and Sapiens, `scimilarity` SCimilarity, `scconcept_170m` and `scconcept_30m` scConcept 170M and 30M, `scgpt` scGPT, `geneformer_v2` and `geneformer_v1` Geneformer V2 and V1, `scprint2` scPRINT-2, `lr` logistic regression, `knn` k-nearest neighbours, `celltypist` CellTypist, `singler` SingleR, `seurat` Seurat, `scanvi` scANVI, `sctop` scTOP, `lda_lowrank` low-rank LDA, `de` a differential-expression test on the support cells. In Extended Data Fig. 9b, `diag:lr_all` is logistic regression on all genes and `diag:lr_all_nosex` the same without sex-chromosome genes.

Core panels: `pbmc_l1` and `pbmc_l2`, PBMCs with coarse and fine cell-type labels; `zebra_dev` and `zebra_ood`, the human cortex atlas ZEBRA, development studies and held-out studies (the prefix names the atlas, not zebrafish); `kidney`, healthy human kidney.

Attribution: "one sweep" is scPFN's deletion attribution of every gene of a cell in one pass; the Supplementary Methods call it DS-LOO, and `dsloo_corrected_margin` (corrected DS-LOO, on the margin) is the variant that the figures show.

## Fig. 1

### `Fig1_values.csv`

Panel a. Layout of the figure. Panel a is an illustration that this repository does not include; its slot stays empty, and the panels below it are placed from its size. One row: one layout number, in millimetres.

| Column | Description |
|---|---|
| `key` | name of the number |
| `value` | the number |
| `description` | what the number is |

### `Fig1b_simulated_dataset.csv`

Panel b. One dataset simulated by scPrior, with its two-dimensional UMAP embedding. One row: one simulated cell.

| Column | Description |
|---|---|
| `cell_id` | cell identifier |
| `donor` | simulated donor (colours of the right map) |
| `cell_type` | simulated cell type (colours of the left map) |
| `study` | simulated study |
| `umap_1` | first UMAP coordinate (arbitrary units) |
| `umap_2` | second UMAP coordinate (arbitrary units) |

### `Fig1c_simulator_requirements.csv`

Panel c. Ten requirements of a prior for single-cell inference, and whether scPrior and five published simulators meet them natively: R1 to R9 from their documentation and source code, R10 (speed) from the throughput measured in panel d. One row: one requirement and one simulator.

| Column | Description |
|---|---|
| `requirement_id` | requirement, R1 to R10 |
| `requirement` | the requirement in words |
| `simulator` | simulator |
| `glyph` | verdict from the documentation and source code: ✓ native, ◐ partial, ✗ none, ? unknown from the documentation, ✗/? none or unknown |
| `cell_text` | the verdict with its reason |
| `drawn` | verdict drawn: ✓ native (filled circle), ◐ partial (half-filled circle), ✗ none (open circle); for R10 met when eight one-core workers generate datasets at least as fast as training consumed them in its final 16,000 updates |
| `basis` | what the drawn verdict rests on |

### `Fig1d_datasets_per_hour.csv`

Panel d. Seconds per simulated dataset of 16,384 cells and 8,192 genes on one CPU core, datasets per hour on one core and with 16 cores, and the datasets per hour that training of scPFN on one GPU consumed (shaded band). One row: one simulator.

| Column | Description |
|---|---|
| `tool` | simulator |
| `seconds` | seconds per dataset on one core, as printed beside the simulator; where measured, the median of three runs, rounded to 0.1 s (splatPop 0.01 s) |
| `kind` | measured, or extrapolated from smaller runs (open circle) |
| `capped` | True when the runs at this size stopped at the limit of 7,200 s |
| `per_h_one_core` | datasets per hour on one core, 3,600 / seconds (circles) |
| `per_h_16_cores` | datasets per hour with 16 cores (diamonds) |
| `kind_16` | measured, or bound (open diamond): 16 times the one-core value, an upper bound for simulators without an option to use several cores |
| `how_16` | how the 16 cores were used |
| `training_consumed_per_h_last_stage` | datasets per hour that training consumed in its final 16,000 updates (left edge of the shaded band) |
| `training_consumed_per_h_first_stage` | datasets per hour that training consumed in its first 40,000 updates (right edge of the shaded band) |

### `Fig1e_atlas_plausibility.csv`

Panel e. Atlas plausibility of simulated data against five held-out CELLxGENE atlases. Small points show atlases and large points the mean over atlases. One row: one simulator configuration and one held-out atlas.

| Column | Description |
|---|---|
| `mode` | simulator configuration: scprior_full and scprior_base are scPrior in its full and base configuration; splat_default, splatpop_default, symsim_default and sergio_default are published simulators with default parameters; splat_estimate and scdesign3_fit are fitted to one atlas |
| `name` | label in the panel |
| `atlas` | CELLxGENE dataset id of the held-out atlas |
| `fitted_on` | CELLxGENE dataset id of the atlas that the simulator was fitted to (empty: not fitted) |
| `genes` | number of random genes compared (SERGIO 1,200, the others 2,048) |
| `n_datasets` | number of simulated datasets compared with the atlas |
| `c2st_auroc_mean` | classifier two-sample AUROC between simulated and atlas cells, mean over the compared datasets (0.5 = indistinguishable, 1 = fully separable) |
| `knn_recall_mean` | nearest-neighbour recall, mean over the compared datasets (0 to 1, higher = closer to the atlas) |
| `ks_log_libsize_mean` | Kolmogorov-Smirnov distance between the distributions of log library size, mean over the compared datasets (0 to 1, lower = closer) |

### `Fig1e_reference_levels.csv`

Panel e. Reference levels of the three metrics of panel e for each held-out atlas: two halves of the same atlas (solid line) and Poisson resamples of the atlas (dashed line). The lines are drawn at the mean over the five atlases. One row: one reference and one held-out atlas.

| Column | Description |
|---|---|
| `mode` | reference: anchor_ceiling_real_halves compares two halves of the atlas, anchor_floor_poisson compares Poisson resamples of the atlas with the atlas |
| `name` | label in the legend of the panel |
| `atlas` | CELLxGENE dataset id of the held-out atlas |
| `genes` | number of random genes compared |
| `n_datasets` | number of comparisons averaged (one split into halves, ten Poisson resamples) |
| `c2st_auroc_mean` | classifier two-sample AUROC between simulated and atlas cells, mean over the compared datasets (0.5 = indistinguishable, 1 = fully separable) |
| `knn_recall_mean` | nearest-neighbour recall, mean over the compared datasets (0 to 1, higher = closer to the atlas) |
| `ks_log_libsize_mean` | Kolmogorov-Smirnov distance between the distributions of log library size, mean over the compared datasets (0 to 1, lower = closer) |

### `Fig1f_held_out_atlas_map.csv`

Panel f. Cells of the held-out atlas with the median classifier AUROC of scPrior in its full configuration (panel e), and simulated cells, on the first two principal components of per-cell features without gene identities (2,048 random genes). Each simulator contributes a random sample of as many cells as the atlas shows. One row: one drawn cell, in drawing order.

| Column | Description |
|---|---|
| `mode` | real_atlas (the held-out atlas, grey), scprior_full (scPrior in its full configuration), splat_default (Splat with default parameters) or scdesign3_fit (scDesign3 fitted to one atlas) |
| `atlas` | CELLxGENE dataset id of the held-out atlas (empty for simulated cells) |
| `dataset` | half of the atlas (half_a, half_b), or simulated dataset, that the cell comes from: scPrior datasets are named by their random seed (root...), Splat and scDesign3 datasets by their replicate (rep01, rep.rep01) |
| `cell` | index of the cell within its dataset |
| `pc1` | first principal component (arbitrary units) |
| `pc2` | second principal component (arbitrary units) |

## Fig. 2

### `Fig2_values.csv`

Panel labels. Numbers that the figure prints in its legend and titles. One row: one number that the figure prints in a label or title.

| Column | Description |
|---|---|
| `key` | name of the number |
| `value` | the number |
| `description` | what the number is |

### `Fig2ab_mean_balanced_accuracy.csv`

Panel a, b. Mean balanced accuracy over tasks of scPFN and of released and prior-trained general-purpose PFNs, per number of labelled cells per class. S3 means use the five support draws that every model ran. One row: one task set, model and number of labelled cells per class.

| Column | Description |
|---|---|
| `scope` | task set: s1, cross-study human cell typing (S1); s3, cell typing across species (S3); unseen, the four S3 tasks from species that no foundation model has seen (panel b) |
| `model` | model key (G1v2p is scPFN; c2b40k and k2b_l40k are TabICLv2 and Kumo-L after fine-tuning on scPrior) |
| `name` | model name |
| `view` | genes the model reads: all, all genes; hvg2000, 2,000 highly variable genes |
| `budget` | labelled cells per class |
| `mean_ba` | mean balanced accuracy over tasks (%) |

### `Fig2c_kumo_s_fine_tuning.csv`

Panel c. Change in balanced accuracy of Kumo-S after fine-tuning on scPrior tasks or on generic synthetic tables, relative to the released model, on a subset of S1. One row: one fine-tuning arm and number of labelled cells per class.

| Column | Description |
|---|---|
| `arm` | fine-tuning arm: all_tasks, all scPrior tasks; l, cell-type and donor-identity tasks only; d, difficulty-matched tasks; g, generic synthetic tables |
| `name` | label in the panel |
| `updates` | fine-tuning updates |
| `budget` | labelled cells per class |
| `estimate` | mean over tasks of the change in balanced accuracy against released Kumo-S (percentage points) |
| `lo` | lower bound of the 95 % cluster-bootstrap interval over query collections (percentage points) |
| `hi` | upper bound of the 95 % cluster-bootstrap interval over query collections (percentage points) |
| `n_tasks` | number of S1 tasks in the subset |

### `Fig2d_full_vs_base_configuration.csv`

Panel d. The prior within scPFN: matched variants without the gene-gene operator, finished in the full or the base configuration of scPrior, compared per number of labelled cells per class. One row: one task set (or core panel) and number of labelled cells per class.

| Column | Description |
|---|---|
| `scope` | task set: s1, S1; s3_subset, the S3 subset; core, the core panels |
| `panel` | core panel: pbmc_l1, PBMC coarse; pbmc_l2, PBMC fine; zebra_dev, cortex development; zebra_ood, cortex held-out studies (empty for S1 and the S3 subset) |
| `budget` | labelled cells per class |
| `estimate` | mean paired difference in balanced accuracy, full minus base configuration (percentage points) |
| `lo` | lower bound of the 95 % interval (percentage points) |
| `hi` | upper bound of the 95 % interval (percentage points) |
| `interval` | kind of interval: cluster bootstrap over query collections (S1, S3 subset), t interval over 20 support draws (core panels) |

### `Fig2e_prior_trained_vs_best_other.csv`

Panel e. All comparisons between the models trained on the prior (scPFN, TabICLv2 + scPrior, Kumo-L + scPrior) and the best other model, by task family and labelled cells or donors per class. The benchmark comprises the suites S1 to S4. One row: one comparison (one die).

| Column | Description |
|---|---|
| `column` | column of the die, 0 to 17 from left to right (task family) |
| `row` | row of the die, 0 to 4 from top to bottom (labelled cells or donors per class) |
| `group` | group of task families (bracket below the dice) |
| `family` | task family (column label) |
| `labelled` | labelled cells or donors per class (row label) |
| `tasks` | number of tasks in the comparison |
| `verdict` | verdict for the best model trained on the prior against the best other model (face colour of the die): ahead or behind (95 % interval of the paired difference above or below zero), level (interval including zero) or no interval (a single query collection) |
| `verdict_seen_set_aside` | the same verdict with foundation models that saw the query cells set aside (corner of the die, drawn where it differs) |
| `best_prior_model` | best model trained on the prior in this comparison |
| `best_other_model` | best other model in this comparison |
| `estimate` | paired difference, best model trained on the prior minus best other model, in percentage points of balanced accuracy (for the Alzheimer's cohort, of donor AUROC × 100) |
| `ci95_lo` | lower bound of the 95 % interval of the paired difference (empty: no interval) |
| `ci95_hi` | upper bound of the 95 % interval of the paired difference (empty: no interval) |
| `G1v2p_verdict` | verdict of scPFN against the best other model (pip: filled when ahead, open when level, none when behind or without interval) |
| `G1v2p_estimate` | paired difference, scPFN minus the best other model, in the unit of estimate |
| `G1v2p_lo` | lower bound of the 95 % interval of the paired difference of scPFN |
| `G1v2p_hi` | upper bound of the 95 % interval of the paired difference of scPFN |
| `c2b40k_verdict` | verdict of TabICLv2 + scPrior against the best other model (pip: filled when ahead, open when level, none when behind or without interval) |
| `c2b40k_estimate` | paired difference, TabICLv2 + scPrior minus the best other model, in the unit of estimate |
| `c2b40k_lo` | lower bound of the 95 % interval of the paired difference of TabICLv2 + scPrior |
| `c2b40k_hi` | upper bound of the 95 % interval of the paired difference of TabICLv2 + scPrior |
| `k2b_l40k_verdict` | verdict of Kumo-L + scPrior against the best other model (pip: filled when ahead, open when level, none when behind or without interval) |
| `k2b_l40k_estimate` | paired difference, Kumo-L + scPrior minus the best other model, in the unit of estimate |
| `k2b_l40k_lo` | lower bound of the 95 % interval of the paired difference of Kumo-L + scPrior |
| `k2b_l40k_hi` | upper bound of the 95 % interval of the paired difference of Kumo-L + scPrior |

## Fig. 3

### `Fig3a_s1_paired_differences.csv`

Panel a. scPFN minus each single-cell foundation model in balanced accuracy on S1 (cross-study human cell typing), paired over tasks, per number of labelled cells per class. One row: one foundation model and number of labelled cells per class.

| Column | Description |
|---|---|
| `model` | model key (display names in scpfn_figures/style.py, NAMES) |
| `name` | model name as printed |
| `budget` | labelled cells per class (1, 10 or 100) |
| `estimate` | mean over tasks of scPFN minus the model in balanced accuracy (percentage points) |
| `lo` | lower bound of the 95% cluster-bootstrap interval over query collections (percentage points) |
| `hi` | upper bound of the 95% cluster-bootstrap interval over query collections (percentage points) |
| `n_tasks` | number of S1 tasks in the comparison |
| `n_collections` | number of query collections, the clusters of the bootstrap |
| `seen_tasks` | number of these tasks whose query cells the model saw in pretraining (grey where above 0) |

### `Fig3b_s3_paired_differences_by_species_group.csv`

Panel b. scPFN minus each single-cell foundation model in balanced accuracy on S3 (cell typing across species) by species group, paired over the tasks each model could be applied to. One row: one species group, foundation model and number of labelled cells per class.

| Column | Description |
|---|---|
| `group` | species group: all (all tasks), vertebrate, invertebrate_or_plant, cross_species (support and query from different species) or unseen_by_all (species that no foundation model was trained on) |
| `model` | model key (display names in scpfn_figures/style.py, NAMES) |
| `name` | model name as printed |
| `budget` | labelled cells per class (1, 10 or 100) |
| `estimate` | mean over tasks of scPFN minus the model in balanced accuracy (percentage points) |
| `lo` | lower bound of the 95% cluster-bootstrap interval over query collections (percentage points); bold where the interval excludes 0 |
| `hi` | upper bound of the 95% cluster-bootstrap interval over query collections (percentage points) |
| `n_tasks` | number of tasks of the group in the comparison |
| `n_collections` | number of query collections, the clusters of the bootstrap |
| `seen_tasks` | number of these tasks whose query cells the model saw in pretraining (grey where above 0) |

### `Fig3c_exposure_and_applicability.csv`

Panel c. Pretraining exposure on S1, applicability on S3 and on the species that no foundation model has seen, and cell-type supervision of each single-cell foundation model. One row: one foundation model.

| Column | Description |
|---|---|
| `model` | model key (display names in scpfn_figures/style.py, NAMES) |
| `name` | model name as printed |
| `s1_seen_tasks` | number of S1 tasks whose query cells the model saw in pretraining |
| `s1_tasks` | number of S1 tasks |
| `s3_applicable_tasks` | number of S3 tasks that the model could be applied to |
| `s3_tasks` | number of S3 tasks |
| `unseen_species_applicable_tasks` | number of S3 tasks from species that no foundation model has seen that the model could be applied to |
| `unseen_species_tasks` | number of S3 tasks from species that no foundation model has seen |
| `cell_type_labels_in_pretraining` | True for the model trained with cell-type labels (dot) |

### `Fig3d_s4_paired_differences.csv`

Panel d. scPFN minus each foundation model, general-purpose PFN and classical model on the S4 task families beyond cell type, paired over tasks. One row: one task family, number of labelled donors or cells per class, and model.

| Column | Description |
|---|---|
| `family` | task family: disease, age (age group), sex_masked (sex with the sex-chromosome genes masked), perturbation (perturbation identity) or stage (zebrafish developmental stage) |
| `level` | labelled donors per class (k2, k4, k8: 2, 4 or 8 donors) or labelled cells per class (b1, b10, b100: 1, 10 or 100 cells) |
| `model` | model key (display names in scpfn_figures/style.py, NAMES) |
| `name` | model name as printed |
| `estimate` | mean over tasks of scPFN minus the model: donor AUROC x 100 for disease, age and sex, balanced accuracy in percentage points for perturbation and stage |
| `lo` | lower bound of the 95% cluster-bootstrap interval over query collections (unit of estimate); empty with a single query collection |
| `hi` | upper bound of the 95% cluster-bootstrap interval over query collections (unit of estimate); empty with a single query collection |
| `n_tasks` | number of tasks in the comparison |
| `n_clusters` | number of query collections, the clusters of the bootstrap (bold only with at least 3) |
| `seen_tasks` | number of these tasks whose query cells the model saw in pretraining (grey where above 0) |

### `Fig3_values.csv`

Panel labels. Numbers that Fig. 3 prints in labels: the task counts in the headers of panel b. One row: one number that the figure prints in a label or title.

| Column | Description |
|---|---|
| `key` | name of the number |
| `value` | the number |
| `description` | what the number is |

## Fig. 4

### `Fig4b_explanation_time_and_agreement.csv`

Panel b. Seconds to explain one cell over every gene of the model's input on one GPU, and agreement with the model's own exact gene deletion. One row: one model and explanation method (the figure orders them by time).

| Column | Description |
|---|---|
| `model` | model key (display names in scpfn_figures/style.py, NAMES) |
| `method` | explanation method. dsloo_corrected_margin: scPFN in one sweep (DS-LOO, with corrections for read depth and the detected-gene fraction); gxi_margin: gradient x input; ig64_margin: integrated gradients with 64 steps; exact_deletion_all_genes_extrapolated: exact deletion of every input gene; exact_query_gene_deletion_margin: exact query-gene deletion; kernelshap_margin: KernelSHAP; permutation_margin: permutation importance; insilico_deletion_margin: in silico deletion of the task's genes by the foundation model. Each explains the margin between the two initially highest-scoring classes |
| `label` | row label as printed |
| `seconds_per_cell` | median seconds to explain one cell over all input genes on one GPU (s) |
| `rho_cell_vs_exact_deletion` | median per-cell Spearman correlation with the model's own exact gene deletion; 1 where the method is that deletion |
| `exact_by_construction` | True where the method is the model's own exact deletion (printed as exact) |
| `time_extrapolated` | True where the time is extrapolated from the measured time per gene (open symbol) |

### `Fig4c_pbmc_query_map.csv`

Panel c. PBMC query cells of the coarse-label task with 100 labelled cells per class on RNA-derived UMAP coordinates, with reference label and scPFN prediction. One row: one query cell.

| Column | Description |
|---|---|
| `obs_id` | cell barcode in the public dataset (with the dataset's lane or sample prefix) |
| `umap1` | first UMAP coordinate, fitted without labels on the support and query cells of the task (arbitrary units) |
| `umap2` | second UMAP coordinate (arbitrary units) |
| `true_label` | reference label (coarse PBMC class) |
| `predicted_label` | label predicted by scPFN |
| `correct` | True where the prediction equals the reference label; the balanced accuracy printed below the map is the mean over reference labels of the fraction of correct cells, in per cent |

### `Fig4d_pbmc_marker_matrix.csv`

Panel d. Canonical PBMC markers per class: expression and detection in the labelled support cells of the task in c, and scPFN attribution. One row: one class and gene.

| Column | Description |
|---|---|
| `class_label` | PBMC class |
| `gene` | marker gene |
| `mean_log_expression` | mean expression in the support cells of the class (log1p counts per 10,000) |
| `detected_fraction` | fraction of the support cells of the class in which the gene is detected |
| `dsloo_corr_margin` | scPFN attribution of the gene: one-sweep deletion effect on the margin (corrected DS-LOO; positive where the gene supports the predicted class), mean over the explained query cells of the class |

### `Fig4e_ground_truth_recovery.csv`

Panel e. Recovery of genes with known ground truth by each explanation, as average precision, over all genes and over the genes that foundation models read. One row: one gene family, gene set, model and explanation method.

| Column | Description |
|---|---|
| `family` | genes with known ground truth: isg (interferon-stimulated genes after interferon-beta stimulation) or sex (sex-chromosome genes in sex prediction without masking) |
| `universe` | genes ranked: all (all genes) or fm_genes (the genes that foundation models read) |
| `model` | model key (display names in scpfn_figures/style.py, NAMES); de is the differential-expression reference |
| `method` | explanation method. dsloo_corrected_margin: scPFN in one sweep (DS-LOO, with corrections for read depth and the detected-gene fraction); gxi_margin: gradient x input; ig64_margin: integrated gradients with 64 steps; exact_deletion_all_genes_extrapolated: exact deletion of every input gene; exact_query_gene_deletion_margin: exact query-gene deletion; kernelshap_margin: KernelSHAP; permutation_margin: permutation importance; insilico_deletion_margin: in silico deletion of the task's genes by the foundation model. Each explains the margin between the two initially highest-scoring classes. support_wilcoxon_max_abs_z: differential-expression ranking on the support cells (Wilcoxon test, genes ranked by the largest absolute z-score) |
| `label` | row label as printed (its line break as a space) |
| `mean_ap` | average precision of the known genes in the ranking, mean over tasks |
| `random_ap` | average precision of a random ranking, the prevalence of the known genes (dashed line) |

## Fig. 5

### `Fig5a_gene_recovery.csv`

Panel a. ROSMAP, CERAD 1 versus 4: recovery of the genes that a pseudobulk analysis of the full atlas found higher in definite Alzheimer's disease, by the attribution ranking of scPFN and by the class-mean difference of the labelled donors. One row: one point of a curve, or one marker, for one cell type and ranking.

| Column | Description |
|---|---|
| `cell_type` | cell type of the task (micro: microglia; l23it: L2/3 intratelencephalic neurons; oligo: oligodendrocytes) |
| `ranking` | scpfn: scPFN's attributions on the benchmark cases, mean over ten splits (solid line); support_mean_difference: the class-mean difference of log-normalized expression of the labelled donors, mean over ten splits (dashed line); scpfn_permuted: scPFN with permuted support labels, 8 donors per class, mean over ten splits (open circle); scpfn_cohort: every ROSMAP donor explained once by five-fold cross-fitting, mean over the cross-fitting repeats (three for microglia, one otherwise; filled square); scpfn_cohort_permuted: the cohort with permuted support labels, microglia, one repeat (open square) |
| `donors_per_class` | labelled donors per class in the support; all, the cohort-scale analysis |
| `x_log2_donors` | x position: log2 of the donors per class; the cohort is placed at log2(300) and labelled all; permuted-label markers are shifted right by 0.25 |
| `ap_up` | average precision of the genes higher in Alzheimer's disease in the ranking, averaged over splits or repeats as given under ranking |
| `null_up` | the same for random genes of matched detection, expression and variation (median over permutations of the reference labels within bins) |
| `recovery` | plotted value: ap_up divided by null_up; for the cohort, the mean over the repeats of the per-repeat ratio |

### `Fig5b_donor_auroc.csv`

Panel b. ROSMAP, CERAD 1 versus 4: donor AUROC of the predictions whose attributions panel a scores. One row: one point of a curve, or one marker, for one cell type.

| Column | Description |
|---|---|
| `cell_type` | cell type of the task (micro: microglia; l23it: L2/3 intratelencephalic neurons; oligo: oligodendrocytes) |
| `predictions` | scpfn: scPFN on the benchmark cases (mean over ten splits; line); scpfn_cohort: every ROSMAP donor predicted once by five-fold cross-fitting, mean over the cross-fitting repeats (three for microglia, one otherwise; filled square); scpfn_cohort_permuted: the cohort with permuted support labels, microglia, one repeat (open square) |
| `donors_per_class` | labelled donors per class in the support; all, the cohort-scale analysis |
| `x_log2_donors` | x position: log2 of the donors per class; the cohort is placed at log2(300) and labelled all; the permuted-label marker is shifted right by 0.25 |
| `auroc` | donor AUROC (0 to 1) |

### `Fig5c_gene_ranks.csv`

Panel c. ROSMAP, CERAD 1 versus 4, microglia: rank of microglial genes of the atlas analysis in the attributions of scPFN. One row: one point of a curve, or one marker, for one gene.

| Column | Description |
|---|---|
| `gene` | gene symbol |
| `side` | ad: rank on the side of the disease (genes higher in CERAD 1; solid line); nonad: rank on the side of its absence (the homeostatic gene LPAR6; dashed line) |
| `source` | benchmark: benchmark cases, median over ten splits (line); benchmark, permuted labels: supports with permuted labels, 8 donors per class (open circle); cohort: every ROSMAP donor explained once by five-fold cross-fitting, first repeat (square); Mount Sinai donors, ROSMAP supports: Mount Sinai donors classified with ROSMAP supports (diamond) |
| `donors_per_class` | labelled donors per class in the support; all, the cohort-scale analysis |
| `x_log2_donors` | x position: log2 of the donors per class; the cohort is placed at log2(300) and labelled all; permuted-label markers are shifted right by 0.25 and Mount Sinai markers by 0.35 |
| `median_rank` | rank among the microglial genes (1 = top); median over the splits for the benchmark rows, the rank itself for the cohort and Mount Sinai rows |

### `Fig5d_supertype_margins.csv`

Panel d. Cohort scale, microglia, CERAD 1 versus 4: median margin of single nuclei towards CERAD 1 by microglial supertype of the atlas annotation, for ROSMAP donors (cross-fitted) and Mount Sinai donors classified with ROSMAP supports. One row: one supertype in one brain bank.

| Column | Description |
|---|---|
| `bank` | brain bank: ROSMAP, or Mount Sinai (donors classified with ROSMAP supports) |
| `supertype` | microglial supertype of the atlas annotation |
| `median_margin_cerad1` | median margin towards CERAD 1 of the nuclei of CERAD 1 donors (positive: called towards CERAD 1; teal) |
| `median_margin_cerad4` | median margin towards CERAD 1 of the nuclei of CERAD 4 donors (grey) |
| `n_nuclei_cerad1` | nuclei of CERAD 1 donors in the supertype |
| `n_nuclei_cerad4` | nuclei of CERAD 4 donors in the supertype |
| `share_nuclei_cerad1` | share of the supertype's nuclei that come from CERAD 1 donors |
| `q` | false discovery rate of the Mann–Whitney test comparing the margins of nuclei of CERAD 1 and CERAD 4 donors (Benjamini–Hochberg over the eight supertypes of the annotation) |

### `Fig5e_braak_fraction.csv`

Panel e. Cohort scale, microglia, CERAD 1 versus 4: fraction of a donor's microglial nuclei called towards CERAD 1 against Braak stage, by class and brain bank (stages with at least five donors). One row: one Braak stage of one class in one brain bank.

| Column | Description |
|---|---|
| `bank` | brain bank: ROSMAP (filled circles, solid line) or Mount Sinai (donors classified with ROSMAP supports; open diamonds, dashed line) |
| `cerad` | class of the donors: CERAD 1 (teal) or CERAD 4 (grey) |
| `braak` | Braak stage (0 to 6) |
| `mean_fraction` | mean over donors of the fraction of the donor's scored nuclei with a positive margin towards CERAD 1 |
| `sem` | standard error of that mean (error bar) |
| `n_donors` | donors |

### `Fig5f_resilience_summary.csv`

Panel f. Cohort scale, microglia, CERAD 1–2 versus 3–4 supports: donor evidence among donors with CERAD 1–2 and Braak stage IV or higher, without cognitive impairment (ROSMAP NCI; Mount Sinai, clinical dementia rating 0) or with Alzheimer's dementia (ROSMAP AD; Mount Sinai, clinical dementia rating at least 1). Summary of the box plots. One row: one group of donors in one brain bank.

| Column | Description |
|---|---|
| `bank` | brain bank: ROSMAP, or Mount Sinai (donors classified with ROSMAP supports) |
| `group` | donor group: cognitively unimpaired (NCI in ROSMAP, clinical dementia rating 0 in Mount Sinai) or dementia (Alzheimer's dementia in ROSMAP, clinical dementia rating at least 1 in Mount Sinai) |
| `n_donors` | donors |
| `median` | median donor evidence (box centre) |
| `q25` | first quartile of the donor evidence (box edge) |
| `q75` | third quartile of the donor evidence (box edge) |

### `Fig5f_donor_scores.csv`

Panel f. Cohort scale, microglia, CERAD 1–2 versus 3–4 supports: donor evidence among donors with CERAD 1–2 and Braak stage IV or higher, without cognitive impairment (ROSMAP NCI; Mount Sinai, clinical dementia rating 0) or with Alzheimer's dementia (ROSMAP AD; Mount Sinai, clinical dementia rating at least 1). The donors behind the box plots and points, in the order of drawing. One row: one donor.

| Column | Description |
|---|---|
| `bank` | brain bank: ROSMAP, or Mount Sinai (donors classified with ROSMAP supports) |
| `group` | donor group: cognitively unimpaired (NCI in ROSMAP, clinical dementia rating 0 in Mount Sinai) or dementia (Alzheimer's dementia in ROSMAP, clinical dementia rating at least 1 in Mount Sinai) |
| `donor_score` | donor evidence: mean predicted probability of CERAD 1–2 over the donor's scored nuclei |

### `Fig5g_sciplex_recovery.csv`

Panel g. sci-Plex3: recovery of the 100 genes that changed most in held-out cells of the same drug at a tenth of the dose (against vehicle), for the drugs with a measurable response. One row: one ranking for one drug in one cell line.

| Column | Description |
|---|---|
| `line` | cell line |
| `drug` | drug |
| `mechanism` | mechanism of action of the drug |
| `method` | ranking: scpfn_ovr, scPFN's one-sweep attributions of the drug's cells; k2b_ovr, exact deletion in Kumo-L + scPrior; support_wilcoxon, a differential-expression test (Wilcoxon) on the support cells; mean_expression, mean expression; random_genes, a random ranking (tick) |
| `ap` | average precision of the response genes in the ranking; for random_genes, the share of response genes among the ranked genes, which a random ranking reaches on average |

### `Fig5h_crispri_recovery.csv`

Panel h. CRISPR interference in four screens: recovery of the depleted target and of the downstream response (genes that changed in held-out cells of the same target, without the target), mean over classes, screens and three support draws. One row: one ranking for one recovery task.

| Column | Description |
|---|---|
| `group` | what is recovered: Target, the depleted target gene; Downstream, the downstream response; Downstream, target masked, the downstream response with the target removed from the input |
| `method` | ranking: scpfn_zero, scPFN's one-sweep attributions by deletion; scpfn_knockin, the same by knock-in (each gene replaced by its value in the other classes); k2b_exact, exact deletion in Kumo-L + scPrior; support_wilcoxon, a differential-expression test (Wilcoxon) on the support cells; mean_expression, mean expression; depletion, genes ranked by their reduction in the query cells, using the query labels; random_genes, a random ranking (dashed line) |
| `value` | average precision; for random_genes, the share of positives among the ranked genes, which a random ranking reaches on average |

## Extended Data Fig. 1

### `ExtendedDataFig1a_simulator_stages.csv`

Panel a. The stages of scPrior that the schematic draws, with the specification of each component. One row: one component of a stage.

| Column | Description |
|---|---|
| `stage` | experiment design (drawn once per dataset); cells (sampled for every cell); package only (capabilities of the package that the trained prior does not use) |
| `component` | component of the stage |
| `specification` | what the component does |
| `full_configuration_only` | True for the components that are new or stronger in the full configuration of scPrior than in its base configuration (dot in the figure) |

### `ExtendedDataFig1b_mechanism_icons_toy.csv`

Panel b. Toy values of the three icons for the mechanisms that encode a class (illustrations, not simulator output). One row: one cell of an icon.

| Column | Description |
|---|---|
| `mechanism` | icon: mean programs (classes x genes); intermittent markers (cells of two classes x genes, six cells per class); signed covariance, class 1 and class 2 (one point per cell) |
| `row` | row of the icon: class (mean programs) or cell (the other icons), from 0 |
| `column` | column of the icon: gene, from 0; for signed covariance 0 and 1 are the two gene programs (x and y) |
| `value` | toy value: colour intensity from 0 to 100 (mean programs, intermittent markers) or position on a standard-normal scale (signed covariance; the drawing clips at 2.6 in absolute value) |

### `ExtendedDataFig1c_task_construction.csv`

Panel c. How scPrior turns a simulated dataset into training tasks. One row: one step of the task construction.

| Column | Description |
|---|---|
| `step` | step |
| `specification` | what the step does, with its probabilities and ranges |

### `ExtendedDataFig1d_network_blocks.csv`

Panel d. The blocks of scPFN in the order of the forward pass, with output shapes and learned parameters; together they hold the parameters of scPFN without the gene–gene operator. One row: one block.

| Column | Description |
|---|---|
| `stage` | stage of the network: 1, summarize each class; 2, compare query and class summaries gene by gene; 3, score the class |
| `block` | name of the block |
| `kind` | computed (no parameters), learned MLP or learned attention |
| `operation` | what the block computes |
| `output_shape` | shape of the output: N support cells, G genes, C classes, k summaries per class, Q query cells; a \| b, with count or log-normalized input |
| `learned_parameters` | learned parameters of the block |

### `ExtendedDataFig1e_gene_gene_operator.csv`

Panel e. The gene–gene operator: its fit to the support cells, its two learned paths into the network and its gate; with the blocks of panel d they hold the parameters of scPFN. One row: one part of the operator.

| Column | Description |
|---|---|
| `component` | part of the operator |
| `description` | what the part does |
| `learned_parameters` | learned parameters of the part |

### `ExtendedDataFig1acde_glyph_toy_values.csv`

Panel a, c, d, e. Toy values behind the small glyphs of the schematic (illustrations, not simulator output or model activations); ed1_data.tex holds them as drawn, rounded. One row: one cell of a glyph.

| Column | Description |
|---|---|
| `glyph` | glyph. Panel a: CNT, the simulated dataset (cells x genes); PROFILE, the expression profile; COUNTROW, the counts of one cell; SHIFT, the nuisance shifts (rows study, batch and donor; columns genes); WALK, the ageing walks of three donors (columns time steps); USAGE, the usage of three shared programs by four donors. Panel c: DSET, the simulated dataset (donor x cell-type blocks); TS and TQ, the support and query cells of a training task; PERM, the kept genes in their new order. Panel d: XS and XQ, support and query cells; SA and SB, the class summaries of classes 1 and 2; REL, the relation features of one query cell and one class summary (rows: query, summary, product / 100, absolute difference, gene statistics; the fifth row is not drawn). Panel e: MUA and MUB, the class means; WQ, the whitened difference of the query to class 2; SIGMA, the pooled covariance (absolute values) |
| `row` | row of the glyph, from 0 |
| `column` | column of the glyph, from 0 |
| `value` | toy value: colour intensity from 0 to 100, except SHIFT and WQ (signed, -100 to 100; the sign selects the colour), WALK (height, -1 to 1), USAGE (share of the program in the donor's usage), COUNTROW (count) and PERM (index of the kept gene, 0 to 7, at each position) |

## Extended Data Fig. 2

### `ExtendedDataFig2a_plausibility_statistics.csv`

Panel a. Nine plausibility statistics for every simulator setting against five held-out atlases (2,048 genes, SERGIO 1,200), with the two reference levels in the bottom rows. One row: one simulator setting and statistic.

| Column | Description |
|---|---|
| `mode` | simulator setting: scprior_full and scprior_base (scPrior in its full and base configuration), scprior_full_ambient (full configuration with ambient RNA), scprior_technical_noise_defaults and scprior_technical_noise_calibrated (scPrior with the technical-noise stack of the package at its defaults or calibrated); splat_default, splatpop_default, symsim_default and sergio_default (published simulators with default parameters); splat_estimate and scdesign3_fit (fitted to one atlas); anchor_ceiling_real_halves and anchor_floor_poisson (reference levels: two halves of the same atlas, and a Poisson resample of the atlas) |
| `name` | row label in the panel |
| `statistic` | plausibility statistic: c2st_auroc (classifier two-sample AUROC), knn_precision and knn_recall (nearest-neighbour precision and recall), ks_log_libsize, ks_detection_rate (Kolmogorov-Smirnov distances of library size and detection rate), ks2d_mean_var and ks2d_mean_detection (2-D Kolmogorov-Smirnov distances of mean against variance and against detection), ks_cellcell_corr (of cell-cell correlations) and spectrum_distance |
| `mean_over_atlases` | the statistic, mean over the five held-out atlases of the mean over the simulated datasets (the number printed in the cell) |
| `distance_scaled` | absolute difference between the statistic and its value for two halves of the same atlas, divided by the largest such difference among the eleven simulator settings (0: like two halves of one atlas, 1: the farthest setting); the colour, clipped to 0-1 |

### `ExtendedDataFig2b_seconds_per_dataset.csv`

Panel b. Seconds to generate one dataset on one CPU core, per simulator and dataset size (measured or extrapolated from smaller runs). One row: one simulator and dataset size.

| Column | Description |
|---|---|
| `tool` | simulator (scDesign3: fit to a reference and simulate) |
| `version` | version of the simulator |
| `size` | cells and genes of the dataset |
| `ncells` | cells per dataset |
| `ngenes` | genes per dataset |
| `seconds` | seconds per dataset on one pinned core (one thread), median of three repeats for measured rows |
| `max_rss_GB` | peak memory (GB); empty for extrapolated rows |
| `measured_or_extrapolated` | measured, or extrapolated from smaller runs (open symbols); the note gives the extrapolation |
| `repeats_ok` | repeats that finished within the 2-h cap |
| `repeats_capped` | repeats stopped at the 2-h cap |
| `note` | how the value was obtained |

### `ExtendedDataFig2b_scaling_scprior_splat.csv`

Panel b. Seconds to generate one dataset on one CPU core for scPrior and Splat over a wider range of cells (at 8,192 genes) and genes (at 16,384 cells): the lines of scPrior and Splat in both plots. One row: one simulator and dataset size.

| Column | Description |
|---|---|
| `name` | run name: simulator, cells x genes |
| `tool` | simulator: scprior (scPrior) or splat (Splat) |
| `cells` | cells per dataset |
| `genes` | genes per dataset |
| `seconds` | seconds per dataset on one core, median of the three repeats |
| `seconds_each` | seconds of the three repeats |
| `peak_rss_gb` | peak memory (GiB) |

### `ExtendedDataFig2c_technical_noise_tolerance.csv`

Panel c. The technical-noise stack of the package, calibrated on ten further atlases or left at its defaults: change of each plausibility statistic on the five held-out atlases relative to scPrior without technical noise, against the tolerance from two halves of the same atlas. One row: one setting and statistic.

| Column | Description |
|---|---|
| `mode` | scprior_technical_noise_calibrated or scprior_technical_noise_defaults |
| `mode_passed` | True where every statistic of the setting stays within its tolerance |
| `statistic` | plausibility statistic, as in panel a |
| `mode_mean_over_atlases` | distance of the setting from the atlases in this statistic, mean over the five held-out atlases of the mean over ten simulated datasets |
| `reference_mean_over_atlases` | the same distance for scPrior in its full configuration without technical noise |
| `degradation` | setting minus reference (positive: farther from the atlases) |
| `tolerance` | largest distance between two halves of the same atlas; the bars show degradation / tolerance |
| `pass` | True where the degradation does not exceed the tolerance (bar left of the dashed line at 1) |

### `ExtendedDataFig2d_streams_million_cells.csv`

Panel d. Streams of simulated datasets of 16,384 cells and 8,192 genes with single-thread CPU workers: one million cells (62 datasets; filled symbols) and ten million cells (611 datasets; open symbol at 16 workers). The peak memory per worker is printed below the panel. One row: one stream.

| Column | Description |
|---|---|
| `name` | run name: simulator, cells streamed (1m or 10m), number of single-thread workers (w; in the Splat runs c or p) and repeat |
| `tool` | simulator: scprior (scPrior) or splat (Splat) |
| `workers` | single-thread CPU workers |
| `datasets` | datasets in the stream |
| `datasets_done` | datasets generated; fewer than datasets where a dataset draw failed a construction check and stopped its worker |
| `cells` | cells in the stream |
| `cells_done` | cells generated |
| `genes` | genes per dataset |
| `wall_s` | wall-clock seconds of the stream |
| `cells_per_s_done` | cells generated per second |
| `peak_rss_gb_max` | largest peak memory of one worker (GiB) |
| `peak_rss_gb_sum` | sum of the peak memory of the workers (GiB) |
| `completed` | True where every dataset of the stream was generated |

### `ExtendedDataFig2d_streams_more_workers.csv`

Panel d. Further streams with more workers: scPrior with ten million cells (611 datasets) on 32 and 64 workers (open symbols, minutes per million cells generated) and Splat with one million cells (62 datasets) on 32 workers. One row: one stream.

| Column | Description |
|---|---|
| `name` | run name: simulator, cells streamed (1m or 10m) and number of single-thread workers (w; in the Splat run p) |
| `tool` | simulator: scprior (scPrior) or splat (Splat) |
| `workers` | single-thread CPU workers |
| `datasets` | datasets in the stream |
| `datasets_done` | datasets generated; fewer than datasets where a dataset draw failed a construction check and stopped its worker |
| `cells_done` | cells generated |
| `wall_s` | wall-clock seconds of the stream |
| `cells_per_s` | cells generated per second |
| `min_per_million` | minutes per million cells generated |
| `peak_rss_gb` | largest peak memory of one worker (GiB) |
| `completed` | True where every dataset of the stream was generated |

### `ExtendedDataFig2e_robustness_to_artefacts.csv`

Panel e. Change in balanced accuracy on the core panels with ten labelled cells per class when query cells receive ambient RNA, doublets or fewer reads. scPFN and its variant without the operator were run with one support draw on PBMC coarse and cortex development (fewer reads: PBMC coarse only), the other models with five draws on all four panels (fewer reads: the two PBMC panels). The panel shows, per model and condition, the mean over the panels with a value, so the means of scPFN and of the other models cover different panels. One row: one model and core panel with at least one run.

| Column | Description |
|---|---|
| `family` | model family: scpfn (scPFN and its variants) or tabular (the other models) |
| `model` | model key: G1v2p (scPFN), C1v2p (scPFN without operator), k2b_l40k (Kumo-L + scPrior), tabpfn35, lr, knn |
| `view` | input of the model: all (every measured gene) or hvg2000 (2,000 highly variable genes selected on the support cells) |
| `panel` | core panel: pbmc_l1 and pbmc_l2 (PBMCs with coarse and fine labels), zebra_dev and zebra_ood (human cortex development and held-out studies) |
| `budget` | labelled cells per class |
| `clean_ba_pp` | balanced accuracy on the unperturbed query cells, mean over the support draws (%) |
| `clean_n` | support draws scored (0: not run) |
| `amb005_mean_pp` | ambient RNA, 5%: change in balanced accuracy from the unperturbed query cells, mean over the draws (percentage points); the panel shows, per model, the mean over the panels with a value |
| `amb005_lo_pp` | ambient RNA, 5%: lower bound of the 95% t-interval over the draws (percentage points) |
| `amb005_hi_pp` | ambient RNA, 5%: upper bound of the 95% t-interval over the draws (percentage points) |
| `amb005_n` | ambient RNA, 5%: draws scored |
| `amb010_mean_pp` | ambient RNA, 10%: change in balanced accuracy from the unperturbed query cells, mean over the draws (percentage points); the panel shows, per model, the mean over the panels with a value |
| `amb010_lo_pp` | ambient RNA, 10%: lower bound of the 95% t-interval over the draws (percentage points) |
| `amb010_hi_pp` | ambient RNA, 10%: upper bound of the 95% t-interval over the draws (percentage points) |
| `amb010_n` | ambient RNA, 10%: draws scored |
| `amb020_mean_pp` | ambient RNA, 20%: change in balanced accuracy from the unperturbed query cells, mean over the draws (percentage points); the panel shows, per model, the mean over the panels with a value |
| `amb020_lo_pp` | ambient RNA, 20%: lower bound of the 95% t-interval over the draws (percentage points) |
| `amb020_hi_pp` | ambient RNA, 20%: upper bound of the 95% t-interval over the draws (percentage points) |
| `amb020_n` | ambient RNA, 20%: draws scored |
| `dbl005_mean_pp` | doublets, 5%: change in balanced accuracy from the unperturbed query cells, mean over the draws (percentage points); the panel shows, per model, the mean over the panels with a value |
| `dbl005_lo_pp` | doublets, 5%: lower bound of the 95% t-interval over the draws (percentage points) |
| `dbl005_hi_pp` | doublets, 5%: upper bound of the 95% t-interval over the draws (percentage points) |
| `dbl005_n` | doublets, 5%: draws scored |
| `dbl010_mean_pp` | doublets, 10%: change in balanced accuracy from the unperturbed query cells, mean over the draws (percentage points); the panel shows, per model, the mean over the panels with a value |
| `dbl010_lo_pp` | doublets, 10%: lower bound of the 95% t-interval over the draws (percentage points) |
| `dbl010_hi_pp` | doublets, 10%: upper bound of the 95% t-interval over the draws (percentage points) |
| `dbl010_n` | doublets, 10%: draws scored |
| `thin050_mean_pp` | reads thinned to 50% (depth 50%): change in balanced accuracy from the unperturbed query cells, mean over the draws (percentage points); the panel shows, per model, the mean over the panels with a value |
| `thin050_lo_pp` | reads thinned to 50% (depth 50%): lower bound of the 95% t-interval over the draws (percentage points) |
| `thin050_hi_pp` | reads thinned to 50% (depth 50%): upper bound of the 95% t-interval over the draws (percentage points) |
| `thin050_n` | reads thinned to 50% (depth 50%): draws scored |
| `thin025_mean_pp` | reads thinned to 25% (depth 25%): change in balanced accuracy from the unperturbed query cells, mean over the draws (percentage points); the panel shows, per model, the mean over the panels with a value |
| `thin025_lo_pp` | reads thinned to 25% (depth 25%): lower bound of the 95% t-interval over the draws (percentage points) |
| `thin025_hi_pp` | reads thinned to 25% (depth 25%): upper bound of the 95% t-interval over the draws (percentage points) |
| `thin025_n` | reads thinned to 25% (depth 25%): draws scored |

### `ExtendedDataFig2f_noise_priors.csv`

Panel f. Training with ambient-RNA or doublet noise added to the prior: gains in two training arms against the noise band of the comparison. The arms are Kumo-S fine-tuned on scPrior with two different task draws, each with and without the noise; balanced accuracy is scored on clean and perturbed query cells of 24 panel and budget cells. One row: one noise setting.

| Column | Description |
|---|---|
| `variant` | noise setting: amb005, amb015 (ambient RNA, 5% and 15%, in support and query cells), amb010q (ambient RNA, 10%, in query cells only), dbl005, dbl010 (doublets, 5% and 10%) |
| `noise` | noise added to the prior in training |
| `band` | half-width of the noise band of the comparison (percentage points), from the spread between replicate runs; drawn grey from -band to +band |
| `gain_arm1` | gain from the noise prior in the first arm: loss of balanced accuracy under the perturbation without the noise prior minus with it, mean over the 24 cells (percentage points) |
| `gain_arm2` | the same gain in the second arm (percentage points) |
| `transfers` | whether the noise prior counts as transferring by the comparison with the noise band (False for every setting) |

### `ExtendedDataFig2g_calibrated_noise_training.csv`

Panel g. scPFN finished on scPrior with the calibrated technical-noise stack minus the same model without it, on clean and perturbed core panels. One row: one query perturbation.

| Column | Description |
|---|---|
| `variant` | query cells: clean, or perturbed as in panel e (amb: ambient RNA, dbl: doublets, thin: reads thinned to 50% or 25%) |
| `mean` | difference in balanced accuracy, mean over core panels, budgets and support draws (percentage points) |
| `std` | standard deviation of the differences (percentage points) |
| `count` | differences in the mean |
| `lo` | lower bound of the 95% interval, mean - 1.96 std / sqrt(count) (percentage points) |
| `hi` | upper bound of the 95% interval, mean + 1.96 std / sqrt(count) (percentage points) |

## Extended Data Fig. 3

### `ExtendedDataFig3a_core_panels.csv`

Panel a. Mean balanced accuracy over 20 support draws on the four core panels per model and budget. One row: one model, panel and budget.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN; display names in scpfn_figures/style.py, NAMES) |
| `view` | input of the model: all (every measured gene; for CellTypist and SingleR the full log-normalized gene panel), hvg2000 (2,000 highly variable genes selected on the support cells), embedding (the foundation model's embedding, classified by nearest class mean with one labelled cell per class and by logistic regression with 10 or 100), transfer (Seurat label transfer) and hvg2000_counts (scANVI: counts of 2,000 highly variable genes, trained on the support cells) |
| `panel` | core panel: pbmc_l1 and pbmc_l2 (PBMCs with coarse and fine labels), zebra_dev and zebra_ood (human cortex development and held-out studies) |
| `budget` | labelled cells per class |
| `mean_ba` | balanced accuracy, mean over the 20 support draws (%); empty where the model was not run |
| `seen` | True where the cell is grey: the model's pretraining corpus contains query cells of the panel |

### `ExtendedDataFig3ab_pretraining_exposure.csv`

Panel a, b. Whether the pretraining corpus of each foundation model contains the query cells of the core panels and the kidney panel, the basis of the grey cells. One row: one panel and foundation model.

| Column | Description |
|---|---|
| `panel` | core panel: pbmc_l1 and pbmc_l2 (PBMCs with coarse and fine labels), zebra_dev and zebra_ood (human cortex development and held-out studies), or kidney |
| `model` | model key of the foundation model |
| `n_studies` | studies that contribute query cells to the panel |
| `n_cells` | query cells of the panel (given for the cortex panels) |
| `level` | exposure of the query cells: verified (dataset in the corpus manifest), study_level (same study in the corpus), likely, unknown, or impossible_post_cutoff (published after the corpus cutoff); unknown where the studies of a panel differ |
| `mixed` | True where the studies of the panel have different levels |
| `seen_share` | share of the query cells from studies coded verified or study_level (given for the cortex panels) |
| `unseen_share` | share of the query cells from studies published after the corpus cutoff (given for the cortex panels) |

### `ExtendedDataFig3b_kidney.csv`

Panel b. Kidney panel with 100 labelled cells per class, for the models that were run on it. One row: one model.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN) |
| `core5` | five cell types: balanced accuracy over query cells, mean over three donor folds and two gene panels (%) |
| `core9` | nine cell types: balanced accuracy as for core5 (%) |
| `pt_sex` | proximal-tubule cells by donor sex: balanced accuracy over query cells as for core5 (%) |
| `seen` | True where the row is grey: the model's pretraining corpus contains query cells of the panel |

### `ExtendedDataFig3c_cortex_development_map.csv`

Panel c. Cortex development query cells with ten labelled cells per class: UMAP coordinates, reference label and scPFN prediction. One row: one query cell.

| Column | Description |
|---|---|
| `obs_id` | identifier of the query cell in the human cortex atlas |
| `umap1` | first UMAP coordinate |
| `umap2` | second UMAP coordinate |
| `true_label` | reference label |
| `predicted_label` | label predicted by scPFN |
| `correct` | True where the prediction equals the reference label; errors are drawn red |

## Extended Data Fig. 4

### `ExtendedDataFig4a_tasks_unseen_by_every_model.csv`

Panel a. scPFN minus each model in balanced accuracy on the tasks whose query cells no foundation model of the panel saw in pretraining (three S1 tasks, the S2 tasks from collections released after every corpus cutoff and the four S3 tasks from species no model saw, pooled). One row: one model at one budget.

| Column | Description |
|---|---|
| `model` | model key of the model that scPFN is compared with |
| `view` | input of the model: all (every measured gene; for CellTypist and SingleR the full log-normalized gene panel), hvg2000 (2,000 highly variable genes selected on the support cells), embedding (the foundation model's embedding, classified by nearest class mean with one labelled cell per class and by logistic regression with 10 or 100) |
| `budget` | labelled cells per class |
| `estimate` | scPFN minus the model in balanced accuracy, mean of the paired task differences (percentage points) |
| `lo` | lower bound of the 95% cluster-bootstrap interval over query collections (percentage points) |
| `hi` | upper bound of the 95% cluster-bootstrap interval (percentage points) |
| `n_tasks` | tasks in the paired mean |
| `n_collections` | query collections of these tasks (the clusters of the bootstrap) |
| `cell_text` | the result as text, with the numbers rounded: estimate [interval] (tasks, collections) |

### `ExtendedDataFig4b_within_family_contrasts.csv`

Panel b. Within-family corpus contrasts: difference in gain on the tasks whose query cells only the later model of a family saw in pretraining. The gain of a model is its balanced accuracy minus that of the same classifier on principal components fitted to the support cells. One row: one pair of models at one budget.

| Column | Description |
|---|---|
| `pair` | the two models of a family (model keys), the later model first: the one whose pretraining corpus contains the tasks counted in tasks_later_only |
| `budget` | labelled cells per class |
| `tasks_later_only` | tasks whose query cells only the first model of the pair saw |
| `tasks_both_or_neither` | tasks whose query cells both models or neither saw |
| `estimate` | difference in gain between the later and the earlier model (percentage points); drawn open where the interval has no width (one task) |
| `lo` | lower bound of the 95% interval (percentage points) |
| `hi` | upper bound of the 95% interval (percentage points) |
| `cell_text` | the result as text, with the numbers rounded: estimate [interval] |

### `ExtendedDataFig4c_s2_new_donors_sound_life.csv`

Panel c. Mean balanced accuracy on new donors of a cohort (S2, Sound Life, one query collection, six tasks). One row: one model at one budget.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN) |
| `view` | input of the model: all (every measured gene; for CellTypist and SingleR the full log-normalized gene panel), hvg2000 (2,000 highly variable genes selected on the support cells), embedding (the foundation model's embedding, classified by nearest class mean with one labelled cell per class and by logistic regression with 10 or 100) |
| `budget` | labelled cells per class |
| `mean_ba` | balanced accuracy, mean over the tasks with a result (%), rounded to one decimal |
| `n_tasks` | tasks in the mean |
| `tasks_in_suite` | tasks of the suite at this budget; a mean over fewer tasks is marked with a dagger |
| `cell_text` | the result as text: mean (tasks in the mean / tasks of the suite) |

### `ExtendedDataFig4c_s2_post_cutoff.csv`

Panel c. Mean balanced accuracy on the S2 tasks from collections released after every corpus cutoff. One row: one model at one budget.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN) |
| `view` | input of the model: all (every measured gene; for CellTypist and SingleR the full log-normalized gene panel), hvg2000 (2,000 highly variable genes selected on the support cells), embedding (the foundation model's embedding, classified by nearest class mean with one labelled cell per class and by logistic regression with 10 or 100) |
| `budget` | labelled cells per class |
| `mean_ba` | balanced accuracy, mean over the tasks with a result (%), rounded to one decimal |
| `n_tasks` | tasks in the mean |
| `tasks_in_suite` | tasks of the suite at this budget; a mean over fewer tasks is marked with a dagger |
| `cell_text` | the result as text: mean (tasks in the mean / tasks of the suite) |

### `ExtendedDataFig4d_chemistry_3p_minus_5p.csv`

Panel d. PBMCs of the same donors sequenced with 3′ and 5′ chemistry (Hao): balanced accuracy on 3′ queries minus 5′ queries. One row: one model, label set and budget.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN) |
| `view` | input of the model: all (every measured gene), hvg2000 (2,000 highly variable genes selected on the support cells), pca (principal components fitted to the support cells), embedding (the foundation model's embedding) |
| `label` | row label in the panel |
| `method` | the model and its input in words |
| `panel` | l1: coarse labels (8 classes, 320 query cells per chemistry), circles; l2s: fine labels (the 14 fine classes present in both chemistries, 560 query cells per chemistry), squares |
| `budget` | labelled cells per class |
| `delta` | balanced accuracy on 3′ queries minus 5′ queries, means over the support draws (percentage points) |
| `boot_lo` | lower bound of the bootstrap interval over query cells (10,000 resamples within each query donor and class; percentage points) |
| `boot_hi` | upper bound of the bootstrap interval (percentage points) |

## Extended Data Fig. 5

### `ExtendedDataFig5a_mean_balanced_accuracy.csv`

Panel a. Mean balanced accuracy on S1 of every model at every budget, the cells of the heat map. One row: one model at one budget.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN; display names in scpfn_figures/style.py, NAMES) |
| `view` | input of the model: all (every measured gene; for CellTypist and SingleR the full log-normalized gene panel), hvg2000 (2,000 highly variable genes selected on the support cells), hvg2000_counts (scANVI: counts of these genes, trained on the support cells), all_log1pcpm (every gene as log1p counts per million, the input of GeneICL), embedding (the foundation model's embedding, classified by nearest class mean with one labelled cell per class and by logistic regression with 10 or 100), transfer (Seurat label transfer) and pipeline_r (scTOP's R pipeline) |
| `budget` | labelled cells per class |
| `mean_ba` | balanced accuracy, mean over the S1 tasks with a result (%); empty where the model was not run at this budget |
| `n_tasks` | S1 tasks in the mean |
| `tasks_in_suite` | S1 tasks at this budget; a mean over fewer tasks is marked with a dagger |
| `seen_tasks` | S1 tasks whose query cells the foundation model saw in pretraining (empty for models not pretrained on cells); the row is grey when this is above zero |

### `ExtendedDataFig5b_paired_differences.csv`

Panel b. scPFN minus each general-purpose PFN and classical model in balanced accuracy, paired over S1 tasks. One row: one model at one budget.

| Column | Description |
|---|---|
| `model` | model key of the model that scPFN is compared with |
| `view` | input of the model: all (every measured gene; for CellTypist and SingleR the full log-normalized gene panel), hvg2000 (2,000 highly variable genes selected on the support cells), hvg2000_counts (scANVI: counts of these genes, trained on the support cells), all_log1pcpm (every gene as log1p counts per million, the input of GeneICL), embedding (the foundation model's embedding, classified by nearest class mean with one labelled cell per class and by logistic regression with 10 or 100), transfer (Seurat label transfer) and pipeline_r (scTOP's R pipeline) |
| `budget` | labelled cells per class |
| `estimate` | scPFN minus the model in balanced accuracy, mean of the paired task differences (percentage points) |
| `lo` | lower bound of the 95% cluster-bootstrap interval over query collections (percentage points) |
| `hi` | upper bound of the 95% cluster-bootstrap interval (percentage points) |
| `n_tasks` | S1 tasks in the paired mean |

### `ExtendedDataFig5c_foundation_models_seen_unseen.csv`

Panel c. scPFN minus each foundation model in balanced accuracy, on the S1 tasks whose query cells the model saw in pretraining and on those it did not see. One row: one foundation model, budget and group of tasks.

| Column | Description |
|---|---|
| `model` | model key of the foundation model (its embedding route) |
| `budget` | labelled cells per class |
| `exposure` | seen: tasks whose query cells the model saw in pretraining; unseen: tasks it did not see |
| `mean_difference` | scPFN minus the model in balanced accuracy, mean over the tasks (percentage points) |
| `n_tasks` | tasks in the mean |

## Extended Data Fig. 6

### `ExtendedDataFig6a_mean_balanced_accuracy_by_input.csv`

Panel a. Mean balanced accuracy on S1 of scPFN, TabPFN-3.5, TabPFN-Wide and GeneICL with different gene inputs, the lines of panel a. One row: one model and input at one budget.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN; tabpfn35 TabPFN-3.5, tabpfn_wide TabPFN-Wide, geneicl GeneICL) |
| `view` | gene input: all (every gene), hvg2000 or hvg8192 (2,000 or 8,192 highly variable genes, selected on the support cells), allvar (all variable genes), all_log1pcpm (all genes as log1p counts per million, the input of GeneICL) |
| `label` | legend entry of the line |
| `budget` | labelled cells per class |
| `mean_ba` | balanced accuracy, mean over the S1 tasks (%) |
| `n_tasks` | S1 tasks in the mean |

### `ExtendedDataFig6b_scpfn_inputs_and_variants.csv`

Panel b. scPFN on all genes minus scPFN on highly variable genes and minus variants of scPFN, paired over S1 tasks. One row: one comparison at one budget.

| Column | Description |
|---|---|
| `label` | the input or variant that scPFN on all genes is compared with (row label of the panel): scPFN on 2,000 or 8,192 highly variable genes, scPFN without the gene-gene operator, with a diagonal operator, after 88,000 instead of 96,000 updates, and without the operator in the base configuration |
| `budget` | labelled cells per class |
| `estimate` | scPFN on all genes minus the variant in balanced accuracy, mean of the paired task differences (percentage points) |
| `lo` | lower bound of the 95% cluster-bootstrap interval over query collections (percentage points) |
| `hi` | upper bound of the 95% cluster-bootstrap interval (percentage points) |
| `n_tasks` | S1 tasks in the paired mean |

### `ExtendedDataFig6c_input_views.csv`

Panel c. Input views for the general-purpose PFNs on the fairness subset of S1. One row: one model and input view at one budget.

| Column | Description |
|---|---|
| `model` | model key (tabpfn35 TabPFN-3.5, tabicl_v2 TabICLv2, c2b40k TabICLv2 + scPrior, kumo_large Kumo-L, k2b_l40k Kumo-L + scPrior) |
| `view` | gene input: hvg2000 or hvg8192 (2,000 or 8,192 highly variable genes, selected on the support cells), all (every gene), pca100 (100 principal components) |
| `budget` | labelled cells per class |
| `mean_ba` | balanced accuracy, mean over the tasks of the subset, as printed (%, one decimal); empty where the model returned no result for this input |
| `coverage` | tasks with a result / tasks of the subset at this budget |

## Extended Data Fig. 7

### `ExtendedDataFig7a_kumo_s_fine_tuning.csv`

Panel a. Kumo-S after fine-tuning on four kinds of tasks, minus the released Kumo-S, on a subset of S1. One row: one kind of fine-tuning tasks after one number of updates at one budget.

| Column | Description |
|---|---|
| `label` | tasks that Kumo-S was fine-tuned on: all scPrior tasks, cell-type and donor-identity tasks only, difficulty-matched scPrior tasks, or generic synthetic tables |
| `updates` | updates of fine-tuning |
| `budget` | labelled cells per class |
| `estimate` | fine-tuned minus released Kumo-S in balanced accuracy, mean over tasks (percentage points) |
| `lo` | lower bound of the 95% cluster-bootstrap interval over query collections (percentage points) |
| `hi` | upper bound of the 95% cluster-bootstrap interval (percentage points) |
| `n_tasks` | S1 tasks in the mean |

### `ExtendedDataFig7b_tabarena_retention.csv`

Panel b. Retention on TabArena: models fine-tuned on scPrior (or, for Kumo-S, on generic tables) minus the released models. One row: one fine-tuned model and one metric.

| Column | Description |
|---|---|
| `label` | fine-tuned model (row label of the panel) |
| `released` | key of the released model it is compared with (tabicl_v2 TabICLv2, kumo_large Kumo-L, kumo_small_ref Kumo-S) |
| `metric` | BA difference (pp): balanced accuracy; AUC difference (pp): ROC AUC; minus log-loss difference: negative log-loss (above zero, the fine-tuned model is better) |
| `problem_type` | TabArena tasks in the estimate: binary, multiclass, or all (binary and multiclass) |
| `estimate` | fine-tuned minus released model, mean over tasks (percentage points for balanced accuracy and AUC, log-loss units for the log-loss) |
| `lo` | lower bound of the 95% bootstrap interval over tasks |
| `hi` | upper bound of the 95% bootstrap interval over tasks |
| `n_tasks` | TabArena tasks in the estimate |
| `n_splits` | outer cross-validation splits in the estimate |

### `ExtendedDataFig7c_prior_effect_s4.csv`

Panel c. The prior effect within scPFN on the S4 families: the matched variants without the gene-gene operator, finished in the full minus the base configuration of scPrior. One row: one S4 family at one number of labelled donors or cells per class.

| Column | Description |
|---|---|
| `family` | S4 task family (key) |
| `family_label` | S4 task family |
| `level` | labelled donors (k2, k4, k8: 2, 4, 8 donors per class) or cells (b1, b10, b100: 1, 10, 100 cells per class) per class |
| `estimate` | full minus base configuration, mean of the paired task differences in donor AUROC x 100 (donor tasks) or balanced accuracy (percentage points) |
| `lo` | lower bound of the 95% cluster-bootstrap interval over query collections; empty with a single query collection |
| `hi` | upper bound of the 95% cluster-bootstrap interval; empty with a single query collection |
| `n_tasks` | tasks in the mean |
| `n_clusters` | query collections (bootstrap clusters) |
| `note` | why an interval is missing |

### `ExtendedDataFig7d_prior_effect_core_panels.csv`

Panel d. The prior effect within scPFN on the core panels per input view: the variant without the gene-gene operator in the full minus the base configuration of scPrior. One row: one core panel, budget and input view.

| Column | Description |
|---|---|
| `contrast` | C1v2p-C0: scPFN without operator in the full configuration minus the base configuration |
| `panel` | core panel: pbmc_l1 PBMC coarse, pbmc_l2 PBMC fine, zebra_dev cortex development, zebra_ood cortex held-out studies |
| `budget` | labelled cells per class |
| `view` | gene input: all (every gene), hvg2000 or hvg8192 (2,000 or 8,192 highly variable genes, selected on the support cells), rand8192 (8,192 random genes) |
| `ba_n` | support draws |
| `ba_mean` | difference in balanced accuracy, mean over the support draws (percentage points) |
| `ba_sd` | standard deviation of the difference over the support draws (percentage points) |
| `ba_lo` | lower bound of the 95% t interval over the support draws (percentage points) |
| `ba_hi` | upper bound of the 95% t interval over the support draws (percentage points) |

### `ExtendedDataFig7e_prior_effect_sensitivity.csv`

Panel e. The prior effect within scPFN on S1 (variants without the gene-gene operator, full minus base configuration of scPrior), with all tasks and without the task on which one arm was defective (post hoc). One row: one set of S1 tasks at one budget.

| Column | Description |
|---|---|
| `tasks` | S1 tasks in the estimate: all tasks (filled points) or without the task on which one arm was defective (post hoc) (open points) |
| `budget` | labelled cells per class |
| `mean` | full minus base configuration in balanced accuracy, mean of the paired task differences (percentage points) |
| `ci95_lo` | lower bound of the 95% cluster-bootstrap interval over query collections (percentage points) |
| `ci95_hi` | upper bound of the 95% cluster-bootstrap interval (percentage points) |
| `n_tasks` | S1 tasks in the mean |
| `n_collections` | query collections (bootstrap clusters) |

## Extended Data Fig. 8

### `ExtendedDataFig8a_gene_scramble.csv`

Panel a. Accuracy lost on S1 when gene identities are scrambled consistently in support and query cells, for each foundation model and for scPFN and TabPFN-3.5. One row: one model at one budget.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN; display names in scpfn_figures/style.py) |
| `head` | embedding: the foundation model's embeddings, classified by nearest class mean (one labelled cell per class) or logistic regression (10 or 100); empty for scPFN and TabPFN-3.5, which read the expression values |
| `control` | the control: gene identities scrambled consistently in support and query cells |
| `budget` | labelled cells per class |
| `mean` | balanced accuracy without minus with the scramble, mean of the paired task differences (percentage points) |
| `ci95_lo` | lower bound of the 95% cluster-bootstrap interval over query collections (percentage points) |
| `ci95_hi` | upper bound of the 95% cluster-bootstrap interval (percentage points) |
| `clean_mean` | balanced accuracy without the scramble, mean over tasks (%); empty for scPFN and TabPFN-3.5 |
| `control_mean` | balanced accuracy with the scramble, mean over tasks (%); empty for scPFN and TabPFN-3.5 |
| `n_tasks` | S1 tasks in the mean |
| `n_collections` | query collections (bootstrap clusters) |

### `ExtendedDataFig8b_negative_controls.csv`

Panel b. Negative controls on S1 for every model: balanced accuracy above chance when support labels are permuted or query genes are misaligned. One row: one model under one control.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN, C1v2p and C0 are scPFN without the gene-gene operator in the full and base configuration, kumo_medium is Kumo-M, tabpfn_wide TabPFN-Wide, geneicl GeneICL; other display names in scpfn_figures/style.py) |
| `control` | support labels permuted, or query genes misaligned |
| `upper95_pp` | one-sided upper 95% bound of the balanced accuracy above chance under the control (percentage points), the plotted value |
| `mean_excess_pp` | balanced accuracy above chance under the control, over all budgets (percentage points) |
| `by_budget_excess_pp.1` | balanced accuracy above chance with 1 labelled cell per class (percentage points); empty where the model has no result at this budget |
| `by_budget_excess_pp.10` | balanced accuracy above chance with 10 labelled cells per class (percentage points) |
| `by_budget_excess_pp.100` | balanced accuracy above chance with 100 labelled cells per class (percentage points) |
| `margin_pp` | prespecified margin (percentage points), the dashed line |
| `passed` | True when the upper bound lies below the margin |
| `n_tasks` | S1 tasks |

### `ExtendedDataFig8c_calibration.csv`

Panel c. Expected calibration error and other measures of the predicted class probabilities on S1, per model and budget; every measure is empty for heads without class probabilities (the foundation models with one labelled cell per class). One row: one model at one budget.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN; display names in scpfn_figures/style.py) |
| `view` | input: all (every gene), hvg2000 (2,000 highly variable genes, selected on the support cells) or embedding (foundation-model embeddings, classified by nearest class mean with one labelled cell per class and by logistic regression with 10 or 100) |
| `suite` | task suite |
| `budget` | labelled cells per class |
| `ece15` | expected calibration error over 15 confidence bins (0-1), mean over the runs (one task and support draw each) |
| `nll` | negative log-likelihood of the true class (nats), mean over the runs |
| `brier` | Brier score, mean over the runs |
| `ba` | balanced accuracy of the most probable class (0-1), mean over the runs |
| `acc@0.5` | accuracy (0-1) on the 50% of query cells with the highest confidence |
| `acc@0.8` | accuracy (0-1) on the 80% of query cells with the highest confidence |
| `acc@0.9` | accuracy (0-1) on the 90% of query cells with the highest confidence |
| `acc@1.0` | accuracy (0-1) on all query cells |
| `n_cases` | runs (one task and support draw each) |
| `n_prob` | runs with class probabilities |

### `ExtendedDataFig8d_reliability_scpfn.csv`

Panel d. Reliability of scPFN (all genes) on S1: accuracy against confidence in 15 confidence bins. One row: one confidence bin at one budget.

| Column | Description |
|---|---|
| `budget` | labelled cells per class |
| `bin` | confidence bin (0 to 14, equal width over 0-1) |
| `conf` | mean confidence of the query cells in the bin; empty for an empty bin |
| `acc` | accuracy of the query cells in the bin; empty for an empty bin |
| `n` | query cells in the bin, over all runs |

### `ExtendedDataFig8e_seconds_per_task.csv`

Panel e. Median seconds per S1 task with ten labelled cells per class, as run in the evaluation. One row: one model.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN; display names in scpfn_figures/style.py) |
| `view` | input: all (every gene) or hvg2000 (2,000 highly variable genes) |
| `seconds_median` | seconds per task run (one support draw of one task), median over the runs with ten labelled cells per class |
| `peak_gpu_gib_max` | peak GPU memory over the runs (GiB); empty for models run on the CPU |

## Extended Data Fig. 9

### `ExtendedDataFig9a_s4_means.csv`

Panel a. S4 families: mean result per model, family and number of labelled donors or cells per class, including sex and perturbation with the decisive genes unmasked. One row: one cell of the heat map: one model, family and support size.

| Column | Description |
|---|---|
| `model` | model key, with the name printed in the figure: G1v2p, scPFN; tabicl_v2, TabICLv2; c2b40k, TabICLv2 + scPrior; kumo_large, Kumo-L; k2b_l40k, Kumo-L + scPrior; lr, Logistic regression; knn, kNN; uce_33l, UCE; tf_metazoa, TranscriptFormer Metazoa; tf_sapiens, TranscriptFormer Sapiens; scimilarity, SCimilarity; scconcept_170m, scConcept 170M; scconcept_30m, scConcept 30M; scgpt, scGPT; geneformer_v2, Geneformer V2; geneformer_v1, Geneformer V1; scprint2, scPRINT-2 |
| `family` | S4 family: disease; age (age group); sex_masked (sex, decisive genes masked); perturbation; stage; sex_unmasked (sex, decisive genes unmasked); pert_unmasked (perturbation, decisive genes unmasked) |
| `level` | support size: k2, k4, k8 are 2, 4 or 8 labelled donors per class; b1, b10, b100 are 1, 10 or 100 labelled cells per class |
| `mean` | mean over the family's tasks of donor AUROC × 100 (disease, age, sex) or balanced accuracy in % (perturbation, stage); empty where the model has no value |
| `seen` | True where the foundation model saw query cells of at least one task of the family in pretraining (grey) |
| `n_tasks` | tasks behind the mean |

### `ExtendedDataFig9b_sex_confound.csv`

Panel b. S4 disease prediction when donor sex is aligned with disease, balanced or reversed: cases of the donor tasks grouped by the donor AUROC that donor sex alone reaches for disease. One row: one model in one stratum.

| Column | Description |
|---|---|
| `stratum` | all\|aligned: donor sex alone reaches a donor AUROC × 100 above 60 (sex aligned with disease); all\|none: 40 to 60 (balanced); all\|reversed: below 40 (sex reversed); the tasks of all datasets pooled |
| `model` | G1v2p, scPFN; k2b_l40k, Kumo-L + scPrior; kumo_large, Kumo-L; diag:lr_all, logistic regression on all genes; diag:lr_all_nosex, logistic regression on all genes with the sex genes removed |
| `mean_donor_auroc` | mean donor AUROC × 100 for disease over the cases |
| `n_cases` | cases (one task, support size and support draw each) in the stratum |

### `ExtendedDataFig9c_kang.csv`

Panel c. Interferon-β-stimulated versus control PBMCs (Kang): mean balanced accuracy over ten draws, each its own split of four versus four donors, per model, task and number of labelled cells per class. One row: one model, task and number of labelled cells per class.

| Column | Description |
|---|---|
| `model` | model key, with the name printed in the figure: G1v2p, scPFN; C0, scPFN, base configuration; tabpfn35, TabPFN-3.5; k2b_l40k, Kumo-L + scPrior; lr, Logistic regression |
| `view` | input genes: all, all genes; hvg2000, 2,000 highly variable genes selected on the support cells |
| `task` | cells classified: T1_all, all cells; T2_mono, monocytes; T3_cd4t, CD4 T cells |
| `budget` | labelled cells per class |
| `n_completed` | draws scored, of ten (on the others the model returned no output) |
| `mean_ba` | mean balanced accuracy over the scored draws (%) |
| `ba_ci95_half` | half-width of the 95% t interval of the mean balanced accuracy (percentage points) |

### `ExtendedDataFig9d_rosmap_summary.csv`

Panel d. ROSMAP: donor AUROC × 100 by number of support donors per class, mean over three endpoints and three cell types (nine tasks) and ten splits with donor-disjoint support and query, and cases and controls matched on sex, study and age. One row: one model at one support size.

| Column | Description |
|---|---|
| `model` | model key, with the name printed in the figure: G1v2p, scPFN; C0, scPFN, base configuration; c2b40k, TabICLv2 + scPrior; tabicl_v2, TabICLv2; k2b_l40k, Kumo-L + scPrior; kumo_large, Kumo-L; tabpfn35, TabPFN-3.5; tf_metazoa, TranscriptFormer Metazoa; tf_sapiens, TranscriptFormer Sapiens; uce_33l, UCE; scimilarity, SCimilarity; scconcept_170m, scConcept 170M; scconcept_30m, scConcept 30M; geneformer_v2, Geneformer V2; geneformer_v1, Geneformer V1; scgpt, scGPT; scprint2, scPRINT-2; lr, Logistic regression; knn, kNN |
| `level` | support size: k2, k4, k8 are 2, 4 or 8 donors per class; large, the large support of 34 to 40 donors per class |
| `donors_per_class` | support donors per class (axis label) |
| `mean` | mean donor AUROC × 100 over the nine tasks and ten splits; empty where the model did not return output for all nine tasks on every split |
| `lo` | lower bound of the 95% donor × split bootstrap interval (band around scPFN) |
| `hi` | upper bound of the 95% donor × split bootstrap interval |
| `n_tasks` | tasks, of nine, with output on every split |
| `seen` | True where the model saw query donors of the tasks in pretraining |

## Extended Data Fig. 10

### `ExtendedDataFig10a_agreement_with_exact_deletion.csv`

Panel a. Agreement of scPFN's attributions with exact gene deletion per task. One row: one task.

| Column | Description |
|---|---|
| `task` | task (row label of the panel) |
| `n_cells` | query cells explained |
| `rho_one_sweep` | median over the explained cells of the per-cell Spearman correlation between the attribution by the one sweep and scPFN's exact gene deletion |
| `rho_one_sweep_linearized` | median over the explained cells of the per-cell Spearman correlation between the attribution by the linearized variant of the one sweep and scPFN's exact gene deletion |
| `rho_one_sweep_logit` | median over the explained cells of the per-cell Spearman correlation between the attribution by the logit variant of the one sweep and scPFN's exact gene deletion |
| `rho_gradient_x_input` | median over the explained cells of the per-cell Spearman correlation between the attribution by gradient × input and scPFN's exact gene deletion |
| `rho_integrated_gradients` | median over the explained cells of the per-cell Spearman correlation between the attribution by integrated gradients and scPFN's exact gene deletion |

### `ExtendedDataFig10b_deletion_curves.csv`

Panel b. Fraction of scPFN's predictions that change as the top-ranked genes of each cell are deleted, for the one-sweep ranking and for random expressed genes. One row: one task, ordering and number of deleted genes.

| Column | Description |
|---|---|
| `model` | model key (G1v2p is scPFN) |
| `task` | task (as labelled in panel a) |
| `ordering` | genes deleted first: one-sweep ranking (ranked per cell by scPFN's one-sweep attribution) or random expressed genes |
| `k` | genes deleted |
| `flip_fraction` | fraction of the explained cells whose prediction changed |
| `n_cells` | query cells explained |

### `ExtendedDataFig10c_top20_stability.csv`

Panel c. Overlap of the 20 top-ranked genes between support draws, per method and task. One row: one model, attribution method and task.

| Column | Description |
|---|---|
| `model` | model key: G1v2p scPFN, tabpfn35 TabPFN-3.5, k2b_l40k Kumo-L + scPrior, lr logistic regression, de a differential-expression test on the support cells (reference) |
| `method` | attribution method: one sweep (scPFN's one-sweep attribution) and its linearized and logit variants, gradient × input, integrated gradients, exact deletion (the model's exact gene deletion), KernelSHAP, permutation (permutation importance), \|coefficient\| and coefficient × expression (logistic regression), Wilcoxon test on support cells (largest absolute z over the classes) |
| `task` | task (as labelled in panel a) |
| `o20` | overlap of the 20 top-ranked genes of each class between three support draws (fraction, 0-1) |

### `ExtendedDataFig10d_crispri_recovery.csv`

Panel d. Recovery of CRISPR-interference targets: average precision of the targets when genes are ranked by their mean absolute attribution over the explained cells. One row: one task, model and attribution method.

| Column | Description |
|---|---|
| `task` | CRISPR-interference task |
| `model` | model key: G1v2p scPFN, tabpfn35 TabPFN-3.5, k2b_l40k Kumo-L + scPrior, lr logistic regression, de a differential-expression test on the support cells (reference) |
| `method` | attribution method: one sweep (scPFN's one-sweep attribution) and its linearized and logit variants, gradient × input, integrated gradients, exact deletion (the model's exact gene deletion), KernelSHAP, permutation (permutation importance), \|coefficient\| and coefficient × expression (logistic regression), Wilcoxon test on support cells (largest absolute z over the classes) |
| `ap` | average precision of the CRISPR-interference targets among all genes of the task |
| `prevalence` | targets / genes, the average precision of a random ranking (the dashed line is its mean over all rows) |
| `n_genes` | genes of the task |
| `n_gt` | CRISPR-interference targets among them |
| `nonzero_gt` | targets with a non-zero score (a gene outside a model's input scores zero) |

### `ExtendedDataFig10e_marker_overlays.csv`

Panel e. Expression and one-sweep attribution of IL7R and NKG7 in PBMCs and of PLP1 and CLDN5 in human cortex, on a UMAP of the query cells. One row: one query cell.

| Column | Description |
|---|---|
| `dataset` | PBMC or cortex (human cortex) |
| `cell` | cell identifier in the dataset |
| `umap1` | first UMAP coordinate |
| `umap2` | second UMAP coordinate |
| `expression_IL7R` | log-normalized expression of IL7R (PBMC: log1p of counts per 10,000; cortex: as processed in the dataset); empty for cortex cells |
| `attribution_IL7R` | scPFN's one-sweep attribution of IL7R to the prediction of the cell; empty for cortex cells and for query cells that were not explained |
| `expression_NKG7` | log-normalized expression of NKG7 (PBMC: log1p of counts per 10,000; cortex: as processed in the dataset); empty for cortex cells |
| `attribution_NKG7` | scPFN's one-sweep attribution of NKG7 to the prediction of the cell; empty for cortex cells and for query cells that were not explained |
| `expression_PLP1` | log-normalized expression of PLP1 (PBMC: log1p of counts per 10,000; cortex: as processed in the dataset); empty for PBMC cells |
| `attribution_PLP1` | scPFN's one-sweep attribution of PLP1 to the prediction of the cell; empty for PBMC cells and for query cells that were not explained |
| `expression_CLDN5` | log-normalized expression of CLDN5 (PBMC: log1p of counts per 10,000; cortex: as processed in the dataset); empty for PBMC cells |
| `attribution_CLDN5` | scPFN's one-sweep attribution of CLDN5 to the prediction of the cell; empty for PBMC cells and for query cells that were not explained |

## Supplementary Fig. 1

### `SupplementaryFig1abc_fine_pbmc_map.csv`

Panel a, b, c. All 800 query cells of the fine-label PBMC task with ten labelled cells per class (support draw 0) on RNA-derived UMAP coordinates, with reference label, scPFN prediction and errors. One row: one query cell; the drawing order follows the row order (the label, donor, study and expression maps draw a fixed permutation of it, seed 42).

| Column | Description |
|---|---|
| `obs_id` | cell barcode in the public dataset (with the dataset's lane or sample prefix) |
| `umap1` | first UMAP coordinate, fitted once per task without labels on its support and query cells (arbitrary units) |
| `umap2` | second UMAP coordinate (arbitrary units) |
| `true_label` | reference label |
| `predicted_label` | label predicted by scPFN |
| `correct` | True where the prediction equals the reference label |

### `SupplementaryFig1def_held_study_cortex_map.csv`

Panel d, e, f. All 7,163 query cells of the held-study cortex task with ten labelled cells per class (support draw 0) on RNA-derived UMAP coordinates, with reference label, scPFN prediction and errors. One row: one query cell; the drawing order follows the row order (the label, donor, study and expression maps draw a fixed permutation of it, seed 42).

| Column | Description |
|---|---|
| `obs_id` | cell barcode in the public dataset (with the dataset's lane or sample prefix) |
| `umap1` | first UMAP coordinate, fitted once per task without labels on its support and query cells (arbitrary units) |
| `umap2` | second UMAP coordinate (arbitrary units) |
| `true_label` | reference label |
| `predicted_label` | label predicted by scPFN |
| `correct` | True where the prediction equals the reference label |

### `SupplementaryFig1g_coarse_pbmc_donors.csv`

Panel g. The 320 query cells of the coarse-label PBMC task with 100 labelled cells per class (support draw 0), coloured by donor; the coordinates are those of panels i-l and Fig. 4c. One row: one query cell; the drawing order follows the row order (the label, donor, study and expression maps draw a fixed permutation of it, seed 42).

| Column | Description |
|---|---|
| `obs_id` | cell barcode in the public dataset (with the dataset's lane or sample prefix) |
| `umap1` | first UMAP coordinate, fitted once per task without labels on its support and query cells (arbitrary units) |
| `umap2` | second UMAP coordinate (arbitrary units) |
| `donor` | donor of the query cell |
| `true_label` | reference label |
| `predicted_label` | label predicted by scPFN |
| `correct` | True where the prediction equals the reference label |

### `SupplementaryFig1h_development_cortex_studies.csv`

Panel h. The 7,769 query cells of the development cortex task with ten labelled cells per class (support draw 0), coloured by study; the coordinates are those of panels m-p. One row: one query cell; the drawing order follows the row order (the label, donor, study and expression maps draw a fixed permutation of it, seed 42).

| Column | Description |
|---|---|
| `obs_id` | cell barcode in the public dataset (with the dataset's lane or sample prefix) |
| `umap1` | first UMAP coordinate, fitted once per task without labels on its support and query cells (arbitrary units) |
| `umap2` | second UMAP coordinate (arbitrary units) |
| `study` | study of the query cell |
| `true_label` | reference label |
| `predicted_label` | label predicted by scPFN |
| `correct` | True where the prediction equals the reference label |

### `SupplementaryFig1ijkl_coarse_pbmc_markers.csv`

Panel i, j, k, l. IL7R and NKG7 query expression and scPFN attribution in the 320 query cells of the coarse-label PBMC task with 100 labelled cells per class; 191 cells have an explanation. One row: one query cell; the drawing order follows the row order (the label, donor, study and expression maps draw a fixed permutation of it, seed 42).

| Column | Description |
|---|---|
| `obs_id` | cell barcode in the public dataset (with the dataset's lane or sample prefix) |
| `umap1` | first UMAP coordinate, fitted once per task without labels on its support and query cells (arbitrary units) |
| `umap2` | second UMAP coordinate (arbitrary units) |
| `true_label` | reference label |
| `predicted_label` | label predicted by scPFN |
| `correct` | True where the prediction equals the reference label |
| `explained` | True for the query cells with an attribution, selected among correctly classified cells |
| `expression_IL7R` | query expression of IL7R (log1p counts per 10,000) |
| `attribution_IL7R` | scPFN's signed deletion attribution of IL7R in the query cell (corrected DS-LOO, on the margin): positive where the gene favours the predicted class over its fixed runner-up; empty where the cell has no explanation |
| `expression_NKG7` | query expression of NKG7 (log1p counts per 10,000) |
| `attribution_NKG7` | scPFN's signed deletion attribution of NKG7 in the query cell (corrected DS-LOO, on the margin): positive where the gene favours the predicted class over its fixed runner-up; empty where the cell has no explanation |

### `SupplementaryFig1mnop_development_cortex_markers.csv`

Panel m, n, o, p. PLP1 and CLDN5 query expression and scPFN attribution in the 7,769 query cells of the development cortex task with ten labelled cells per class; 96 cells have an explanation. One row: one query cell; the drawing order follows the row order (the label, donor, study and expression maps draw a fixed permutation of it, seed 42).

| Column | Description |
|---|---|
| `obs_id` | cell barcode in the public dataset (with the dataset's lane or sample prefix) |
| `umap1` | first UMAP coordinate, fitted once per task without labels on its support and query cells (arbitrary units) |
| `umap2` | second UMAP coordinate (arbitrary units) |
| `true_label` | reference label |
| `predicted_label` | label predicted by scPFN |
| `correct` | True where the prediction equals the reference label |
| `explained` | True for the query cells with an attribution, selected among correctly classified cells |
| `expression_PLP1` | query expression of PLP1 (processed values as supplied with the data) |
| `attribution_PLP1` | scPFN's signed deletion attribution of PLP1 in the query cell (corrected DS-LOO, on the margin): positive where the gene favours the predicted class over its fixed runner-up; empty where the cell has no explanation |
| `expression_CLDN5` | query expression of CLDN5 (processed values as supplied with the data) |
| `attribution_CLDN5` | scPFN's signed deletion attribution of CLDN5 in the query cell (corrected DS-LOO, on the margin): positive where the gene favours the predicted class over its fixed runner-up; empty where the cell has no explanation |
