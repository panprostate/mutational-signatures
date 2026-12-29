## Integrated signatures define mutational processes in prostate cancer

Gruber AJ, Olsen AV, Hernando B, … Pan Prostate Cancer Group (PPCG), Macintyre G\*, Reimand J\*, Weischenfeldt J\*
***Nature*** (2026). [https://doi.org/10.1038/s41586-026-10468-w](https://doi.org/10.1038/s41586-026-10468-w)

> If you use this code or the integrated mutational footprints (IMFs), please cite the paper above.
> 

The scripts used for the analyses presented in the publication are described below. The data required to reproduce the figures are provided in the `input_data` folder. Access to the raw data needed to rerun the full analyses must be requested separately, although all analysis code is publicly available. 

### Cohort overview (molecular features landscape)

The R script for creating **Figure 1** of the main manuscript can be found in the following location:

```console
features_landscape/merge_WGS_cohort_features.R
features_landscape/plot_WGS_cohort_features.R
```

### Description of the cohort

The code for REMARK diagram (Extended Data Fig. 1), purities distribution (Supplementary Figure 21), ancestry distributions (Supplementary Figure 15), and exposures of CX signatures in the cohort (Extended Data Fig. 2) can be found:

```console
cohort_description/0_supplementary_descriptive_analyses.R
``` 

### Simple and Complex Structural Variations (SVs)

#### Complex SV signatures

The code for extracting and visualising complex SV signatures (**Figure 2a**) can be found here:

```console
complex_sv_signatures/get_complex_nmf_sigs.R
complex_sv_signatures/plot_colored_NMF.R 
``` 

The code for comparing complex SV signature composition in samples (**Figure 2b**) can be found here:

```console
complex_sv_signatures/NMF_cSV_summaryStats.R
``` 

#### Correlation of signatures 

The code for creating (**Figure 2c**) can be found here:

```console
correlate_signatures/create_signature_correlation_files.R
correlate_signatures/plot_signature_correlations.R
```

#### SV-SBS distance analyses

The code for SV-SBS distance analyses (**Figure 3a,b** and Supplementary Figure 6) can be found here:

```console
SBS_SV_association/SBS_SV_association.R
``` 

#### SV enrichment at genomic features

The code for enrichment of SVs at genomic features (TARBS, fragile sites, highly transcribed genes, early replication, late replication, PMD) (**Figure 3c**), can be found here:

```console
genomic_features_permutation_test/permutation_based_visualization/circle_plot_all_feature_permutation_overlap.R
``` 

#### Investigating integrated mutational footprints

The code for investigating integrated mutational footprints (imfs) and plotting (**Figure 4a,b**) can be found here:
```console
integrated_mutational_footprints/investigate_imfs_and_create_plot_inputs.R
integrated_mutational_footprints/plot_signatures_imfs_overview.R
``` 

The code has also been used to create Supplementary Figures 12, 13a, 17, 18, and 19.

#### EOPC and LOPC-specific analyses

The code for EOPC and LOPC-specific analyses (**Figure 5 a,d-e**) can be found here:


##### Split data into EOPC/LOPC: 
```console
ppcg_andre/code/complex_signatures_EOPC_LOPC/split_cSV_data_into_EOPC_LOPC.R
``` 

##### Analyses and visualisation:

```console
ppcg_andre/code/complex_signatures_EOPC_LOPC/sigs_association_analysis_by_EOPC_LOPC.R
``` 

#### Complex SV summary statistics

##### SV counts per sample

The code for complex SV summary statistics including SV counts per sample and distinct complex SV per sample (Supplementary Figure 1) can be found here:

```console
summary_stats/summaryStats_cSVc_final.R
``` 

##### SV size density plots

The code for density plots of SV sizes in simple and complex SV context (Supplementary Figure 2) can be found here:

```console
summary_stats/cSVc_size_distributions.R
``` 

##### Cohort-level SV analysis

The code for cohort SV balance (Supplementary Figure 3) can be found here: 

```console
summary_stats/PPCG_cSV_QC.R
``` 

##### Complex SV breakpoints at cancer genes

The code for enrichment analysis of complex SV breakpoints at cancer genes (Supplementary Figure 4) can be found here:

```console
cancerGenes/cancerGenes_fisher_assoc.R
``` 

#### Multiple linear regression (cSV signatures/clusters against age)

The code for multiple linear regression between age and cSV signatures or clusters (Supplementary Figure 23) can be found here:

```console
clinical_association/cSV_clinical_association_final.R
``` 

### Assignment of SBS96 signatures

The R script for the assignment of SBS96 signatures can be found in the following location:

```console
assign_SBS_signatures/install_and_run_SigProfilerAssignment_v0.1.1.sh
assign_SBS_signatures/assign_signatures.py
```

### Assignment of ID83 signatures

The R script for the assignment of ID83 signatures can be found in the following location:

```console
assign_ID_signatures/install_and_run_SigProfilerAssignment_v0.1.1.sh
assign_ID_signatures/assign_signatures.py
```

### Defining and quantifying integrated mutational footprints (IMFs)

The R script for defining the 8 integrated mutational footprints (Extended Data Fig. 9), quantify their activities and assign the dominant IMF in each sample (**Figure 5a**) can be found here:

```console
imf_definitions_activities/0_cluster_imf_quantification.R
```
The R script for assessing the stability of IMF assignments to each sample (Supplementary Figure 31) can be found here:

```console
imf_definitions_activities/1_imf_assignment_stability.R
```

### Association analysis with genomic features

The code for analyses correlating signature exposures and IMFs with the presence/absence of driver mutations and deficiencies in DDR pathways (**Figures 2d-e**, **Figure 4c** and Supplementary Figure 14, Supplementary Figure 20, Supplementary Figure 29, Supplementary Figure 22, Extended Data Fig. 6) can be found:

```console
associations_genomic_features/1_association_signatures_drivers_DDRdefs.R
associations_genomic_features/3_association_IMFacts_drivers_DDRdefs.R
```
The code for analyses correlating signature exposures with genomic features (i.e. chromothripsis, kataegis, TDP, etc.), other covariates (i.e. age, country), and with clusters (**Figure 4**, Extended Data Fig. 6, Supplementary Figure 20, Supplementary Figure 30) can be found:
```console
associations_genomic_features/2_association_signatures_genomic_features.R 
associations_genomic_features/4_association_IMFacts_genomic_features.R 
```

### Association analysis with clinical outcomes

A detailed description of the clinical analyses, including biopsy timing and limitations of the HMF treatment-response analysis, is given in [`association_clinical_outcomes/README.md`](association_clinical_outcomes/README.md). Note that input file names in `input_data/` is given in that README.

We linked dominant IMFs to clinical variables of the PPCG cohort, including metastasis-free survival, Gleason grades, metastasis indicator and age (**Figure 5a**, and Supplementary Figure 24, Supplementary Figure 26-27, Extended Data Fig. 8a, 9a). This code can be found here:

```console
association_clinical_outcomes/1_association_clinical_outcomes.R
```

We then validated the link of NoCIN and late-to-early mutation ratio with better outcomes in the TCGA-PRAD cohort (Supplementary Figure 25 and Extended Data Fig. 9b). We first curated clinical data from TCGA & HMF cohorts. Data access should be requested to be able to extract and process TCGA & HMF data, and therefore reproduce the code. The code can be found here:

```console
association_clinical_outcomes/2_extract_clinical_data_validation_cohorts.R
association_clinical_outcomes/3_validation_tcga.R
```

We finally used the HMF cohort in a retrospective, hypothesis-generating emulated trial to explore the potential of IMF-based biomarkers to predict response to second-line ARPI versus taxane therapy (**Figure 5c**, Extended Data Fig. 9c and Supplementary Tables 3-5). In HMF, the sequenced biopsy was in almost all cases collected after the second-line treatment analysed; see [`association_clinical_outcomes/README.md`](association_clinical_outcomes/README.md) for details, supporting analyses and limitations. The code can be found here:

```console
association_clinical_outcomes/4_treatment_response_prediction_hmf.R
```

The code for exploring IMFs in multisamples from the same PPCG donor (**Figure 5b**) can be found here:

```console
association_clinical_outcomes/5_multi_samples_imf_assignment.R
``` 

### TARBS and Replication timing analyses

Code for AR binding sites analysis, including TARBS and NARBS ChromHMM status (Supplementary Figure 7e), and grouping TARBS by binding intensity calculated from Chip-seq data (Supplementary Figure 7f) can be found in: 
```console
TARBS_RT/001_AR_binding_intensity.R
```

Code for FOXA1/HOXB13 co-binding, ATAC-seq site signal matching, TARBS downsampleing and enhancer overlapping (Supplementary Figure 7b-d, Supplementary Figure 11a) can be found in: 
```console
TARBS_RT/003_ARBS_annotations.R
```

Code for ARBS mutation rate analysis, including SBS1 mutation rate and associated DNA methylation analysis (**Figure 3**), and mutation rate of all other signatures in ARBS and open chromatin sites (**Figure 3d**, Supplementary Figure 7a-f, Supplementary Figure 8, Supplementary Figure 10b, Supplementary Figure 11a) can be found in: 
```console
TARBS_RT/002_genome_regions.R
TARBS_RT/004_process_muts.R
TARBS_RT/007_ARBS_SBS1.R
TARBS_RT/013_ARBS_mut_rate.R
TARBS_RT/014_cluster_ARBS_compare.R
```

Code for running SigprofilerSimulator and processing output can be found in: 
```console
TARBS_RT/005_sigprofiler_simulator.R
TARBS_RT/006_simulator_output_process.R
```

Code for comparing trinucleotide frequencies between regions (Supplementary Figure 9) can be found in: 
```console
TARBS_RT/008_trinuc_profiles.R
```

Code for analysing replication timing bias of mutational process clusters and signatures (Extended Data Fig. 5) can be found in: 
```console
TARBS_RT/009_signature_RT.R
TARBS_RT/010_cluster_sig_RT.R
```

Code for analysing replication timing bias of location and mutations in ARBS (**Figure 3h**, Supplementary Figure 10a,c-d) can be found in: 
```console
TARBS_RT/011_TARBS_RT.R
```

Code for running SigprofilerSimulator and calculating corrected RT ratio in TCGA data can be found in: 
```console
TARBS_RT/101_TCGA_RT.R
TARBS_RT/102_TCGA_sigprofiler_simulator.R
TARBS_RT/103_TCGA_simulator_output_process.R
TARBS_RT/104_TCGA_RT_ratio.R
```

Code for SV and SNV motif analysis and potential hybrid site search (Supplementary Figure 11b-d) can be found in: 
```console
TARBS_RT/201_brkpt_gr.R
TARBS_RT/202_randomize_SVs.R
TARBS_RT/203_fused_sequence.R
TARBS_RT/204_run_fimo.R
TARBS_RT/205_SV_motif_overlap_run.sh
TARBS_RT/206_SV_motif_overlap.R
TARBS_RT/207_SV_of_interest.R
TARBS_RT/208_genes_by_fusion.R
TARBS_RT/209_snv_motifs.R
TARBS_RT/210_snv_motif_analysis.R
TARBS_RT/211_snv_alt_motifs.R
TARBS_RT/212_snv_annotations.R
TARBS_RT/213_motif_envir_analysis.R
TARBS_RT/214_new_combo_genes.R
```
