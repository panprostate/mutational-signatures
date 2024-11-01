# PPCG mutational processes

This repository contains software and analysis code used for the publication XXX

Test commit.

## Content

`0_supplementary_descriptive_analyses.R` code for REMARK diagram (Fig S1), purities distribution (Fig S31), and exposures of CX signatures in the cohort (Fig S2)

`1_association_signatures_drivers_DDRdefs.R` code for analyses correlating signature exposures and clusters with the presence/absence of driver mutations and deficiencies in DDR pathways (Figures 2, S22, S23, S24, 4)

`2_association_signatures_clusters_genomic_features.R` code for analyses correlating signature exposures with genomic features (i.e. chromothripsis, kataegis, TDP, etc.), other covariates (i.e. age, country), and with clusters (Figures S10, S22, S29, 4)

`3_sample_assignments_to_clusters.R` and `permutation_test_cluster_assignments.py` code for assigning clusters to samples. This indicates the dominant mutational process in each sample. These assignments are then used for linking mutational processes to clinical outcomes.

`4_association_clinical_outcomes.R` code for analyses correlating mutational processes with clinical outcomes (metastasis-free survival, gleason grades, metastasis indicator and age)

`TARBS_RT/001_AR_binding_intensity.R` code for AR binding sites analysis (Supp Fig 12e,f)

`TARBS_RT/002_process_muts.R` code for pre-processing mutations

`TARBS_RT/003_ARBS_SBS1.R` code for SBS1 mutation rate and DNA methylation in ARBS (Fig 3e,f) 

`TARBS_RT/004_trinuc_profiles.R` code for Comparing trinucleotide frequencies between regions (Supp Fig 14)

`TARBS_RT/005_cluster_sig_RT.R` code for Replication timing bias of mutational process clusters and signatures (Supp Fig 15) 

`TARBS_RT/006_ARBS_RT.R` code for Replication timing bias of location and mutations in ARBS (Fig 3h, Supp Fig 16a,c-d)

`TARBS_RT/007_RT_quartiles.R` code for Mutation rate associations between replication timing and mutational process clusters (Supp Fig 30)

`TARBS_RT/008_ARBS_mut_rate.R` code for Mutation rate of ARBS and open chromatin sites (Fig 3d, Supp Fig 12a-d, Supp Fig 13, Supp Fig 16b)

