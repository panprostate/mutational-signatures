# PPCG mutational processes

This repository contains software and analysis code used for the publication XXX

Test commit.

## Content

`0_supplementary_descriptive_analyses.R` code for REMARK diagram (Fig S1), purities distribution (Fig S31), and exposures of CX signatures in the cohort (Fig S2)

`1_association_signatures_drivers_DDRdefs.R` code for analyses correlating signature exposures and clusters with the presence/absence of driver mutations and deficiencies in DDR pathways (Figures 2, S22, S23, S24, 4)

`2_association_signatures_clusters_genomic_features.R` code for analyses correlating signature exposures with genomic features (i.e. chromothripsis, kataegis, TDP, etc.), other covariates (i.e. age, country), and with clusters (Figures S10, S22, S29, 4)

`3_sample_assignments_to_clusters.R` and `permutation_test_cluster_assignments.py` code for assigning clusters to samples. This indicates the dominant mutational process in each sample. These assignments are then used for linking mutational processes to clinical outcomes.

`4_association_clinical_outcomes.R` code for analyses correlating mutational processes with clinical outcomes (metastasis-free survival, gleason grades, metastasis indicator and age)





