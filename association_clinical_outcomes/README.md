## Association with clinical outcomes

This folder contains the code for the clinical analyses in Gruber et al., *Nature* (2026),
[https://doi.org/10.1038/s41586-026-10468-w](https://doi.org/10.1038/s41586-026-10468-w).

| Script | Analysis |
|---|---|
| `1_association_clinical_outcomes.R` | Dominant IMFs and metastasis-free survival, Gleason grade, metastasis status and age (PPCG) | 
| `2_extract_clinical_data_validation_cohorts.R` | Curation of clinical data from TCGA-PRAD and HMF (requires controlled access) | 
| `3_validation_tcga.R` | Non-CIN status and late-to-early mutation ratio in TCGA-PRAD |
| `4_treatment_response_prediction_hmf.R` | Emulated trial of second-line ARPI versus taxane in HMF |
| `5_multi_samples_imf_assignment.R` | IMFs in multiple samples from the same PPCG donor |

**Note on file names.** Input files in `input_data/` mapping to the published figures is:

| File in `input_data/` | Published figure |
|---|---|
| `Fig5b_mfs_imf.tsv` | Fig. 5a |
| `Fig5c_multisample.tsv` | Fig. 5b |
| `Fig5d_imf6_ttf_hmf.tsv`, `Fig5d_other_ttf_hmf.tsv` | Fig. 5c |
| `EXDFig8a_mfs_cin.tsv` | Extended Data Fig. 9a |
| `EXDFig8b_bcr_cin_tcga.tsv` | Extended Data Fig. 9b |
| `EXDFig8c_ttf_2ndline_hmf.tsv` | Extended Data Fig. 9c |

---

### Treatment-response analysis in the HMF metastatic cohort (Fig. 5c)

#### Status: hypothesis generating

The second-line ARPI versus taxane comparison in the Hartwig Medical Foundation (HMF) cohort is an
exploratory, retrospective analysis. The paper states this explicitly:

- Results: *"As our trial emulation analyses are retrospective and observational, with limited
  subgroup sizes, these findings should be viewed as hypothesis generating and warrant prospective
  biomarker-driven validation."*
- Results: IMFs *"show potential to predict therapeutic response in the metastatic setting"*.
- Discussion: *"While these findings are encouraging towards addressing an urgent clinical unmet
  need, more extensive and well-powered prospective biomarker-driven studies are warranted."*
- Methods: *"Clinical response data covered the full treatment history, although records before
  enrolment were acknowledged to be less accurate and comprehensive than post-enrolment information."*

Where the paper describes IMF6 as "predictive" (Abstract, Discussion, Extended Data Table 1), this
should be read within the framework above. The result is an association observed in an emulated trial
design, not a validated predictive biomarker, and it should not be used to guide treatment.

#### Analysed specimen and treatment line

**Specimen** For each HMF patient, IMF activities were quantified on the earliest-dated
WGS metastatic biopsy available in HMF (`first_biopsyDate` in
`2_extract_clinical_data_validation_cohorts.R`). This was confirmed with HMF metadata for all eligible prostate cancer patients (n = 274). The sample analysed was always the earliest dated biopsy. One patient among the 119 analysed (was not used and was not IMF6-high) also has a specimen with no recorded biopsy date.

**Treatment line** To compare a single, comparable decision point and to adjust for first-line
therapy, we analysed the **second treatment line in each patient's full clinical history**
(treatments labelled `biopsyState = "Pre"`), with Cox models stratified by first-line therapy.

**Consequence for timing** HMF patients are biopsied at enrolment, which is almost exclusively after several lines of treatment. The IMF6 values used in Fig. 5c were, therefore, in almost all cases measured on biopsies
collected **after** second-line treatment:

In the IMF6-high group, the median time from second-line start to biopsy was 711 days, and from second-line end to biopsy 374 days. None of the 25 IMF6-high patients has another sequenced specimen in HMF, so IMF6 status before second-line therapy cannot be determined for these patients.

The analysis in Fig. 5c is therefore tests whether **IMF6 measured after second-line therapy is associated with second-line outcome**. Interpreting this as prediction of response at the time of treatment selection relies on the assumption that IMF6 status is stable over the course of therapy.

##### Relation to Thompson et al., *Nat. Genet.* 2025, (ref 60)

We adopted the target-trial-emulation framework, the power analysis and the definition of time to treatment failure (TTF) from Thompson et al, Nat  Genet, 2025, all analyses were performed anew. The analysis carried out in Thompson et al analysed treatment lines that started after the sequenced sample was collected. We did not apply that criterion, because only 3 of 119 patients in this table were biopsied on or before second-line start (none IMF6-high).
Note also that in Thompson et al, a pre-treatment measurement remained informative for later treatment lines, whereas here a post-treatment measurement is taken to reflect the tumour's earlier state.

#### The stability assumption and supporting analyses

The underlying assumption is that IMF6 reflects genomic instability that becomes fixed early in tumour evolution and is not substantially altered by intervening therapy. 

IMF6 activity in the 119 patients analysed versus:

| Variable | Spearman rho | P |
|---|---|---|
| Time from second-line start to biopsy | 0.06 | 0.51 |
| Time from second-line end to biopsy | 0.05 | 0.62 |
| Time from end of last treatment to biopsy | −0.06 | 0.50 |
| Number of treatment lines before biopsy | 0.08 | 0.39 |

IMF6 activity versus prior treatment exposure, across 240 HMF prostate cancer biopsies with prior systemic therapy:

| Prior exposure | P | Comment |
|---|---|---|
| Taxanes | 0.87 | |
| ARPIs | 0.43 | |
| ADT / LHRH agonists | 0.29 | |
| Radiotherapy | 0.06 | Borderline |
| First-generation AR antagonists | 0.019 | Not significant after multiple-testing correction or adjustment for other exposures and number of lines (P = 0.11) |

IMF6 was not associated with the cumulative duration of any of these exposures, and in a
multivariable model no prior treatment exposure predicted IMF6-high status.

### Limitations

- Retrospective and observational, with small subgroups (IMF6-high n = 25: 12 ARPI, 13 taxane). 
- IMF6 was measured after second-line therapy in all IMF6-high patients, and after the TTF event in 18 of 25. 
- No paired pre- and post-treatment biopsies are available for the IMF6-high patients
- Prospective validation in pre-treatment biopsies is required before IMF6 can be considered a  predictive biomarker.

