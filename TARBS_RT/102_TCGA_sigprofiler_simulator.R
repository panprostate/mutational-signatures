#' Run SigProfilerSimulator on TCGA mutations
source('TARBS_RT/000_TARBS_RT_utils.R')
library(SigProfilerSimulatorR)


hg19_vcf_dir = paste0(input_dir, '/TCGA/TCGA_sigprofiler_simulator')


# --- Run SigProfilerSimulator ---
SigProfilerSimulatorR(
    project = 'TCGA_prostate_simulation',
    project_path = hg19_vcf_dir, 
    genome = 'GRCh37',
    contexts = c('96', 'ID', 'DBS'),
    exome = FALSE,
    gender = 'male'
)

