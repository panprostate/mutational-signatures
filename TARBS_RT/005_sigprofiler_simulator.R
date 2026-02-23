#' Generate simulated mutations using SigProfilerSimulator
source('TARBS_RT/000_TARBS_RT_utils.R')
library(SigProfilerSimulatorR)


# Output directory for simulations
sim_dir = paste0(input_dir, '/sigprofiler_simulator/simulator')

# Run simulator
SigProfilerSimulatorR(
    project = 'PPCG_WG_simulation',
    project_path = sim_dir, 
    genome = 'GRCh37',
    contexts = c('96', 'ID', 'DBS'),
    exome = FALSE,
    gender = 'male'
)
