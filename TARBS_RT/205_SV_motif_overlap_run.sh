#!/bin/bash
Rscript ./TARBS_RT/206_SV_motif_overlap.R --simulation_name observed
# Run SV motif overlap for observed and all randomized iterations
for i in {1..100}; do
    iter_name="iter$i"
    Rscript ./TARBS_RT/206_SV_motif_overlap.R --simulation_name $iter_name
done
