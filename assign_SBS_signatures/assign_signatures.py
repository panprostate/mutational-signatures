# Import Analyzer from SigProfilerAssignment
from SigProfilerAssignment import Analyzer as Analyze

# Assign SBS96 signatures
Analyze.cosmic_fit(samples="INPUT_FILES/SBS96_trinuc_context.tsv", 
                   output="OUTPUT_FILES", 
                   input_type="matrix", 
                   context_type="96",
                   collapse_to_SBS96=True, 
                   exome=False,
                   genome_build="GRCh37",
                   signature_database="INPUT_FILES/SBS96_signatures.txt",
                   exclude_signature_subgroups=None, 
                   export_probabilities=True,
                   export_probabilities_per_mutation=True, 
                   make_plots=True,
                   sample_reconstruction_plots=True, 
                   verbose=False)
