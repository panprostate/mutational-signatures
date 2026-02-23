# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# 1. Make sure conda and pip are installed and available
# -----------------------------------------------------------------------------

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# 2. Install SigProfilerAssignment version 0.1.1 
# -----------------------------------------------------------------------------
# Install from PyPi
SPAv="SPA_v0.1.1" # As name is used the short hash of the last commit on Github
conda create --name ${SPAv}
# HINT: The environment will be installed here:

SPAv="SPA_v0.1.1_python_3.10" # As name is used the short hash of the last commit on Github
conda create --name ${SPAv} python=3.10

# Activate the environment
conda activate ${SPAv}

# Install via pip
pip install SigProfilerAssignment==0.1.1

# Install the genome
>> python
from SigProfilerMatrixGenerator import install as genInstall
genInstall.install('GRCh37')

# Install the poppler binary using e.g. the following commands
conda install -c conda-forge poppler

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# 3. Run the signature assignment
# -----------------------------------------------------------------------------
# Prepare the script for running the assignment, by opening the 
# 'assign_signatures.py' script and 
# adding the path to the following files:
# - INPUT_FILES/SBS96_trinuc_context.tsv (trinucleotide matrix)
# - INPUT_FILES/SBS96_signatures.txt (signature definitions)
python assign_signatures.py
# The results are written to the directory specified in the 
# 'assign_signatures.py' script. Currently it is set to:
#  - OUTPUT_FILES/
