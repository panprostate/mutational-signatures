#!/bin/bash  
#SBATCH --job-name=plmpsst2
#SBATCH --output=output_%j.log
#SBATCH --error=error_%j.err
#SBATCH --time=15:00:00
#SBATCH --partition=normal_prio
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --mem=1000G

module load bedtools/2.27.1
module load miniconda/24.5.0 

source activate /home/gdn417/miniconda3/envs/Palimpsest2/


#source /home/people/anviol/miniconda3/etc/profile.d/conda.sh
#conda activate Palimpsest2


Rscript /projects/weischenfeldt_lab-AUDIT/data/prostate/ppcg/code/code_raw/palimpsest/palimpsest_v200/SV_sig_analysis_Palimpsest_v200.R -n 100 -s 12 -d "/projects/weischenfeldt_lab-AUDIT/data/prostate/ppcg/code/code_raw/palimpsest/data/PPCG_mergedFiles.csv" -o "/projects/weischenfeldt_lab-AUDIT/data/prostate/ppcg/code/code_raw/palimpsest/results/palimpsest_v200/"
