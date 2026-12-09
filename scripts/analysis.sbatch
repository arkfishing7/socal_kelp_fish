#!/bin/bash
#SBATCH --job-name=Socal_Kelp_Fish
#SBATCH --partition=compute
#SBATCH --account=nereus
#SBATCH --output=output_%j.log     
#SBATCH --error=error_%j.log       
#SBATCH --time=04:00:00             # Time limit (HH:MM:SS)
#SBATCH --nodes=1                   # Number of nodes
#SBATCH --ntasks-per-node=1         # Tasks per node
#SBATCH --cpus-per-task=1           # CPUs per task
#SBATCH --mem=16G                   # Memory per node

# Stop on the first error
set -euo pipefail

# Load required modules (inside the script, after the directives)
module purge
module load R/4.6.1 #update based on who's home in talapus

# Change to working directory
cd /projects/nereus/akapla/socal_kelp_fish
mkdir -p results/{figures/{interspecies/{PCA,PCSA,WUIC},intraspecies/{all,facial,body,vertebrae}},tables}

# Run your program
Rscript scripts/interspecies_analysis.r
Rscript scripts/intraspecies_analysis.r

conda deactivate 