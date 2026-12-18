#!/bin/sh

#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=32G
#SBATCH --time=36:00:00
#SBATCH --job-name=humanN_normalization
#SBATCH --output=humanN_norm.out
#SBATCH --mail-type=ALL 


module load miniforge

conda activate biobakery3

cd /users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output/gene_families

INDIR=/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output/gene_families

echo $INDIR

OUTDIR=/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output/normalized

echo $OUTDIR

for file in *; do 
	base=$(basename "$file" _genefamilies.tsv)
	humann_renorm_table --input $file --output $OUTDIR/${base}_genefamilies_relab.tsv --units relab
done
