#!/bin/sh
#SBATCH --partition=general

#SBATCH --nodes=1

#SBATCH --ntasks=1

#SBATCH --mem=32G

#SBATCH --time=36:00:00

#SBATCH --job-name=humanN4/5

#SBATCH --output=humanN4/5.out

#SBATCH --mail-type=ALL 

module load miniforge
conda activate biobakery3
humann_test
cd /users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/bacteria/W4and5
INDIR=/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/bacteria/W4and5
echo $INDIR
OUTDIR=/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output
echo $outdir
for file in *; do 
	humann --input $file --output $OUTDIR --metaphlan-options "--bowtie2db /users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/humannData  --index mpa_v30_CHOCOPhlAn_201901";
done



