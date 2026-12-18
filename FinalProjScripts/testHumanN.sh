#!/bin/sh



#SBATCH --partition=general

#SBATCH --nodes=1

#SBATCH --ntasks=1

#SBATCH --mem=12G

#SBATCH --time=4:00:00

#SBATCH --job-name=humanNtest

#SBATCH --output=humanNtest.out

#SBATCH --mail-type=ALL 

module load miniforge
conda activate biobakery3
humann_test
cd /users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata
INDIR=/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/test/D_E1.bacteria_1.fq.gz
echo $INDIR
OUTDIR=/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output
humann --input $INDIR --output $OUTDIR --protein-database /users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/humannData

