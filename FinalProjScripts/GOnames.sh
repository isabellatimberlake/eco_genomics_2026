#!/bin/sh

#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=32G
#SBATCH --time=36:00:00
#SBATCH --job-name=geneO_map
#SBATCH --output=geneO_map.out
#SBATCH --mail-type=ALL 

module load miniforge

conda activate biobakery3

cd /users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output/normalized/GO

INDIR=/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output/normalized/GO

echo $INDIR

OUTDIR=/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output/GO_gene_fams

echo $OUTDIR


for file in *; do
        humann_rename_table \
  --input $file\

  --names go \

  --output $OUTDIR/${file}_go_named.tsv
done
