#!/bin/bash
set -euo pipefail

dataset=$1

pca_maf=$(Rscript -e '
  psam = data.table::fread(commandArgs(TRUE)[1])
  maf = max(0.01, 0.25 / sqrt(nrow(psam)))
  cat(ceiling(maf * 1e6) / 1e6)
' ../data/${dataset}.psam)

./plink2 \
  --pfile ../data/${dataset} \
  --autosome \
  --maf ${pca_maf} \
  --hwe 1e-6 \
  --exclude bed0 ../data/b38_highld.bed \
  --max-alleles 2 \
  --snps-only just-acgt \
  --set-all-var-ids '@:#:$r:$a' \
  --make-pgen \
  --write-snplist \
  --out ../out/${dataset}.qced
