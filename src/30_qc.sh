#!/bin/bash
set -euo pipefail

dataset=$1

exec > ../log/${dataset}.30_qc.log 2>&1

plink2 \
  --pfile ../data/${dataset} \
  --autosome \
  --maf 0.01 \
  --hwe 1e-6 \
  --exclude bed0 ../data/b38_highld.bed \
  --max-alleles 2 \
  --snps-only just-acgt \
  --set-all-var-ids '@:#:$r:$a' \
  --make-pgen \
  --write-snplist \
  --out ../out/${dataset}.qced
