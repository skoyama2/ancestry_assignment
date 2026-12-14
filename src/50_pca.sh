#!/bin/bash
set -euo pipefail

dataset=$1

exec > ../log/${dataset}.50_pca.log 2>&1

plink2 \
  --pfile ../out/${dataset}.hgdp1kgp_shared \
  --indep-pairwise 1000 100 0.2 \
  --out ../out/${dataset}.hgdp1kgp_shared

plink2 \
  --pfile ../out/${dataset}.hgdp1kgp_shared \
  --freq counts \
  --extract ../out/${dataset}.hgdp1kgp_shared.prune.in \
  --pca allele-wts 10 vcols=chrom,ref,alt \
  --out ../out/${dataset}.hgdp1kgp_shared

# Score from stored dosages when available, otherwise from GT hardcalls.
# Apply the same projection to cohort and reference samples.
plink2 \
  --pfile ../out/${dataset}.qced.shared \
  --read-freq ../out/${dataset}.hgdp1kgp_shared.acount \
  --score ../out/${dataset}.hgdp1kgp_shared.eigenvec.allele 2 5 \
    header-read no-mean-imputation variance-standardize \
  --score-col-nums 6-15 \
  --out ../out/${dataset}.qced.shared

plink2 \
  --pfile ../out/${dataset}.hgdp1kgp_shared \
  --read-freq ../out/${dataset}.hgdp1kgp_shared.acount \
  --score ../out/${dataset}.hgdp1kgp_shared.eigenvec.allele 2 5 \
    header-read no-mean-imputation variance-standardize \
  --score-col-nums 6-15 \
  --out ../out/${dataset}.hgdp1kgp_shared

plink2 \
  --pfile ../out/${dataset}.qced.shared \
  --extract ../out/${dataset}.hgdp1kgp_shared.prune.in \
  --pca allele-wts 10 vcols=chrom,ref,alt \
  --out ../out/${dataset}.qced.shared.insample
