#!/bin/bash
set -euo pipefail

dataset=$1
shift

exec > ../log/${dataset}.40_kgp.log 2>&1

# Convert the reference, then retain cohort variants and labeled reference samples.
for chr in $@; do
  plink2 \
    --bcf ../data/hgdp1kgp_chr${chr}.filtered.SNV_INDEL.phased.shapeit5.bcf \
    --const-fid 0 \
    --chr $chr \
    --max-alleles 2 \
    --snps-only just-acgt \
    --make-pgen \
    --set-all-var-ids '@:#:$r:$a' \
    --out ../tmp/${dataset}.hgdp1kgp_chr${chr}

  plink2 \
    --pfile ../tmp/${dataset}.hgdp1kgp_chr${chr} \
    --extract ../out/${dataset}.qced.snplist \
    --keep ../out/gnomad_meta_ancestry.keep \
    --mac 5 \
    --make-pgen \
    --out ../tmp/${dataset}.hgdp1kgp_shared_chr${chr}

done

for chr in $@; do
  printf '../tmp/%s.hgdp1kgp_shared_chr%s\n' $dataset $chr
done > ../tmp/${dataset}.hgdp1kgp_merge_list.txt

plink2 \
  --pmerge-list ../tmp/${dataset}.hgdp1kgp_merge_list.txt \
  --make-pgen \
  --write-snplist \
  --out ../out/${dataset}.hgdp1kgp_shared

plink2 \
  --pfile ../out/${dataset}.qced \
  --extract ../out/${dataset}.hgdp1kgp_shared.snplist \
  --make-pgen \
  --out ../out/${dataset}.qced.shared
