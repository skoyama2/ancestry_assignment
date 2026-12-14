#!/bin/bash
set -euo pipefail

mkdir -p ../data ../{tmp,log,out}
exec > ../log/reference.10_download.log 2>&1

# Download the original reference metadata and GRCh38 high-LD regions.
gcloud storage cp \
  gs://gcp-public-data--gnomad/release/3.1/secondary_analyses/hgdp_1kg_v2/metadata_and_qc/gnomad_meta_updated.tsv \
  ../data/gnomad_meta_updated.tsv

curl --fail --location \
  https://raw.githubusercontent.com/skoyama2/example_inputs/refs/heads/main/hg38/b38_highld.bed \
  --output ../data/b38_highld.bed

dir=gs://gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2

for chr in $@; do
  gcloud storage cp \
    ${dir}/hgdp1kgp_chr${chr}.filtered.SNV_INDEL.phased.shapeit5.bcf \
    ../data/
done
