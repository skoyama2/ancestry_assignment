# GRCh38 ancestry analysis

This workflow takes one merged PLINK 2 cohort fileset, matches it to HGDP/1000 Genomes, and assigns population labels using PCA, kNN, and a random forest.

## Layout

Run all commands with `ancestry/src` as the working directory. The scripts share sibling directories:

```text
ancestry/
├── src/
│   ├── 10_download.sh
│   ├── 20_kgp.R
│   ├── 30_qc.sh
│   ├── 40_kgp.sh
│   ├── 50_pca.sh
│   └── 60_train.R
├── data/       # External inputs
├── tmp/        # Intermediate files
├── log/        # Console output and R logs
└── out/        # QC/PCA results, predictions, and plots
```

## Required cohort input

`DATASET` is the common filename prefix. Use letters, numbers, underscores, and hyphens; shell arguments are unquoted. For `cohort01`, supply these three matching files:

```text
../data/cohort01.pgen
../data/cohort01.pvar
../data/cohort01.psam
```

`30_qc.sh` expects **one merged PGEN fileset containing all chromosomes, prefiltered to MAF >= 0.01**. Chromosome-by-chromosome cohort conversion and merging are performed upstream. No cohort BCFs or manifest are required by this workflow.

Use GRCh38 coordinates, sorted variants, matching REF/ALT representations, and unique sample IIDs. The ancestry analysis uses autosomes 1-22; sex chromosomes, if present in the merged input, are excluded. `30_qc.sh` retains the MAF >= 0.01 filter along with HWE p >= 1e-6, biallelic A/C/G/T SNPs, and exclusion of high-LD regions. Variant IDs are set to `CHROM:POS:REF:ALT`.

## Dosage and GT

- If the PGEN contains dosages imported from DS, they are preserved and used for dosage-aware operations, including PCA and projection.
- Where no dosage is stored, PLINK uses the GT hardcall. A GT-only PGEN from WGS or an array is valid input and uses the same commands.
- DS must have been retained when creating the input PGEN, for example with `dosage=DS` during VCF/BCF import. Dosages discarded upstream cannot be recovered from a GT-only PGEN.
- There is no imputation R² filter in this workflow. Apply any required imputation-quality filtering upstream. HWE uses hardcalls, and LD pruning is performed on the reference hardcalls.

The scripts use `--pfile` and preserve dosage with `--make-pgen`; no separate DS/GT switch is needed. See the [PLINK data management](https://www.cog-genomics.org/plink/2.0/data) and [scoring documentation](https://www.cog-genomics.org/plink/2.0/score).

## Requirements and reference inputs

Required tools: `bash`, `plink2`, and `Rscript`. Reference downloads also use `gcloud` and `curl`. Required R packages: `class`, `patchwork`, `tidyverse`, `data.table`, and `randomForest`.

Place these shared reference files in `../data`, or download them with step 10:

- `gnomad_meta_updated.tsv`
- `b38_highld.bed`
- `hgdp1kgp_chrN.filtered.SNV_INDEL.phased.shapeit5.bcf` for chromosomes 1-22

## Execution

Run the following from `ancestry/src`. Step 10 creates the shared `data`, `tmp`, `log`, and `out` directories before downloading reference files. Place the merged, MAF-filtered cohort fileset in `../data` before running step 30.

```bash
bash 10_download.sh {1..22}

Rscript 20_kgp.R > ../log/20_kgp.log 2>&1

bash 30_qc.sh cohort01

bash 40_kgp.sh cohort01 {1..22}

bash 50_pca.sh cohort01

Rscript 60_train.R cohort01 > ../log/cohort01.60_train.log 2>&1
```

Git does not track empty directories. If reference files are already available and you skip step 10, run `mkdir -p ../data ../{tmp,log,out}` once before step 20. Later scripts assume these directories exist.

Step 40 still merges the chromosome-specific reference files after matching them to the cohort. Its chromosome arguments select the reference files, not cohort inputs.

## Processing and outputs

| Script | Main processing and outputs |
| --- | --- |
| `10_download.sh` | Create shared directories and download reference metadata, high-LD BED, and reference BCFs into `../data` |
| `20_kgp.R` | Select released samples excluding `oth`; combine `nfe` and `fin` into `eur`; write reference labels and a keep list |
| `30_qc.sh` | Read the merged cohort PGEN, retain dosages/hardcalls, apply the filters above, and write `../out/cohort01.qced.*` |
| `40_kgp.sh` | Apply reference MAC >= 5 and match variants; write `cohort01.hgdp1kgp_shared.*` and `cohort01.qced.shared.*` in `../out` |
| `50_pca.sh` | Reference LD pruning (`1000 100 0.2`), 10 reference PCs, projections of both groups, and within-cohort PCA |
| `60_train.R` | kNN and a 10,000-tree random forest; write `cohort01.ancestry.tsv`, `cohort01.PCs_KGP.tsv`, `cohort01.PCs_InSample.tsv`, four PNG plots, and `cohort01.outlier.txt` in `../out` |

Settings remain directly in the commands. To change PC count, update both PCA commands, score-column ranges, and the PC selection/model/plots in `60_train.R`. The original seed (`1111`), RF confidence thresholds, and within-cohort outlier cutoff (`abs(PC) > 0.4`) are retained. RF values are vote fractions, not calibrated probabilities. `high_quality` is retained in reference metadata but is not used as a filter.

Console output is captured in `../log`. Native PLINK `.log` files remain beside their `--out` prefix in `../out` or `../tmp`; they are not moved. A later command using the same output prefix overwrites that native log. Dataset-specific outputs include the dataset ID; reference inputs are shared. Reruns overwrite outputs, so do not run the same script concurrently for the same dataset. Arguments are read directly without custom usage checks. Error handling relies on normal tool failures and a few sample-ID checks. There are no separate validation scripts or automatic retries.

## Data sources and validation

- Metadata: `gs://gcp-public-data--gnomad/release/3.1/secondary_analyses/hgdp_1kg_v2/metadata_and_qc/gnomad_meta_updated.tsv` (gnomAD 3.1 / HGDP+1KG v2).
- Reference BCFs: `gs://gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/` (SHAPEIT5 phased v2).
- High-LD regions: [GRCh38 b38_highld.bed](https://raw.githubusercontent.com/skoyama2/example_inputs/refs/heads/main/hg38/b38_highld.bed), from the mutable `main` branch.

See [VALIDATION.md](VALIDATION.md) for the checks performed on this version.
