# Validation record

Date: 2026-12-14. These checks cover the merged-PGEN input workflow, with all scripts run from the shared `src` directory.

## Merged PGEN input

- Synthetic inputs contained 80 cohort samples, 90 reference samples, and all 22 autosomes.
- Upstream preparation applied MAF >= 0.01 to the merged cohort and retained 660 SNPs. A deliberately added variant with MAF 0.00625 was removed before entering the workflow.
- Two matching PGEN/PVAR/PSAM filesets were tested: one retaining DS and one containing GT hardcalls only. PLINK `--pgen-info` confirmed dosage presence in the first and absence in the second.
- Both inputs completed QC, reference matching, PCA, and prediction. QC retained 660 SNPs, and reference LD pruning retained 659. Each run used 10 PCs and 10,000 random-forest trees and produced predictions for 80 unique IIDs plus four PNG plots.
- The cohort PSAM contained a nonzero FID column; the downstream R scripts selected IID and PC columns correctly.

## DS priority and GT fallback

- The mixed input included 220 variants with GT only. Their values were preserved alongside variants with DS.
- Exported dosage values were identical before and after QC/reference matching. Of 52,800 sample-variant values, 24,434 differed from the nearest integer by more than 0.001.
- Projection scores were independently recomputed from the reference allele counts, PCA allele weights, and cohort dosage or GT matrices.
- The maximum difference from PLINK was 1.21e-6 for DS input and 4.96e-8 for GT-only input. The DS comparison accounted for four-decimal rounding in exported VCF dosages; both comparisons passed their rounding bounds.
- Using DS changed projected scores relative to using GT alone, with a maximum difference of 0.00104299. Together with the direct calculation, this confirms that stored dosages are used instead of being silently discarded.

## Syntax and environment

All four shell scripts passed `bash -n`. Both R scripts parsed successfully. No validation scripts or extra checks were added to the production workflow.

The run used PLINK v2.0.0-a.5.19 M1 (24 Nov 2024), R 4.4.1, tidyverse 2.0.0, data.table 1.18.2.1, class 7.3-22, patchwork 1.3.2, and randomForest 4.7-1.2. Fixture preparation and dosage export checks used bcftools/htslib 1.25. Some R packages emitted build-version warnings; the runs completed successfully.

The test copy, fixture-generation script, comparison script, inputs, logs, and outputs are in `/private/tmp/ancestry-pgen-validation-20261214`. Dataset IDs were `dosage` and `gt_only`. Training used `R_LIBS=/private/tmp/ancestry-r-library` for the temporary randomForest installation. Temporary files may not be retained long term; install the required packages in your intended execution environment.

## Not run

No real-data downloads, production analyses, large-cohort performance tests, or container tests were performed. Reference downloading received syntax checks only. These synthetic checks establish data handling and execution, not ancestry prediction accuracy or the suitability of QC thresholds for a real cohort.
