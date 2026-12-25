# Childhood blood DNA methylation and prenatal GDM exposure

This repository contains study-specific reanalysis code for a matched cohort of 60 children. It covers regional methylation, sex interactions, paired phenotype comparisons, sensitivity models, label shuffles, methylation signature scores (MSS), five-fold cross-validation and indirect associations. The workflow starts from archived study inputs. Raw sequencing alignment and untargeted metabolomics processing are outside this release.

## Quick check with public inputs

Run the following from the repository root with Python 3.10 or later. No participant data are needed for this check.

    python compare_pinney.py candidate_DMRs_hg38.csv pinney_hg38.csv

The reference file contains harmonised one-based inclusive hg38 coordinates derived from Pinney et al. (2020), doi:10.1210/clinem/dgaa466, supplementary tables 5 and 9–11. The comparison uses 70 DMRs and 483 eligible CpG entries representing 477 positions. Expected counts are zero overlapping region pairs and zero eligible CpG overlaps across 38 study candidates. The original genome-build conversion is upstream of this script.

## Inputs and software

- `clinical.xlsx`, `matched.csv` and `sample_info.xlsx` stand for the authorised linked clinical workbook, original matching export and overall WGBS sample annotation. Keep their original sheet structure and column names. `bismark.RData` stands for the overall archived Bsseq object.
- `PROJECT` stands for the archive directory containing `DMR_mean_all.xlsx`, `DMR_mean_male.xlsx`, `DMR_mean_female.xlsx`, the three `MRS-表型-*.xlsx` outputs and `森林图.xlsx`.
- `WGBS` stands for the WGBS archive with the three stratum directories, their `RData/bismark.RData` and Metilene results, the overall sample metadata and the 60 original CpG reports in `GDM_ALL`. The sequence archive accession is HRA013107. The linked phenotypes and intermediate matrices require authorised study access.
- `candidate_DMRs_hg38.csv` and `audited_dmr_inputs.xlsx` contain the aggregate interval definitions.
- The cohort reanalyses used R 4.4.3 with `bsseq`, `openxlsx`, `clubSandwich`, `ggplot2` and `mediation`. The Python entry points require Python 3.10 or later and `openpyxl`. The full label-shuffle workflow uses Linux with a C++ compiler, OpenMP, zlib development headers and Metilene v0.2-8 on `PATH`. Allow approximately 55 GB for the shuffle working directory.

## Commands

Run each group from the extracted directory and replace input examples with the corresponding authorised paths. The commands create working outputs. Participant-level intermediates from the cohort scripts should stay with the study records.

### Regional GDM-by-sex interaction and age-six phenotypes

```sh
Rscript interactions/fit_dmr_interactions.R bismark.RData sample_info.xlsx candidate_DMRs_hg38.csv DMR_mean_all.xlsx work/interactions
Rscript phenotypes/analyze_table1.R clinical.xlsx matched.csv sample_info.xlsx work/table1
```

### Fixed-interval sensitivity analyses

```sh
Rscript sensitivity/extract_dmr_methylation.R WGBS audited_dmr_inputs.xlsx work/sensitivity
Rscript sensitivity/fit_dmr_sensitivity.R work/sensitivity/dmr_inputs.rds clinical.xlsx matched.csv work/sensitivity
Rscript sensitivity/plot_dmr_sensitivity.R work/sensitivity/sensitivity_details.tsv work/sensitivity/sensitivity_comparison.png
```

### MSS associations and indirect associations in boys

```sh
python scores/prepare_mss_data.py PROJECT clinical.xlsx matched.csv sample_info.xlsx audited_dmr_inputs.xlsx work/mss
Rscript scores/fit_mss_phenotypes.R work/mss
Rscript scores/plot_mss_phenotypes.R work/mss/mss_models.tsv work/mss/mss_gdm_forest.png
python scores/prepare_boys_mediation.py clinical.xlsx matched.csv sample_info.xlsx DMR_mean_male.xlsx audited_dmr_inputs.xlsx work/mediation
Rscript scores/fit_boys_mediation.R work/mediation
Rscript scores/plot_boys_mediation.R work/mediation/mediation_results.tsv work/mediation/mediation_effects.png
```

### Full selection under matched-pair label shuffles

```sh
Rscript permutation/export_counts.R WGBS matched.csv work/permutation
python3 permutation/rerun.py work/permutation WGBS
```

The workflow includes locus coverage filtering under each labelling, DSS model fitting, leave-one-out recovery and integration with independently rerun Metilene calls for the same labelling.


### Matched five-fold MSS cross-validation

Run the MSS preparation and phenotype model commands above first. Run the export_counts.R step to generate the ordered design and report manifest. The two shuffled-label scans are optional for cross-validation. Use a new private output directory on Linux and keep the repository as the working directory when launching this command.

    python3 cross_validation/run.py WGBS clinical.xlsx matched.csv work/permutation work/mss work/cv

The driver compiles the C++ programs and reads the 60 gzipped CpG reports in manifest order. Keep all intermediate files outside public version control. Use the original column labels and report filenames. The example arguments are paths, with WGBS pointing to the directory containing GDM_ALL. Use a UTF-8 environment.

1. cvpairs.py reconstructs the 30 pairs and assigns six intact pairs per fold using seed 731208. Exposure and sex counts are balanced across folds. Cell-composition PCs are archived covariates derived in the cohort.
2. cvfilter.cpp and cvflow.py repeat coverage filtering, the C++ implementation of the DSS-style scan, local leave-one-child-out recovery and Metilene overlap in training children only. Each analysis uses all 22 autosomes. The overall and sex-stratified analyses share the same folds.
3. Each training set defines regional directions and the mean and SD for standardising its signed regional mean score. Children require a value at every selected region. Missing scores are recorded as NA. The study run yielded 60 overall scores, 31 boys’ scores and 28 girls’ scores.
4. cvfinish.py checks the fold rosters and collects predictions. cvfit.R pools and rescales out-of-fold scores within each group. Models include maternal age, pre-pregnancy BMI, cell-composition PCs and sex overall, with a second model adding GDM. Matched-pair CR2 intervals use Satterthwaite degrees of freedom. Inference is conditional on the fitted scores and a single allocation.

Outputs under work/cv/results include CV_folds.csv (coverage), CV_regions.csv (training intervals and methylation differences) and CV_associations.csv (standardised coefficients, CIs, nominal P values and BH-adjusted values). The q22 family comprises the original 22 outcomes. The q23 family adds non-HDL cholesterol. Adjustments are separate by model and group.

## Access and reuse

The repository includes aggregate region definitions and reference coordinates. Access to linked clinical records, methylation counts and archived analysis objects is governed by the study's data-access arrangements. The sequencing accession alone does not supply all inputs. Please cite the associated study and the original software and reference data sources when using this workflow.
