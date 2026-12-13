# Deep learning for miRNA target prediction

This repository contains the study-level annotations and R code for the systematic review *The Many Meanings of miRNA Target Prediction: A Systematic Four-Axis Analysis of Deep Learning Methods*.

The review compares prediction tasks, learned representations, benchmark design, and biological evidence across 42 studies. The scripts reproduce the descriptive analyses, Figures 2 and 3, and Supplementary Figures S2–S5 from the included data. No model training or additional downloads are required.

## Run the analyses

Use a standard R installation with PNG and TIFF support. All required packages, including `grid`, come with R.

In a terminal, run the following command from the directory containing [`run_all.R`](run_all.R).

```sh
Rscript run_all.R
```

In RStudio, set the working directory to the repository root and run the script with `source()`.

```r
source("run_all.R", encoding = "UTF-8")
```

The script checks the input tables and creates `outputs/`. A full run produces six figures in PDF and 600 dpi TIFF, PNG copies of Figures 2 and 3, CSV tables, text summaries, and `sessionInfo.txt`. Figure 1 and the PRISMA flow diagram (Figure S1) are separate illustrations.

## Individual analyses

Pass one or more step names to `run_all.R`. Every run starts with the input checks.

```sh
Rscript run_all.R validate
Rscript run_all.R figure2 figure3
```

| Step | Script | Main result |
| --- | --- | --- |
| `validate` | [00_validate_inputs.R](scripts/00_validate_inputs.R) | Checks of study identifiers and shared fields across tables |
| `figure2` | [01_figure2.R](scripts/01_figure2.R) | Benchmark characteristics and evaluation strategies |
| `cross_axis` | [02_cross_axis.R](scripts/02_cross_axis.R) | Frequencies, contingency tables, and joint evidence profiles |
| `appraisal` | [03_claim_specific_appraisal.R](scripts/03_claim_specific_appraisal.R) | Evidence for each criterion within the applicable studies |
| `figure3` | [04_figure3.R](scripts/04_figure3.R) | Cross-axis associations and the response evidence network |
| `targeted` | [05_targeted_analyses.R](scripts/05_targeted_analyses.R) | Benchmark families, evidence by task, performance, and computational cost |

## Figure files

| Figure | Analysis | File in `outputs/` (without extension) |
| --- | --- | --- |
| 2 | Benchmark design | `Figure2_horizontal_refined` |
| 3 | Cross-axis synthesis | `Figure3_hybrid_refined` |
| S2 | Shared benchmark families | `Targeted_benchmark_network` |
| S3 | Evidence by prediction task | `Targeted_task_evidence` |
| S4 | Performance across test datasets | `Targeted_performance_profiles` |
| S5 | Computational cost | `Targeted_cost_profiles` |

## Data and interpretation

The [data dictionary](data/README.md) describes the four CSV files, the coding criteria, and the denominators used in each analysis. The unit of analysis is a study. A study may address several tasks or use multiple benchmarks. Characteristics recorded for the same study may come from different experiments.

The numerical inputs for the performance and cost comparisons in Supplementary Tables S4 and S5 are in [05_targeted_analyses.R](scripts/05_targeted_analyses.R). Each comparison follows the protocol of the original publication.

When reusing the annotations, please cite the review. For individual measurements, please also cite the original studies listed in [included_studies.bib](data/included_studies.bib).
