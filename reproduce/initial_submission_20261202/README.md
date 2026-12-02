# Supplementary code for the Krieger organoid analyses

This archive reproduces the line-level analyses in Supplementary Tables S8 and S9. Each of the 12 donors contributed one pancreatic ductal adenocarcinoma organoid line. Proliferation inhibition AUC (AUCpi) and cell death AUC (AUCd) were measured after 72 hours. Larger values indicate greater inhibition or death.

## Run

Extract the archive, open a terminal in the extracted directory and run the commands below. The analysis was tested with Python 3.11.8, NumPy 2.3.5, pandas 2.3.3 and SciPy 1.16.3.

```shell
python -m pip install -r requirements.txt
python reproduce_tables.py
```

The program writes three CSV files into `results/`. To select another directory, run `python reproduce_tables.py --output PATH`. The computation reads the included data and can run offline once the three dependencies are installed.

## Supplementary Table S8

`data/S8_line_counts.csv` gives the denominator of eligible baseline cells, the number below all three common thresholds and the two oxaliplatin endpoints for each line. The common thresholds are the 25th percentiles of the EMT, hypoxia and apoptosis expression programs across all baseline cells, weighted to give each line an equal contribution. The apoptosis program excludes GPX1. Cells strictly below all three thresholds are counted.

- `results/S8_associations.csv` gives two Spearman correlations of whole-line prevalence with AUCpi and AUCd. The 95% percentile intervals resample paired donor records with the thresholds fixed (20,000 resamples, seed 20261202).
- `data/S8_line_counts_after_deletion.csv` gives the counts for the 11 retained lines after each omitted line's removal and re-estimation of all three thresholds. All 12 sets are included. The script recomputes the 24 correlations from these counts and compares them with the supplied reference values in `data/S8_deletion_estimates.csv`. It saves the computed values to `results/S8_deletions.csv`.

Deriving new thresholds or reclassifying individual cells requires the baseline cell-level program measurements. This archive provides aggregate counts produced with each threshold set.

## Supplementary Table S9

`data/S9_line_summaries.csv` gives the baseline cellular signature median and 90th percentile of eligible cells in each line, the total and eligible cell counts, and the observed AUCs. Its 144 rows represent 12 lines, six drugs and two scoring methods. The assay values repeat across the two methods for each line–drug pair. The 90th percentile uses linear interpolation between ordered eligible-cell scores.

`results/S9_associations.csv` gives 48 Spearman correlations covering both methods, both score summaries and both endpoints for all six drugs. Each estimate uses one matched record per line. In each of 20,000 paired donor bootstrap resamples (seed 20261106), all measurements for a sampled donor remain together. Ranks are recalculated for each resample with average ranks for ties. The 2.5th and 97.5th percentiles provide descriptive, pointwise 95% intervals conditional on the observed line summaries. Rescoring cells or deriving a different within-line quantile requires the cell-level expression or score data.

## Source study

Krieger et al. reported the 72-hour dose–response measurements in Supplementary Table 6 of *Single-cell analysis of patient-derived PDAC organoids reveals cell state heterogeneity and a conserved developmental hierarchy*. The study provides processed baseline data through Zenodo and registers its sequencing data under EGA accession EGAS00001004661. [Study and supplementary material](https://doi.org/10.1038/s41467-021-26059-4) · [Processed data](https://doi.org/10.5281/zenodo.5552404)
