# PharmState Atlas

Research materials for *Cell-line-derived drug signatures track transcriptional states in patient-derived tumor cultures with uncertain cross-donor predictive value*. The [research snapshot for the 2 December 2026 initial submission](https://github.com/RascalZ/PharmState-Atlas/tree/research-20261202-initial-submission) contains the supplementary tables, derived inputs and analysis code. PharmState Atlas is the **Companion Evidence Browser** for this study.

| Research material | Entry point |
| --- | --- |
| Supplementary Tables S1–S9 | [Download the Excel workbook](reproduce/initial_submission_20261202/Supplementary_Tables_S1-S9.xlsx) |
| Krieger whole-line prevalence and six-drug correlations (S8–S9) | [Code, four input tables and reproduction instructions](reproduce/initial_submission_20261202/) |
| Utrecht held-out predictions and within-culture expression contrasts | [Figure and table guide](docs/analysis.md) · [Analysis files](PharmState-Research/exploration/) |
| Original data and methods | [Source studies, assay definitions and access](docs/data-sources.md) |
| Companion Evidence Browser | [Website source](PharmState%20Atlas/) · [Local preview and Utrecht data restoration](docs/local-preview.md) · [API definition](PharmState%20Atlas/web/public/openapi.json) |

## Code license

The original PharmState Atlas code is released under the [MIT License](LICENSE). Third-party software, datasets, gene sets and artwork are subject to their respective source terms. [Sources and attributions](docs/data-sources.md)

## Reproduce the submission results

From the repository root, run the following commands. The first check uses the Python standard library. It verifies file fingerprints, workbook contents, the frozen browser snapshot and the original two-model Utrecht comparison. The second check reads the workbook, recalculates the Utrecht metrics and secondary-cohort summaries, and runs the submitted Krieger code against its line-level inputs. The Krieger code uses 20,000 paired donor resamples for each interval.

```shell
python -X utf8 reproduce/verify.py
python -m pip install openpyxl -r reproduce/initial_submission_20261202/requirements.txt
python -X utf8 reproduce/check_submission_results.py
```

To keep the three output CSVs from the Krieger analysis, run `python reproduce/initial_submission_20261202/reproduce_tables.py --output results`. Cell-level rescoring and estimation of new thresholds require the corresponding study inputs. [Krieger input and output definitions](reproduce/initial_submission_20261202/README.md)

## Companion Evidence Browser

The browser catalog registers 11 studies. Seven contribute 747 searchable records comprising 483 figure-source comparisons, 132 culture-by-signature scores and 132 measured assay observations. The assay observations comprise 72 pancreatic organoid–drug pairs and 60 irinotecan measurements on 19 colorectal organoid lines from 18 donors. Supplementary Tables S6–S9 are available in the workbook and are separate from this record count.

The website catalog edition is `r1-table1-20261124-s6` and the tool snapshot is `pharmstate-tools-20261130`. The catalog is designated `local_preview`. The eligibility decisions document the permitted use of each study. [Eligibility errata](PharmState-Research/cohort/eligibility_errata_20261104.json) · [Scientific release record](PharmState-Research/current_repair_release.json)
