# PharmState Atlas

**A research companion for drug signatures and in vitro response in patient-derived tumor models.** The atlas connects a drug signature to cell states within a donor or culture line and, where available, to a measured response in that same model. The accompanying paper is *Single-cell drug signatures track transcriptional states in patient-derived cultures, but their predictive value across donors remains uncertain*.

| Research material | Entry point |
| --- | --- |
| Author-reviewed manuscript, v3.2, 30 November 2026 | [Manuscript PDF](PharmState-Research/manuscript/utrecht_v3.2_20261130/作者审定稿_v3.2.pdf) · [Editable Word file](PharmState-Research/manuscript/utrecht_v3.2_20261130/作者审定稿_v3.2.docx) |
| Six main figures and supplementary figures S1–S18 | [Figure and source guide](docs/analysis.md) · [Supplementary figure booklet](PharmState-Research/manuscript/utrecht_v3.2_20261130/Supplementary_Figures_S1-S18.pdf) |
| Data and methods | [Source editions, assay definitions and access](docs/data-sources.md) · [Analysis scripts and tables](PharmState-Research/exploration/) |
| Interactive database | [Website source](PharmState%20Atlas/) · [Build and run the local preview](docs/local-preview.md) · [OpenAPI definition](PharmState%20Atlas/web/public/openapi.json) |

The catalog contains 11 studies. Seven contribute 747 searchable records in this edition. The records comprise 483 figure-source comparisons, 132 culture-by-signature scores and 132 measured assay observations. The latter include 72 pancreatic organoid–drug pairs and 60 repeated irinotecan measurements on 19 colorectal organoid lines from 18 donors. Record counts describe different experimental units.

The six tools on the English website are **Cell-cycle RNA contrasts**, **Matched gene sets**, **Joint-low state comparison**, **Pathway explorer**, **Paired drug response** and **Signature overlap**. The homepage links each of five tumor-site categories to its anatomical illustration and study records. The manuscript PDF preserves the version of the interface used for Figure 6.

## Verify the paper from a clean checkout

```powershell
git clone https://github.com/RascalZ/PharmState-Atlas.git
cd PharmState-Atlas
python -X utf8 reproduce/verify.py
```

The check uses the Python standard library. It verifies the figure and table fingerprints, repository copies of the tool inputs and the drug-response result from Supplementary Table S4. Repeated lines from a held-out donor receive equal weight within that donor before averaging across donors. The expected mean absolute errors are **0.10449** for cell cycle alone and **0.11274** after adding the irinotecan signature.

The release stores derived research tables. The 60 source observations from Utrecht can be reconstructed from the authors’ Table S2 workbook. Instructions cover the hash-checked download, complete tool verification and local database setup. [Local preview and data restoration](docs/local-preview.md)

## Release scope

The paper is v3.2. The separate website catalog release is `r1-table1-20261124-s6` and the analysis snapshot is `pharmstate-tools-20261130`. The catalog is designated `local_preview`. The frozen eligibility decisions continue to govern use of each study. Cell-level reruns also require the corresponding expression inputs, assay metadata and study-specific protocols. [Eligibility errata](PharmState-Research/cohort/eligibility_errata_20261104.json) · [Release decision](PharmState-Research/current_repair_release.json)
