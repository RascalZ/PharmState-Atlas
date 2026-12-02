# Run and verify the atlas

Run these PowerShell commands from the repository root. The research-file and browser check uses the Python standard library. Restoring the Utrecht observations from the original workbook uses openpyxl. Rebuilding the analysis snapshot also uses NumPy.

## Restore the measured-response source

```powershell
python -m pip install openpyxl
python -X utf8 reproduce/restore_utrecht.py --download
python -X utf8 reproduce/verify.py --require-measurements
```

An existing copy of the authors’ **Supplemental Table S2** can be supplied with `python -X utf8 reproduce/restore_utrecht.py --workbook 'C:\data\Table_S2.xlsx'`. The script checks the original workbook, extracts the registered S2b rows, and verifies the resulting 60-row CSV against the frozen SHA-256. The reconstructed data are written into the two local paths expected by the website and the analysis scripts. [Workbook archive](https://www.ebi.ac.uk/biostudies/studies/S-EPMC6428276)

The independent tool audit compares each payload with its registered sources and checks rank correlations and censoring. To rebuild both snapshots into a separate directory, use the second command below after installing NumPy. Compare the two logical payload digests in the new manifest with the [frozen manifest](../PharmState%20Atlas/analysis-data/snapshot/manifest.json).

```powershell
python -B -X utf8 "PharmState-Research/exploration/pharmstate_tools_20261130/webdata/verify_snapshot.py"
python -B -X utf8 "PharmState Atlas/analysis-data/build.py" --output "$env:TEMP/PharmState-rebuilt"
```

## Build the local website

The preview uses Node.js 20.19+ on the 20.x line or 22.12+ on a current LTS line, npm, Python with PyMySQL, and MySQL Community Server 8.0. The Windows instance manager was configured with MySQL 8.0.36. The commands below initialize a dedicated local instance and import the frozen catalog, figure data and evidence after the source restoration above. Scripts resolve the current user's local runtime directory at startup. [Instance setup](../PharmState%20Atlas/database/README.md)

```powershell
python -m pip install PyMySQL
$site = 'PharmState Atlas'
npm.cmd --prefix "$site/web" ci
npm.cmd --prefix "$site/web" run build
npm.cmd --prefix "$site/server" ci
python -B -X utf8 "$site/database/instance.py" init
python -B -X utf8 "$site/catalog/import_catalog.py"
python -B -X utf8 "$site/figures/import_figures.py"
python -B -X utf8 "$site/evidence/import_evidence.py"
& ".\$site\Start-Preview.ps1"
```

The website listens at `http://127.0.0.1:4177/` and the MySQL instance at `127.0.0.1:3317`. Use the running service to validate its search, figure data and analysis APIs.

```powershell
python -B -X utf8 "PharmState Atlas/checks/verify_search_api.py"
python -B -X utf8 "PharmState Atlas/checks/verify_figure_api.py"
python -B -X utf8 "PharmState-Research/exploration/pharmstate_tools_20261130/webdata/verify_snapshot.py" --http
```
