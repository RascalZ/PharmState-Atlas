"""End-to-end audit of the local PharmState Atlas build against its frozen source tables."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import platform
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

from playwright.sync_api import expect, sync_playwright

TASK = Path(__file__).resolve().parents[1]
PROJECT = TASK.parents[2]
SOURCES = PROJECT / "PharmState Atlas/evidence/sources"
CASE = TASK / "case"


def read_table(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def same_float(left, right):
    assert math.isclose(float(left), float(right), rel_tol=1e-12, abs_tol=1e-14), (left, right)


def run(base_url, chrome, report):
    audit = {"baseUrl": base_url, "chrome": str(chrome), "python": sys.executable,
             "platform": platform.platform(), "checkedAt": datetime.now(timezone.utc).isoformat(), "checks": []}
    try:
        with sync_playwright() as pw, TemporaryDirectory() as tmp:
            browser = pw.chromium.launch(executable_path=str(chrome), headless=True)
            audit["chromeVersion"] = browser.version
            context = browser.new_context(accept_downloads=True, viewport={"width": 1312, "height": 860})
            page = context.new_page()
            page.set_default_timeout(20000)
            errors = []
            page.on("pageerror", lambda exc: errors.append(str(exc)))
            page.on("response",lambda response: errors.append(f"{response.status} {response.url}")
                    if response.url.startswith(base_url + "/api/") and response.status >= 400 else None)
            work = page.locator("main")

            def visit(path):
                page.goto(base_url + path, wait_until="domcontentloaded")
                expect(work.locator("nav[aria-label='Analysis tools'] a")).to_have_count(5)

            def csv_from_button(count):
                with page.expect_download() as pending:
                    work.get_by_role("button", name=f"Export {count} rows as CSV", exact=True).click()
                dest = Path(tmp) / pending.value.suggested_filename
                pending.value.save_as(dest)
                rows = read_table(dest)
                assert len(rows) == count
                return rows

            def check_chart():
                canvas = work.locator("[role='img'] canvas").first
                expect(canvas).to_be_visible()
                assert canvas.evaluate("c=>c.width>50 && c.height>50")

            def check_original(link, original):
                with page.expect_download() as pending:
                    link.click()
                download = pending.value
                path = Path(tmp) / download.suggested_filename
                download.save_as(path)
                assert path.name == original.name
                with path.open("rb") as received, original.open("rb") as frozen:
                    assert hashlib.file_digest(received, "sha256").digest() == hashlib.file_digest(frozen, "sha256").digest()

            def note(check, **detail):
                audit["checks"].append({"check": check, **detail})

            page.goto(base_url + "/")
            expect(work.get_by_text("Drug signatures and in vitro response evidence in patient-derived tumor models", exact=False).first).to_be_visible()
            expect(work.locator("a[href^='/tools/']")).to_have_count(5)
            work.locator("a[href='/tools/pathways']").click()
            expect(work.get_by_text("5 / 12", exact=True)).to_be_visible()
            check_chart()
            expect(work.get_by_text("Fewer than 100 cells or nuclei in at least one group within common support", exact=False).first).to_be_visible()
            source = read_table(CASE / "donor_effects.csv")

            def check_donors(n, study, model, genes):
                rows = csv_from_button(n)
                for row in rows:
                    ref = source[int(row["source_row"])-2]
                    assert (ref["study"], ref["model"], ref["geneset"]) == (study, model, genes)
                    assert row["study"] == study and row["donor"] == ref["donor"]
                    assert row["unit"] and row["status"] == ref["status"]
                    if ref["effect"]:
                        same_float(row["effect"], ref["effect"])
                    else:
                        assert row["effect"] == ""
                return rows

            check_donors(12, "krieger", "depth_cycle", "primary")
            work.get_by_label("Study", exact=True).select_option("gse294559")
            expect(work.get_by_text("7 / 9", exact=True)).to_be_visible()
            check_donors(9, "gse294559", "depth_cycle", "primary")
            work.get_by_text("Matched signature controls for this cohort", exact=True).click()
            expect(work.get_by_role("row", name=re.compile("Symmetric overlap removal"))).to_contain_text("170")
            work.get_by_label("Model", exact=True).select_option("depth")
            work.get_by_label("Gene set", exact=True).select_option("common")
            check_donors(9, "gse294559", "depth", "common")
            work.get_by_label("Donor", exact=True).select_option(index=1)
            assert csv_from_button(1)[0]["scope"] == "donor_subset"
            expect(work.get_by_text("7 / 9", exact=True)).to_be_visible()
            note("Case CSV and source rows, HOLD and matched reference, model and subset switching", caseRows=30)

            visit("/tools/pathways?study=krieger&donor=p018")
            work.get_by_role("button", name="p018", exact=True).click()
            work.get_by_role("link", name="View irinotecan proliferation-inhibition AUC for this line").click()
            expect(work.get_by_role("heading", name="Donor subset · p018")).to_be_visible()
            only = csv_from_button(1)[0]
            assert only["donor"] == "p018" and only["predictor"] == "repair_depth_cycle"
            linked = next(r for r in read_table(CASE / "auc_pairs.csv") if r["donor"]=="p018")
            same_float(only["x"], linked["effect"])
            same_float(only["y_or_lower_bound"], linked["auc"])
            work.get_by_label("Donor", exact=True).select_option("p003")
            expect(work.get_by_text("No paired lines match this selection.", exact=False)).to_be_visible()
            expect(work.get_by_text(re.compile(r"p003\s*\(p003\)"))).to_be_visible()
            note("Cross-tool donor drilldown; excluded donor displays support reason; numerical x/y lineage")

            visit("/tools/paired-response")
            check_chart()
            scores = read_table(SOURCES / "PDO_signature_scores.csv")
            assays = read_table(SOURCES / "measured_responses_pilot12.csv")
            paired_total = 0
            for drug in ["5-fu","erlotinib","gemcitabine","irinotecan","oxaliplatin","paclitaxel"]:
                work.get_by_label("Drug", exact=True).select_option(drug)
                rows = csv_from_button(12)
                for r in rows:
                    score = scores[int(r["predictor_source_row"])-2]
                    assay = assays[int(r["measurement_source_row"])-2]
                    assert score["pdo_id"] == assay["pdo_id"] == r["donor"] == r["line"]
                    assert score["drug"] == assay["drug"] == drug
                    assert score["signature_id"] == r["signature"]
                    same_float(r["x"], score[r["predictor"]]); same_float(r["y_or_lower_bound"], assay[r["endpoint"]])
                paired_total += len(rows)
            work.get_by_label("Drug", exact=True).select_option("erlotinib")
            work.get_by_label("Measured endpoint", exact=True).select_option("LD50")
            ld = csv_from_button(12)
            censored = [r for r in ld if r["right_censored"]=="1"]
            assert censored
            expect(work.locator(".tool-summary div").filter(has_text="Spearman").locator("dd")).to_have_text("—")
            expect(work.get_by_text(re.compile("Triangles mark right-censored"))).to_be_visible()
            for r in censored:
                ref = assays[int(r["measurement_source_row"])-2]
                assert ref["LD50_right_censored"]=="True"
                same_float(r["y_or_lower_bound"], ref["LD50_nM_value_or_lower_bound"])
            work.get_by_role("button", name=censored[0]["line"], exact=True).click()
            expect(work.locator(".eb-detail")).to_contain_text(">")
            check_original(work.locator(".eb-detail a[href='/api/tools/sources/krieger-response']"), SOURCES / "measured_responses_pilot12.csv")
            work.get_by_label("Expression readout", exact=True).select_option("bcs")
            work.get_by_label("Measured endpoint", exact=True).select_option("death_AUC")
            for r in csv_from_button(12):
                same_float(r["x"],scores[int(r["predictor_source_row"])-2]["bcs"])
                same_float(r["y_or_lower_bound"],assays[int(r["measurement_source_row"])-2]["death_AUC"])
            note("All six primary drug CSV exports against score and measurement files; LD50 right censoring", pairs=paired_total, censoredExample=len(censored))

            work.get_by_label("Study", exact=True).select_option("gse64392")
            ut = csv_from_button(19)
            assert len({r["donor"] for r in ut}) == 18
            expect(work.get_by_text(re.compile("6 days.*residual viability"))).to_be_visible()
            ut_tables = TASK.parent / "utrecht_irinotecan_bulk_pilot_20261124/tables"
            ut_source = read_table(ut_tables / "line_auc_medians_19.csv")
            ut_scores = read_table(ut_tables / "blind_line_scores_19.csv")
            for r in ut:
                ref = ut_source[int(r["measurement_source_row"])-2]
                score = ut_scores[int(r["predictor_source_row"])-2]
                assert ref["pdo"]==score["pdo"]==r["line"] and ref["donor"]==score["donor"]==r["donor"]
                same_float(r["x"],score["signature_rank"])
                same_float(r["y_or_lower_bound"],ref["auc_median"])
            note("Utrecht remains a separate endpoint and culture-level panel", lines=19,donors=18)

            visit("/tools/pathways?view=hallmark")
            work.get_by_label("Pathway", exact=True).select_option("HALLMARK_DNA_REPAIR")
            hr = csv_from_button(1)[0]
            assert hr["pathway"]=="HALLMARK_DNA_REPAIR" and hr["NES"] and hr["q_family"]
            archive = TASK.parent / "pdac_predicted_sr_20261105/summaries/all_pathways.csv.gz"
            with gzip.open(archive, "rt", encoding="utf-8-sig", newline="") as stream:
                historical_rows = list(csv.DictReader(stream))
            def check_historical(r):
                src = historical_rows[int(r["source_row"])-2]
                for field, original in [("background","mode"),("analysis","analysis_id"),("family","family"),("pathway","pathway")]:
                    assert r[field]==src[original]
                for field, original in [("NES","NES"),("p","pval"),("q_within","padj"),("q_family","pooled_family_FDR")]:
                    same_float(r[field],src[original])
                assert r["leading_edge"].split("|")==src["leadingEdge"].split(";")
            check_historical(hr)
            work.get_by_role("button", name="DNA REPAIR",exact=True).click()
            expect(work.locator(".eb-detail")).to_contain_text("Leading-edge genes")
            check_original(work.locator(".eb-detail a[href='/api/tools/sources/historical-pathways']"),archive)
            work.get_by_label("Ranked background",exact=True).select_option("full")
            check_historical(csv_from_button(1)[0])
            note("Historical Hallmark across both ranking backgrounds; archive row, NES, P, both q values, leading edge and downloaded source file")

            for tool in ["cycle-rna","matched-sets","joint-low"]:
                visit("/tools/"+tool)
                expect(work.locator(".tool-table").first).to_be_visible()
                check_chart()
                assert work.locator(".tool-table tbody tr").count()>0
            note("All three pre-existing tool routes render real chart and table")

            page.set_viewport_size({"width":390,"height":844})
            for tool in ["pathways","paired-response"]:
                visit("/tools/"+tool)
                check_chart()
                width=page.evaluate("({viewport:innerWidth,page:document.documentElement.scrollWidth})")
                assert width["page"] <= width["viewport"]+1,width
                expect(work.get_by_role("navigation",name="Analysis tools").get_by_role("link")).to_have_count(5)
                for link in work.locator(".tool-tabs a").all():
                    bounds=link.bounding_box()
                    assert bounds and bounds["x"]>=-1 and bounds["x"]+bounds["width"]<=391,bounds
            note("390px mobile layout, all five tabs reachable and charts visible")
            assert not errors,errors
            note("No uncaught browser exceptions or failed API responses")
            browser.close()
        audit["passed"]=True
    except Exception as exc:
        audit["passed"]=False
        audit["error"]=str(exc)
        raise
    finally:
        report.parent.mkdir(exist_ok=True,parents=True)
        report.write_text(json.dumps(audit,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--base-url",default="http://127.0.0.1:4177")
    parser.add_argument("--chrome",type=Path,default=Path("C:/Program Files/Google/Chrome/Application/chrome.exe"))
    parser.add_argument("--report",type=Path,default=TASK/"audit/browser.json")
    args=parser.parse_args()
    run(args.base_url.rstrip("/"),args.chrome,args.report)

