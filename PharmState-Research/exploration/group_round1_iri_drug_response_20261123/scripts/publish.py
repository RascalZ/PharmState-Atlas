"""Local evidence indices and denominator readback. No model or external writes."""

from common import *
from collections import defaultdict, Counter
import platform, subprocess


def donor_counts():
    rows = read(TAB / "utrecht_parent_records.csv")
    by_line = defaultdict(list)
    by_donor = defaultdict(list)
    for r in rows:
        by_line[r["screen_organoid"]].append(r)
        by_donor[r["donor"]].append(r)
    line = []
    for key, vals in by_line.items():
        assert len({(v["donor"], v["gsm"]) for v in vals}) == 1
        r = vals[0]
        line.append(
            dict(
                pdo=key,
                donor=r["donor"],
                gsm=r["gsm"],
                native_rna_sample=r["geo_title"],
                n_drug_rows=len(vals),
                finite_AUC=len(vals),
                n_IC50_above_tested_max=sum(
                    int(a["reported_IC50_above_max"]) for a in vals
                ),
                S2b_source_rows="|".join(v["source_xlsx_row"] for v in vals),
            )
        )
    line.sort(key=lambda k: (int(k["donor"][1:]), k["pdo"]))
    write(TAB / "utrecht_line_denominators.csv", line)
    donor = []
    for d, v in sorted(by_donor.items(), key=lambda k: int(k[0][1:])):
        donor.append(
            dict(
                donor=d,
                n_lines=len(set(z["screen_organoid"] for z in v)),
                n_records=len(v),
                line_keys="|".join(sorted({z["screen_organoid"] for z in v})),
                array_gsm="|".join(sorted({z["gsm"] for z in v})),
            )
        )
    write(TAB / "utrecht_donor_denominators.csv", donor)
    assert (
        sum(q["n_records"] for q in donor) == len(rows)
        and sum(q["n_lines"] for q in donor) == len(line) == 19
    )


def sources():
    logs = []
    for f in sorted(SRC.rglob("*.receipt.json")):
        v = readj(f)
        p = PROJECT / v["path"]
        assert p.is_file() and hash_file(p) == v["sha256"], p
        logs.append(
            dict(
                file=p.relative_to(ROOT).as_posix(),
                status=v.get("response_status", "retrieved"),
                checked_at=v.get("at"),
                bytes=v["bytes"],
                sha256=v["sha256"],
                url=v.get("url"),
                records=v.get("compound_ids", ""),
                prior_attempts=json.dumps(
                    v.get("earlier_errors", []), ensure_ascii=False
                ),
                note=v.get("encoding", ""),
            )
        )
    for f in sorted(SRC.rglob("*.unavailable.json")):
        v = readj(f)
        logs.append(
            dict(
                file=f.relative_to(ROOT).as_posix(),
                status="failed_route_see_other_sources",
                checked_at=v.get("time"),
                bytes="",
                sha256=hash_file(f),
                url=" | ".join(x["url"] for x in v["attempts"]),
                records="",
                prior_attempts=json.dumps(v["attempts"], ensure_ascii=False),
                note="failure receipt; not evidence of a biological exclusion",
            )
        )
    write(AUD / "source_register.csv", logs)
    papers = []
    for p in sorted(SRC.glob("PMC*.xml")):
        if p.stem.endswith("_object_list"):
            continue
        xm = ET.parse(p)
        el = xm.find(".//article-meta/permissions")
        doi = xm.findtext('.//article-meta/article-id[@pub-id-type="doi"]')
        desc = plain(el)
        links = set()
        if el is not None:
            for node in el.iter():
                u = node.get("{http://www.w3.org/1999/xlink}href") or ""
                if re.match(r"https?://", u):
                    links.add(u)
                for link in re.findall(
                    r"https?://creativecommons.org/licenses/[\w/-]+",
                    str(node.text or ""),
                ):
                    links.add(link)
        avail = []
        for sect in xm.findall(".//sec"):
            if re.search(
                "data (?:and code )?availabil", plain(sect.find("title")), re.I
            ):
                avail.append(plain(sect)[:320])
        if not links:
            links.update(
                u.rstrip(".,")
                for u in re.findall(
                    r"https?://creativecommons.org/licenses/[\w/.-]+", desc
                )
            )
        lic = "参见原文版权及许可栏"
        if "text mining" in desc.lower():
            lic = "原文指定文本挖掘用途；保留原始权利说明"
        elif "Creative Commons" in desc:
            lic = "Creative Commons；条件见原始许可链接和本文声明"
        available = " ".join(avail).lower()
        acc = "详见原文或按附件逐表核实"
        if "request" in available:
            acc = "作者说明可申请相关材料；可公开获取的附件另查"
        if "ega" in available or "genome–phenome" in available:
            acc += "；原文标识受控测序库"
        if "geo" in available:
            acc += "；原文链接 GEO 表达库"
        papers.append(
            dict(
                pmc=p.stem,
                doi=doi,
                title=plain(xm.find(".//article-title")),
                source_file=p.relative_to(ROOT).as_posix(),
                source_sha256=hash_file(p),
                author_license_URL=" | ".join(sorted(links)),
                license_notice=lic,
                access_note=acc,
            )
        )
    extra = SRC / "PMC13492355/article_pmc.html"
    papers.append(
        dict(
            pmc="PMC13492355",
            doi="10.1096/fj.202600610R",
            title="Patient-Derived Organoid and Single-Cell Multiomics Reveal Evolution Driven by CEACAM6/KRT19-Mediated Heterogeneity",
            source_file=extra.relative_to(ROOT).as_posix(),
            source_sha256=hash_file(extra),
            author_license_URL="",
            license_notice="PMC 正文及作者数据声明",
            access_note="原文注明非商业科研用途及参与者保密条件；6 个文库均经联合处理",
        )
    )
    write(AUD / "article_register.csv", papers)
    priors = (
        readj(AUD / "contract.json")["inputs"] + readj(AUD / "contract.json")["skills"]
    )
    extras = [
        "NEW/data/benchmark_candidates/PDAC_Krieger2021/derived_v2/measured_responses_pilot12.csv",
        "NEW/manifests/benchmark_PDAC_Krieger2021_pilot12.csv",
        "NEW/manifests/benchmark_GSE239386_measured_monoculture_gated.csv",
        "NEW/manifests/benchmark_GSE202263_sample_crosswalk.csv",
        "NEW/manifests/benchmark_GSE202263_gate.json",
        "NEW/reports/benchmark_data_PDAC_Krieger2021_v2.md",
        "NEW/reports/benchmark_data_GSE239386.md",
        "NEW/reports/benchmark_bladder_pairing_review_v2.md",
        "NEW/reports/benchmark_data_GSE202263.md",
        "NEW/evidence/search/geo_sra/GSE312260_family.soft.txt",
        "NEW/evidence/search/other_databases/Krieger2021_PMC8492851.xml",
    ]
    repair_files = [
        "exploration/r3_irinotecan_crc_multiome_20261120/tables/author_sample_identity.csv",
        "exploration/cross_cancer_state_refinement_20261110/metadata/fixed_program_gene_sets.json",
        "exploration/cross_cancer_independent_validation_20261110/assets/drug_signatures.json",
        "eligibility/signature_scoring_review_20261105/pdac_measured_drug_matches.csv",
    ]
    paths = (
        [PROJECT / v for v in extras]
        + [REPAIR / v for v in repair_files]
        + [
            PROJECT / ".agents/skills" / k / "SKILL.md"
            for k in ["pubchem_database", "uv"]
        ]
    )
    local = {v["path"]: v for v in priors + [artifact(p) for p in paths]}
    write(AUD / "local_inputs.csv", local.values())
    # Check that the identifier in the native signature and archived empirical mapping agrees.
    a = read(REPAIR / repair_files[-1])
    v = next(r for r in a if r["signature_id"] == "sig-20898")
    assert v["signature_cid"] == v["expected_parent_cid"] == "60838"
    chem = []
    for p in sorted((SRC / "chemistry").glob("*.json")):
        if not p.name.endswith("receipt.json"):
            continue
        v = readj(p)
        chem.append(
            dict(
                submitted_name=v["submitted_name"],
                CID="|".join(map(str, v["compound_ids"])),
                status=v["response_status"],
                error=v.get("reported_error") or "",
                source=p.name,
                sha256=v["sha256"],
            )
        )
    if chem:
        write(TAB / "chemical_identity.csv", chem)
    return len(logs), len(papers)


def main():
    gate = main_gate()
    donor_counts()
    n, articles = sources()
    q = readj(AUD / "verification.json")
    assert q["utrecht_readxl_matches"] == 60 and q["pharmacology_models_fitted"] == 0
    c = read(TAB / "candidate_catalog.csv")
    for r in c:
        assert r["public_independent_original_R3_donors"] == "0"
    icr = read(TAB / "icr_passage_and_drug_keys.csv")
    assert len(icr) == 10 and all(r["lower_dose_panel"] == "0" for r in icr)
    chem = read(TAB / "chemical_identity.csv")
    for key, want in [("irinotecan", "60838"), ("SN-38", "104842")]:
        a = next(r for r in chem if r["submitted_name"] == key)
        if a["status"] == "resolved":
            assert a["CID"] == want, (key, a)
    res = dict(
        at=now(),
        task="3a15290c966642b6",
        parent_task="38fd41eb0eb24d36",
        stage="qualification delivered; held for formal scientific validation",
        technical_readback="PASS",
        outcome_models_run=0,
        catalog_entries=len(c),
        additional_source_checks=len(read(TAB / "additional_sources.csv")),
        source_receipts_including_route_failures=n,
        local_article_files=articles,
        scientific_gate=gate["scientific_method_gate"],
        independent_strict_R3_donors_confirmed=0,
        python=sys.version,
        platform=platform.platform(),
    )
    savej(AUD / "completion.json", res)
    print(json.dumps(res, ensure_ascii=False))


if __name__ == "__main__":
    main()
