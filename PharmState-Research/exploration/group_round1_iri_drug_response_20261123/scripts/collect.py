from common import *
from concurrent.futures import ThreadPoolExecutor

PMCS = [
    "PMC10518256",
    "PMC9817273",
    "PMC13293968",
    "PMC8934649",
    "PMC10239948",
    "PMC13492355",
    "PMC6428276",
]
LOOKUP = [
    "DOI:10.1002/advs.202204097",
    "DOI:10.1002/cam4.71550",
    "EXT_ID:36691612",
    "DOI:10.1158/2159-8290.CD-18-0349",
    "DOI:10.1002/1878-0261.13144",
]


def articles():
    ids = list(PMCS)
    idmap = {}
    for query in LOOKUP:
        uri = (
            EPMC
            + "/search?"
            + urllib.parse.urlencode(
                dict(query=query, format="json", resultType="core", pageSize=2)
            )
        )
        f = fetch(re.sub("[^A-Za-z0-9]+", "_", query) + ".json", uri, "json")
        records = readj(f)["resultList"]["result"] if f else []
        if len(records) == 1 and records[0].get("pmcid"):
            pmc = records[0]["pmcid"]
            ids.append(pmc)
            idmap[query] = pmc
    savej(AUD / "pmc_ids.json", idmap)

    def grab(pmc):
        xml = article(pmc)
        objects = s3_list(pmc)
        rec = []
        links = []
        if xml:
            root = ET.parse(xml)
            title = plain(root.find(".//article-title"))
            for el in root.findall(".//supplementary-material"):
                values = [
                    e.get("{http://www.w3.org/1999/xlink}href") for e in el.iter()
                ]
                rec.extend(
                    dict(pmc=pmc, title=title, caption=plain(el)[:480], file=b)
                    for b in values
                    if b
                )
            for link in root.findall(".//ext-link"):
                val = link.get("{http://www.w3.org/1999/xlink}href") or ""
                if re.search(
                    r"geo|gsa|zenodo|figshare|github|ngdc|ega-archive|synapse|bio-project|osf\.io",
                    val,
                    re.I,
                ):
                    links.append(val)
        return dict(
            id=pmc,
            found=bool(xml),
            objects=objects,
            supplements=rec,
            linked_repositories=sorted(set(links)),
        )

    with ThreadPoolExecutor(max_workers=3) as ex:
        found = list(ex.map(grab, dict.fromkeys(ids)))
    savej(AUD / "article_inputs.json", found)
    write(
        TAB / "article_attachments.csv",
        (x for v in found for x in v["supplements"]),
        ["pmc", "title", "caption", "file"],
    )


if __name__ == "__main__":
    r = main_gate()
    if not (AUD / "contract.json").exists():
        savej(
            AUD / "contract.json",
            dict(
                at=now(),
                task="3a15290c966642b6",
                parent_task="38fd41eb0eb24d36",
                scope="Targeted public human malignant PDO qualification and identifier joins only, original drug, single agent and predose expression separately verified; no response fits and no author contact.",
                inputs=[
                    artifact(p)
                    for p in [
                        PROJECT / "AGENTS.md",
                        REPAIR / "README.md",
                        REPAIR / "current_repair_release.json",
                        REPAIR / r["active_eligibility_errata"],
                        REPAIR
                        / "manuscript/r1_r4_integrated_20261123/R1–R4_Results_中文工作稿.md",
                        PROJECT / "NEW/reports/benchmark_candidate_status.md",
                        PROJECT / "NEW/manifests/external_geo_sra_candidates.csv",
                        PROJECT
                        / "NEW/manifests/external_other_database_candidates.csv",
                    ]
                ],
                skills=[
                    artifact(PROJECT / ".agents/skills" / k / "SKILL.md")
                    for k in ["database-lookup", "experimental-design"]
                ],
                audit_scope="task-local; not on supervision registry",
            ),
        )
    articles()
