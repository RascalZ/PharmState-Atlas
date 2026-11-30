"""Direct primary-source checks of expression-only, phenotype-only or wrong-drug hits."""

from other_sources import *

PMCS = ["PMC9208081", "PMC10899621"]
PMIDS = ["34256801", "41280668", "31597751"]


def main():
    main_gate()
    names = list(PMCS)
    for pmid in PMIDS:
        url = (
            EPMC
            + "/search?"
            + urllib.parse.urlencode(
                dict(query="EXT_ID:" + pmid, format="json", pageSize=2)
            )
        )
        p = fetch("literature/PMID" + pmid + ".json", url, "json")
        for r in readj(p)["resultList"]["result"] if p else []:
            if r.get("pmcid"):
                names.append(r["pmcid"])
    with ThreadPoolExecutor(3) as ex:
        res = list(ex.map(getxml, names))
    print([p.name if p else None for p in res])


if __name__ == "__main__":
    main()
