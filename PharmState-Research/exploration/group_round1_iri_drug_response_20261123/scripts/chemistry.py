"""Use the project PubChem helper, keep the submitted salt spelling and each return."""

from common import *
import shutil, subprocess


def main():
    main_gate()
    skill = PROJECT / ".agents/skills/pubchem_database"
    helper = skill / "scripts/pubchem_api.py"
    data = SRC / "chemistry"
    data.mkdir(exist_ok=True)
    notice = ROOT / ".licenses/pubchem_database_LICENSE.txt"
    if not notice.exists():
        notice.parent.mkdir(exist_ok=True)
        notice.write_text(
            now()
            + "  已向用户提示核查 PubChem 的引用及服务条款。任务工作目录本地登记。\nhttps://pubchem.ncbi.nlm.nih.gov/docs/citation-guidelines\nhttps://pubchem.ncbi.nlm.nih.gov/docs/pug-rest\n",
            encoding="utf8",
        )
    savej(
        AUD / "chemical_skill.json",
        dict(
            at=now(),
            skills=[
                artifact(skill / "SKILL.md"),
                artifact(PROJECT / ".agents/skills/uv/SKILL.md"),
            ],
            helper=artifact(helper),
            uv=subprocess.check_output(["uv", "--version"], text=True).strip(),
            notice=artifact(notice),
        ),
    )
    for stem, name in [
        ("parent", "irinotecan"),
        ("metabolite", "SN-38"),
        ("screen_salt", "Irinotecan trihydrochloride"),
    ]:
        dest = data / (stem + ".json")
        if not dest.exists():
            cmd = [
                "uv",
                "run",
                str(helper),
                "resolve",
                "--name",
                name,
                "--output",
                str(dest),
            ]
            res = subprocess.run(
                cmd,
                cwd=ROOT,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
            )
            if res.returncode or not dest.exists():
                raise RuntimeError((name, res.stderr[-500:]))
        rec = readj(dest)
        cid = (rec.get("identifiers") or {}).get("IdentifierList", {}).get("CID", [])
        status = "resolved" if cid else "no_verified_CID_returned"
        receipt = dest.with_name(dest.name + ".receipt.json")
        if not receipt.exists():
            savej(
                receipt,
                dict(
                    at=now(),
                    url="https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
                    + urllib.parse.quote(name)
                    + "/cids/JSON",
                    response_status=status,
                    reported_error=rec.get("error"),
                    submitted_name=name,
                    compound_ids=cid,
                    **artifact(dest),
                ),
            )
        print(name, status, cid, str(rec.get("error", ""))[:75])


if __name__ == "__main__":
    main()
