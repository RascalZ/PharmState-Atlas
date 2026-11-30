"""Rearrange pre-existing tables for manuscript review, without calculations."""
from pathlib import Path
import hashlib
import json
import pandas as pd

ROOT = (Path(__file__).resolve().parents[4] / 'PharmState-Research')
OUT = ROOT / "exploration/cross_study_manuscript_review_20261116"
sources = {
    "eligibility": ROOT / "exploration/cross_study_results_synthesis_20261116/tables/R1_数据资格与分母.csv",
    "stability": ROOT / "exploration/pdac_predicted_sr_20261105/summaries/stability_summary.csv",
}
eligibility = pd.read_csv(sources["eligibility"])
assert len(eligibility) == 7 and eligibility["研究"].is_unique
gbm = eligibility["研究"].eq("GSE185214")
pancreas = eligibility["研究"].eq("GSE297148")
assert gbm.sum() == pancreas.sum() == 1
eligibility.loc[gbm, "研究模型"] = "GBM suspension GBO；0天CAR-T条件为Untreated"
eligibility.loc[gbm, "界限"] = "按公开ID排除已用8167；Untreated指CAR-T暴露条件，不代表患者无既往治疗；未作基因组同一性鉴定；不与其他研究合并"
eligibility.loc[pancreas, "研究模型"] = "胰腺腺癌相关PDO单核；0110的具体导管亚型待核实"
eligibility.loc[pancreas, "用途"] = "新胰腺腺癌相关模型供者方向检查；原项目标签为PDAC"
eligibility.loc[pancreas, "界限"] = "作者保留细胞核；无项目核准的逐核恶性身份；未作基因组同一性鉴定；0110具体组织学及公开访问状态待核实"
eligibility.to_csv(OUT / "tables/Table1_数据资格与研究分母.csv", index=False, encoding="utf-8-sig")

stability = pd.read_csv(sources["stability"])
selected = stability.loc[(stability["kind"] == "method") & (stability["primary_signature"] == True)].copy()
assert len(selected) == 6 and selected["drug"].nunique() == 6
assert selected["n_PDO"].eq(12).all()
selected.to_csv(OUT / "tables/Table2_先导评分一致性.csv", index=False, encoding="utf-8-sig")

paths = list(sources.values()) + [OUT / "tables/Table1_数据资格与研究分母.csv", OUT / "tables/Table2_先导评分一致性.csv"]
receipt = {"operation": "select and relabel existing table entries; no new statistics", "records": {"eligibility": len(eligibility), "stability": len(selected)},
           "sha256": {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}}
(OUT / "checks/prepared_tables_receipt.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False), encoding="utf-8")
print(json.dumps(receipt, ensure_ascii=False, indent=2))
