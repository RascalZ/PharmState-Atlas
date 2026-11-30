from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path


TASK = Path(__file__).resolve().parent
EXP = TASK.parent
BASE = EXP.parent
PROJECT = BASE.parent
REF = EXP / 'cross_cancer_state_refinement_20261110'
IND = EXP / 'cross_cancer_independent_validation_20261110'
RAW = BASE / 'scoring' / 'signature_validation_20261105' / 'inputs'
ANN = EXP / 'pdac_predicted_sr_20261105' / 'by_PDO'


def sha(path: Path) -> str:
    d = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b''):
            d.update(block)
    return d.hexdigest()


def rows(path: Path) -> list[dict[str, str]]:
    with path.open('r', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def exclusive_write(path: Path, content: str) -> None:
    with path.open('x', encoding='utf-8', newline='\n') as f:
        f.write(content)


def main() -> None:
    assert not (TASK / 'protocol.json').exists(), 'Existing frozen protocol; stop instead of overwriting.'
    for name in ['assets', 'checks', 'inputs', 'results', 'figures', 'logs', 'scripts']:
        (TASK / name).mkdir(exist_ok=True)
    studies = []
    for row in rows(REF / 'metadata' / 'units.csv'):
        if row['dataset_id'] == 'Krieger2021_PDAC':
            studies.append({'dataset_id': row['dataset_id'], 'unit_id': row['unit_id'], 'donor_id': row['donor_id'], 'source_specimen': row['source_specimen'], 'input_file': str(REF / row['input_file']), 'support_file': str(REF / 'support' / (row['unit_id'] + '.rds')), 'matrix_dir': str(RAW / row['source_specimen']), 'cell_annotation_file': str(ANN / row['source_specimen'] / 'cell_annotations.csv.gz'), 'n_cells': int(row['n_cells'])})
    for row in rows(IND / 'metadata' / 'units.csv'):
        if row['dataset_id'] == 'GSE297148':
            studies.append({'dataset_id': row['dataset_id'], 'unit_id': row['unit_id'], 'donor_id': row['donor_id'], 'source_specimen': row['unit_id'], 'input_file': str(IND / row['input_file']), 'support_file': str(IND / 'support' / (row['unit_id'] + '.rds')), 'matrix_dir': str(IND / 'units' / row['unit_id']), 'cell_annotation_file': '', 'n_cells': int(row['n_cells'])})
    studies.sort(key=lambda x: (x['dataset_id'], x['unit_id']))
    assert len(studies) == 16 and len({x['donor_id'] for x in studies}) == 16
    assert sum(x['dataset_id'] == 'Krieger2021_PDAC' for x in studies) == 12
    assert sum(x['dataset_id'] == 'GSE297148' for x in studies) == 4
    gene_old = REF / 'metadata' / 'fixed_program_gene_sets.json'
    gene_new = IND / 'assets' / 'proposed_program_gene_sets.json'
    assert sha(gene_old) == sha(gene_new)
    asset_sources = [gene_new, IND / 'assets' / 'drug_signatures.json', IND / 'assets' / 'all11_drug_signatures.json']
    for p in asset_sources:
        (TASK / 'assets' / p.name).write_bytes(p.read_bytes())
    fixed = json.loads(gene_new.read_text(encoding='utf-8'))
    assert {p:len(fixed[p]['common_raw4']) for p in ['EMT_program','hypoxia_program','apoptosis_program']} == {'EMT_program':194,'hypoxia_program':190,'apoptosis_program':159}

    sources = []
    def add(path: Path, role: str, unit: str = '') -> None:
        assert path.is_file(), str(path)
        sources.append({'unit_id': unit, 'role': role, 'path': str(path), 'bytes': path.stat().st_size, 'sha256': sha(path)})
    for path, role in [(BASE/'current_repair_release.json','release'),(BASE/'cohort/eligibility_errata_20261104.json','active_errata'),(REF/'protocol.json','prior_refinement_protocol'),(IND/'protocol.json','independent_validation_protocol'),(REF/'support_lib.R','prior_refinement_support_code'),(IND/'support_lib.R','prior_independent_support_code'),(REF/'metadata/fixed_program_gene_sets.json','prior_fixed_genes'),(IND/'assets/drug_signatures.json','fixed_three_signatures'),(IND/'assets/all11_drug_signatures.json','fixed_11_signature_inputs'),(REF/'metadata/units.csv','prior_unit_metadata'),(IND/'metadata/units.csv','independent_unit_metadata')]:
        add(path, role)
    for u in studies:
        uid = u['unit_id']
        add(Path(u['input_file']), 'existing_score_labels_programs_and_technical', uid)
        add(Path(u['support_file']), 'previous_M2_support_and_basis', uid)
        if u['cell_annotation_file']:
            add(Path(u['cell_annotation_file']), 'validated_barcode_to_cell_id_mapping', uid)
        for name in ['matrix.json','genes.txt','cells.txt','x.bin','i.bin','p.bin']:
            add(Path(u['matrix_dir']) / name, 'existing_sparse_count_matrix_component', uid)
        print('HASHED_INPUTS', u['dataset_id'], uid, flush=True)
    source_path = TASK / 'inputs' / 'frozen_input_manifest.csv'
    with source_path.open('x', encoding='utf-8-sig', newline='') as f:
        w=csv.DictWriter(f,fieldnames=['unit_id','role','path','bytes','sha256']); w.writeheader(); w.writerows(sources)
    unit_path=TASK/'inputs'/'frozen_units.csv'
    with unit_path.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(studies[0]));w.writeheader();w.writerows(studies)

    protocol = {
      'version':'1.0', 'stage':'frozen before calculating any new same-cell cooccurrence or gene effects',
      'frozen_utc':datetime.now(timezone.utc).isoformat(),
      'analysis_type':'post-discovery exploratory descriptive follow-up, not prospective preregistration or independent confirmation',
      'question':'Within already studied PDAC PDOs, do three fixed non-cycle program scores occur low or high in the same cell under the existing oxaliplatin prediction groups, and what shared genes and fixed gene contributions support the contrasts?',
      'studies':{'Krieger2021_PDAC':{'planned_donors':12,'planned_units':12,'assay':'scRNA UMI; prior PDAC organoids','role':'prior cohort'},'GSE297148':{'planned_donors':4,'planned_units':4,'assay':'snRNA UMI; new PDAC organoids','role':'independent-direction cohort'}},
      'identity':'Previously established IDs and mapping only; no genomic identity assay; no approved malignant-only PDAC annotation; no new cohort or units; studies remain separate.',
      'drug':{'name':'oxaliplatin','signature_id':'sig-21426','source':'CTRP','methods':['ucell_signed','bcs'],'primary_method':'ucell_signed'},
      'grouping':'Reuse existing frozen q25/q75 strict-tail pred_S/pred_R labels and scores; do not rescore or relabel. Groups mean relative prediction, not measured treatment response.',
      'programs':['EMT_program','hypoxia_program','apoptosis_program'],
      'full_program_gene_counts':{'EMT_program':194,'hypoxia_program':190,'apoptosis_program':159},
      'primary_population':'For each unit and method reuse stored common_raw4, all-cell, sig-21426 M2 supports. The three original program records must each be eligible and have identical support indices; if not, retain reasons and mark the joint comparison HOLD. Never enlarge or reselect support to rescue a result.',
      'support_inheritance':'Original finite score >=400, distinct scores >=4, original tail >=100 each, depth/cycle 5–95% overlap, retained tail >=100 each, original mixed-bin, rank, kappa and group residual variance rules remain as recorded in prior support; use the same indices and stored spline bases. Eligibility is not a clinical or biological validity claim.',
      'outcome_score':'Per-cell arithmetic mean of log1p(raw UMI / per-cell total UMI * 10000) over each fixed uniquely matched program list. Reconstruct from existing sparse inputs and require matching old program columns within 1e-8; cell order and total UMI must match exactly. If fail, affected unit HOLD.',
      'cooccurrence':{'primary':'joint low: all three scores strictly below pooled-within-supported-unit 25th percentiles, same thresholds for S and R','secondary':'joint high: all three scores strictly above pooled-within-supported-unit 75th percentiles; all eight low/not-low patterns; pairwise within-group Spearman rho','quantile':'R type 7; pooled S+R supported cells per unit and method, separately for each program version','ties':'equal cutoff is not low/high; report ties and achieved marginal rates; full supported S/R denominators unchanged','zero':'record observed zero event counts; if binary event lacks variation in either group report raw counts and HOLD conditional coefficient','independence_reference':'Within each group descriptively report product of three marginal event fractions and observed minus product; this is an accounting reference, not a test or evidence of causal independence.','covariate_comparison':'On identical retained cells report raw group prevalence difference M0 and linear conditional G coefficient M2 using the inherited ns(log1p UMI,3)+ns(cycle,3) design and stored knots. Linear probability coefficient is a descriptive conditional contrast, not a causal risk difference; record percentage of predictions outside [0,1].','all_patterns':'Report all 8 binary low/not-low combinations per group and counts including zero; ties counted as not-low and separately recorded.'},
      'sensitivity_program_versions':{'fixed_full':'all common_raw4 genes','remove_all11':'existing user-approved common_raw4_remove_all11 list','exclusive3':'fixed full list excluding every gene present in either of the other two full noncycle lists','exclusive3_remove_all11':'intersection of exclusive3 with existing remove_all11 list'},
      'sensitivity_rules':'All reduced lists are deterministic predeclared diagnostic subsets of the original, not newly named programs. Reuse identical original M2 cells, original scores/labels and original full-cycle covariate. Recompute each version\'s pooled thresholds on those same cells; report list sizes and changed cutoffs. Empty/degenerate subsets are HOLD and do not imply a biological null.',
      'gene_contributions':'Only full fixed EMT/hypoxia/apoptosis genes. For the same support and existing M2 design, estimate each gene log-normalized G coefficient by OLS without p-values. Contribution to program G coefficient is gene coefficient / fixed list size; sum must reproduce prior M2 program coefficient within 1e-8. Report every gene/donor/method, signed sums by shared-program and input-gene membership, positive/negative counts and absolute contribution concentration. No gene selection for mechanistic claims.',
      'gene_overlap':'Output all fixed genes with their three-program memberships, membership in oxaliplatin up/down and any of the fixed 11 drug signatures, complete pairwise/triple intersections and pairwise Jaccard, including exact gene lists.',
      'inference':'No cell-level inference; unit estimates then donor-equal summaries within each study separately. Report all donors, mean, range, positive/negative/zero, HOLD reason and actual group counts; no new P/q, confidence intervals, pooled donor sample size or confirmatory success. A near-zero sign change is descriptive instability, not a mechanism.',
      'interpretation':'Co-low is relative to each donor/method common-support distribution, not an absolute low state or a molecular subtype. Gene overlap, shared RNA inputs, detection depth and cycle adjustments limit specificity; co-occurrence is not causal or drug specific.',
      'input_manifest_sha256':sha(source_path), 'unit_manifest_sha256':sha(unit_path),
      'source_protocol_sha256':{'refinement':sha(REF/'protocol.json'),'independent_validation':sha(IND/'protocol.json')},
      'assets_sha256':{p.name:sha(TASK/'assets'/p.name) for p in asset_sources},
      'budget':{'wall_hours':4,'workers':1,'native_threads':1,'peak_working_RAM_target_GiB':2,'task_disk_limit_GiB':4,'checkpoint':'per unit; preserve prior inputs and failures'},
      'stop':'Complete this fixed two-study/one-signature panel and deliver all rows, gene overlap, figures and checks; no new cohorts, all-gene DE/GSEA, training, mechanism claims, release/production changes, Feishu or other-chat messaging.'
    }
    payload=json.dumps(protocol,ensure_ascii=False,indent=2)+'\n'
    exclusive_write(TASK/'protocol.json',payload)
    protocol_sha=sha(TASK/'protocol.json')
    plan='''# PDAC 奥沙利铂三程序共现：冻结方案\n\n本方案在计算本轮细胞共现和固定基因贡献之前冻结，是看过既有结果后的有限探索，不能称为前瞻性注册或确认性验证。\n\n- 研究范围：既有 Krieger2021 PDAC 12 位供者、GSE297148 PDAC 4 位供者；研究分开，先单位、再供者等权。单细胞和单核测量不混为同一批样本。\n- 固定奥沙利铂 CTRP sig-21426、UCell signed 和 Beyondcell、原先已保存的 S/R 标签；三个程序固定为 EMT样、缺氧、凋亡。\n- 先复用各方法的三个原 M2 共同支持。如果三程序的原支持均合格且细胞索引一致，就在那一批 S/R 细胞中分析；否则共同终点 HOLD 并给出原因。不重选细胞或放宽门槛。\n- 主要共现为一个细胞的三项分数同时低于该单位/方法、共同支持细胞合并后的各程序第25百分位；次要报告同时高于第75百分位及全部8种低/非低组合。相等阈值不记低/高，报告边界数量。计算每组实际人数、比例和边际比例乘积作记账参照。\n- 对同一批细胞报告原始比例 S−R，以及与原分析一致的深度＋周期样条线性条件系数；二者均为描述性量，不作细胞显著性检验。事件完全没有组内变化时，原始人数照报，条件系数 HOLD。\n- 固定完整基因集为主；另外机械地排除11条签名输入、排除三个程序彼此共享的基因、以及同时排除两者，作为受限敏感性版本。版本在同一细胞与原周期协变量下比较，分别重算其分位线。缩减集合不是完整原程序。\n- 对固定基因集逐基因计算同支持、同模型的 S−R 系数，除以该程序基因数得到贡献；贡献相加须复现原程序的 M2 系数。完整报告基因贡献、程序交叠和与签名输入交叠，不依结果补挑基因或推断机制。\n- 两研究分别报告每供者的原始人数、效应、范围、同向、分歧、HOLD及方法依赖；无新 P/q/置信区间。既有0/24、0/9和release不改。\n\n详细可机器读取定义、源数据清单哈希、资源预算和停止条件见 protocol.json。\n\n冻结协议 SHA-256: `'''+protocol_sha+'''`\n'''
    exclusive_write(TASK/'方案.md',plan)
    receipt={'protocol_sha256':protocol_sha,'input_manifest_sha256':sha(source_path),'unit_manifest_sha256':sha(unit_path),'frozen_utc':protocol['frozen_utc'],'new_cooccurrence_or_gene_outcomes_before_freeze':False,'hash_check_files':len(sources)}
    exclusive_write(TASK/'checks'/'freeze_receipt.json',json.dumps(receipt,ensure_ascii=False,indent=2)+'\n')
    event={'event_id':'pdac_cooccurrence_20261113_start_and_freeze','utc':protocol['frozen_utc'],'phase':'prospective protocol for post-discovery exploratory follow-up','skills':[{'role':'primary','path':str(PROJECT/'.agents/skills/experimental-design/SKILL.md'),'sha256':sha(PROJECT/'.agents/skills/experimental-design/SKILL.md')},{'role':'support','path':str(PROJECT/'.agents/skills/statistical-analysis/SKILL.md'),'sha256':sha(PROJECT/'.agents/skills/statistical-analysis/SKILL.md')}],'inputs':['prior Krieger PDAC 12 donors','prior GSE297148 PDAC 4 donors','fixed support, signatures, program sets and release'], 'outputs':['protocol.json','方案.md','inputs/frozen_input_manifest.csv','checks/freeze_receipt.json'],'acceptance':{'status':'pending','criteria':['original support and cell alignment verified','all planned donor outcomes or explicit HOLD','same-cell and gene decompositions checked','no cell inference, no mechanism claims']},'notifications':'local record only; user directs no Feishu or other-session messages'}
    exclusive_write(TASK/'activity_log.jsonl',json.dumps(event,ensure_ascii=False)+'\n')
    print('FROZEN',protocol_sha,'input_files',len(sources),'donors',len(studies),flush=True)


if __name__=='__main__':
    main()
