from common import *
import shutil

checks=json.loads((R/'final_checks.json').read_text())
failed=[a['check'] for a in checks['checks'] if not a['passed']]
assert failed==['observed_host_memory_above_reserve'],failed
archive=R/'protocol_archive/final_audit_first';archive.mkdir(exist_ok=True)
for name in ['final_checks.json','final_audit.py']:
    if not (archive/name).exists():shutil.copy2(R/name,archive/name)
logs=[json.loads(s) for s in (R/'logs/resources.jsonl').read_text().splitlines()]
low=[a for a in logs if a['free_GiB']<.5]
assert len(low)==3
review=dict(utc=now(),status='RESOURCE_EXCEPTION_REVIEWED_AND_RETAINED',resource_log_sha256=sha(R/'logs/resources.jsonl'),n_snapshots=len(logs),n_below_reserve=len(low),low_snapshots=low,threshold_GiB=.5,minimum_observed_free_GiB=min(a['free_GiB'] for a in logs),numerical_checks='All other final checks passed, including 1644 complete runs and all frozen source/code identities.',interpretation='The host-memory reserve was not maintained in three periodic observations. This is a resource deviation, not an all-checks PASS. Both already-running workers completed without missing runs or numerical errors; no additional R process was launched at these times. Host snapshots cannot establish the cause of pressure, continuous peak memory, or absence of all memory pressure. The deviation is retained; the scientific comparison uses the complete frozen outputs. No thresholds, B, numerical methods, results or NO_GO rules were changed.',action='Document the exception and finish this bounded diagnostic. No rerun solely to erase a resource deviation. A future run should add continuous guard/back-pressure between contrasts; no live inferential code was changed here.')
jsave(R/'resource_exception_review.json',review)
figs=['01_matched_reference','02_real_PDO_effects','03_actual_leave_one','04_source_ordering']
qa=dict(utc=now(),status='VISUALLY_REVIEWED',scope='Agent inspected final PNGs using view_image. PDFs generated from the same plot objects; not separately raster-inspected.',figures=[dict(name=n,png_sha256=sha(R/'figures'/f'{n}.png'),pdf_sha256=sha(R/'figures'/f'{n}.pdf')) for n in figs],checks=['All199 controls in each family retained; no outcome-dependent clipping.','All12 PDOs shown in each fixed-effect panel.','All192 LOO target points plus16 full-data values shown.','Axes, captions and labels readable; leftmost LOO label clipping corrected with two-line labels.','Predicted S/R and noncausal interpretation explicitly stated.'],implementation_fixes=['Pandas True/False text explicitly parsed as logical before R plotting.','Panel order and display labels clarified; no numeric data changed.','All-pathway CSV emits a pandas mixed-dtype warning because LOO rows intentionally have no new full-pair FDR; this field is not used in gene-support or numerical-audit calculations.'])
jsave(R/'figures/visual_QA.json',qa)
(R/'figures/图注.md').write_text('''# 图注与阅读方法

1. `01_matched_reference`：两类各199对随机签名的完整主指标分布。每对签名的指标取16个预定有符号NES的最小值；虚线为真实签名。表达/检出匹配对照4/199达到真实值，增加周期相关性匹配后为78/199。它是条件匹配参照，不是药效或因果检验。
2. `02_real_PDO_effects`：移除对应评分输入后，固定E2F/G2M基因集合的逐PDO平均logCPM差。每面板12位独立供者；显示点估计，不是单PDO显著性或真实药敏。
3. `03_actual_leave_one`：每次真实移除一个PDO并重新拟合edgeR及fgsea。空心点为留一结果，菱形为全部12个PDO。唯一负NES对应P=0.512，不作为明确反向机制。
4. `04_source_ordering`：每点为一个签名对在12个PDO内跨来源细胞排序相关的中位数；虚线为真实签名。细胞没有作为独立推断样本。

四张最终PNG已目视检查，未见剩余裁切或标签重叠。PDF来自相同绘图对象，未单独栅格化检查。完整来源及图件哈希见 `provenance.json`、`visual_QA.json`。图00为前期20个完整比较的校验QC，不用于新增样本排除。
''',encoding='utf-8')
event('resource_and_figure_review','completed',['statistical-analysis','scientific-visualization'],['final_checks.json','logs/resources.jsonl','figures/'],['resource_exception_review.json','figures/visual_QA.json','figures/图注.md'],'All computational checks passed except three host-memory-reserve observations. Exception retained, not relabelled as all checks PASS. Final four PNGs visually reviewed; plotting-only fixes recorded. Current release and active errata reread; HOLD unchanged.')
print('REVIEW_COMPLETE: resource exception retained; final figures reviewed',flush=True)
