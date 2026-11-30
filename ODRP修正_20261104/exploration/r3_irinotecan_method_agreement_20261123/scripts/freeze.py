"""Seal the existing inputs and all new comparisons before interpreting any joint effect."""
from agreement import *
import platform
import subprocess

def main():
    folders()
    ck=CHK/"protocol_freeze.json"
    if ck.exists():
        require(load(ck)["artifacts"])
        print("PROTOCOL_VERIFIED")
        return
    draft=load(CHK/"first_review_freeze.json")
    require(draft["artifacts"])
    assert not (TAB/"unit_effects.csv").exists()
    r=read(ROSTER)
    core=[HAND,ROSTER,UNIT,DONOR,MEMB,MODEL_LIB,TBL_A,TBL_B,SOURCE_DB,TYPES/"tables/donor_positions.csv",
          CYCLE/"protocol.json",MULTI/"protocol.json",MULTI/"inputs/roster.csv",CRC/"tables/study_qualification.csv",
          REPAIR/"README.md",REPAIR/"current_repair_release.json",REPAIR/load(REPAIR/"current_repair_release.json")["active_eligibility_errata"]]
    cases={CYCLE/v for c in ("input_file","labels_file") for v in r[c].dropna()}
    cases.update(CYCLE/v for v in selected(UNIT).support_source.dropna().unique())
    for d in range(1,10):
        folder=MULTI/"inputs/atac"/f"P{d:03d}"
        cases.update(folder/f for f in ("native_axis.csv.gz","blind_QC.csv.gz","chromVAR_nuclei.csv.gz",
                                         "count_receipt.json","motif_receipt.json","assignment_receipt.json"))
    prot={"frozen_at":now(),"signature":SIG,"studies":list(STUDIES),"roster":"83 units, 42 donor-study positions; no new studies",
          "known":{"positive_original_U_and_B":"37/38 each","old_ATAC_positive":"8/9 each; RNA & Z positive by both 7/9",
                   "normal_positive":"9/9 each","typed":"P006 normal only; composition 0/36"},
          "comparisons":{"both":["S/S","R/R"],"ucell_only":["S/middle","R/middle"],"bcs_only":["middle/S","middle/R"]},
          "primary":"both, 164 genes; two single-method comparisons secondary. Opposite, ties, unclassifiable and unscored kept separately.",
          "keys":"dataset, donor, culture, library and native cell ID. All inherited labels. Input-absent counts are unknown.",
          "pilot":"P001 colorectal plus all four JK152 PDE units before expanding",
          "parent_gate":"Each original method: at least 400 finite scores, four distinct scores, 100 strict S and R. Reconcile with archived groupable flag.",
          "RNA":"M1 group + ns(log1p(RNA UMI),3). Original preflight. Both tails at least 100, common 5th–95th percentiles inclusive, >=4 unique depth, pooled quintile bins with both arms: >=100 and >=0.50 per arm. Full rank, scaled kappa <=1e8, G residual variance fraction >=0.05. Arm variance >1e-12.",
          "sensitivity":"312 outcome on exactly the same IDs and X as 164. Require finite nondegenerate outcomes; do not retrim.",
          "ATAC":"CRC tumor, original validated native axis, fragment recount on common hg38 peaks, original blind QC, finite 164/MA0024.3 Z. Original M2 preflight, both log-depth ranges, mixed 5x5 bins. Same nuclei for both outcomes.",
          "summaries":"Equal eligible units per donor, equal donors within study. Signed difference S-R; near-zero RNA |delta|<0.01 reported with sign. No pooled effect across studies. Original methods shown separately.",
          "comparability":"Report own supports, same-unit pairwise and all-three cohorts. Per arm U and B percentiles = average tie rank / all finite scores in that unit, original RNA depth and retention. Both vs corresponding only subset: on the individual M1 supports, intersect 5th–95th rank/depth ranges within each high/low arm and shared high/low D intervals across both contrasts. Pooled 5x5 rank-depth bins per arm, take equal counts per bin by deterministic SHA256(unit,method,arm,full cell ID). Keep >=100 per arm and original mixed-bin/design gates on fixed matched IDs. Require absolute SMD <=0.10 for both rank and depth within each arm. Show before/after on identical eligible units, or give HOLD. No percent attribution.",
          "uncertainty":"Within study entire donors sampled together across all effects on same subset. Seed 208982026, 20000 draws, percentile 95% CI when >=6 donors; leave one donor out when >=3. Small n show points and range.",
          "fallback":"Report real counts, empty estimates and reasons at each gate; no reclassification or target replacement.",
          "software":{"python":platform.python_version(),"pandas":pd.__version__,"numpy":np.__version__,
                      "R":subprocess.check_output(["D:/Env/R-4.4.0/bin/Rscript.exe","--version"],stderr=subprocess.STDOUT,text=True).strip()}}
    save(ROOT/"protocol.json",prot)
    inputs=[receipt(f) for f in sorted(set(core)|cases)]
    write(IN/"source_hashes.csv",inputs)
    save(ck,{"frozen_at":now(),"artifacts":[receipt(ROOT/"protocol.json"),receipt(IN/"source_hashes.csv"),receipt(CHK/"first_review_freeze.json")],"core_and_cases":inputs})
    event("protocol_sealed","Before new coefficients; official inputs and support/matching/aggregation fixed",["statistical-analysis"])
    print("PROTOCOL_FROZEN",len(inputs))
if __name__=="__main__": main()
