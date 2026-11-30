"""Freeze the actual previous B RNA sources before analyzing any type-level effect."""
import sys
from common import *

def resolve(base,p):
    return (base/p).resolve()

def main():
    receipt=CHECK/"protocol_freeze.json"
    if receipt.exists():
        fixed()
        print("RNA_PROTOCOL_ALREADY_FROZEN")
        return
    release=REPAIR/"current_repair_release.json"
    current=load(release)
    assert current["scientific_method_gate"]=="HOLD_FOR_SCIENTIFIC_VALIDATION"
    assert not current["allow_production_website_import"]
    assert load(MULTIOME/"checks/final_qa.json")["status"]=="PASS"
    assert load(MULTIOME/"checks/reproduction.json")["status"]=="PASS"
    signed=read(OLD_B)
    assert signed.signature_id.eq(SIG).all() and set(signed.version)==set(VERSIONS)
    assert len(signed)==36 and signed.pair_is_estimable.all()
    assert not signed[["donor","method","version"]].duplicated().any()
    old_roster=read(MULTIOME/"inputs/roster.csv").set_index("donor",verify_integrity=True)

    rows,expect,assets=[],[],[]
    for u in identity().itertuples(index=False):
        subset=signed[signed.donor.eq(u.donor)]
        first=subset.iloc[0]
        prev=old_roster.loc[u.donor]
        if u.tissue=="normal":
            case=resolve(MULTIOME,first.normal_case_file)
            support=resolve(MULTIOME,first.normal_support_source)
            raw=resolve(PROJECT,first.normal_h5_source)
            case_hash,raw_hash=first.normal_case_sha256,first.normal_h5_sha256
            assert first.normal_unit==u.unit_id and first.normal_GEX==u.GEX_gsm
        else:
            case=resolve(MULTIOME,first.old_tumor_case)
            support=CYCLE/"support"/(u.unit_id+".csv.gz")
            raw=resolve(PROJECT,first.tumor_h5_source)
            case_hash,raw_hash=prev.tumor_case_sha256,first.tumor_h5_sha256
            assert first.tumor_unit==u.unit_id and first.tumor_GEX_gsm==u.GEX_gsm
        a,b,c=(attest(x) for x in (case,support,raw))
        assert a["sha256"]==case_hash and c["sha256"]==raw_hash
        assets.extend([a,b,c])
        rows.append({"unit_id":u.unit_id,"donor":u.donor,"donor_id":u.donor_id,
          "tissue":u.tissue,"gsm":u.GEX_gsm,"library":u.GEX_library,
          "namespace":u.rna_barcode_namespace,"raw_path":relative(raw),"raw_sha256":raw_hash,
          "case_path":relative(case),"case_sha256":case_hash,"support_path":relative(support),
          "support_sha256":b["sha256"],"previous_result":relative(OLD_B)})
        for z in subset.itertuples(index=False):
            if u.tissue=="normal":
                x=(z.normal_n_input,z.n_original_finite,z.n_original_S,z.n_original_R,z.normal_support_S,
                   z.normal_support_R,z.D_low,z.D_high,z.delta_normal,z.normal_plan_id)
            else:
                x=(z.tumor_n_input,z.tumor_orig_finite,z.tumor_orig_S,z.tumor_orig_R,z.tumor_support_S,
                   z.tumor_support_R,z.tumor_D_low,z.tumor_D_high,z.delta_tumor,z.tumor_plan_id)
            cols=("old_n_input","old_finite","old_original_S","old_original_R","old_support_S","old_support_R",
                  "old_D_low","old_D_high","old_effect","previous_plan_id")
            expect.append(dict(zip(cols,x))|{"unit_id":u.unit_id,"donor":u.donor,"tissue":u.tissue,
                  "method":z.method,"version":z.version,"genes":int(z.cycle_genes),"signature_id":SIG})
    units,ex=IN/"units.csv",IN/"expected_original_B.csv"
    write(units,rows); write(ex,expect)
    assert len(expect)==72
    base=[TASK/"protocol.json",units,ex,release,REPAIR/current["active_eligibility_errata"],REPAIR/"README.md",
          REPAIR/current["overview"],HANDOFF,IDENTITY,OLD_B,OLD_DB,SOFT,MULTIOME/"protocol.json",
          MULTIOME/"checks/final_qa.json",MULTIOME/"checks/reproduction.json",
          MULTIOME/"scripts/normal_m1.R",REFINE/"support_lib.R",
          MULTIOME/"tables/normal_groups.csv",CRC/"tables/crc_scoring_groups.csv",
          IND/"assets/proposed_program_gene_sets.json",IND/"assets/drug_signatures.json"]
    save(receipt,{"status":"FROZEN_BEFORE_NEW_OUTCOMES","time_beijing":now(),
          "core":[attest(p) for p in base],"cases":assets,
          "runtime":{"python":sys.version.split()[0],"numpy":np.__version__,"pandas":pd.__version__,
                     "R":str(R)},"n_units":18,"n_baseline_positions_per_version":36})
    record("protocol","frozen","Nine prior B RNA pairs and primary rules locked before type effects",
           ("statistical-analysis","database-lookup"))
    print("RNA_PROTOCOL_FROZEN",now(),len(rows),len(assets))

if __name__=="__main__":
    main()
