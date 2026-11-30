"""Lock the nine author-indexed donor positions and two original endpoint rules."""
import hashlib
from common import *


def main():
    if (CHECK/"freeze.json").exists():
        frozen()
        print("FROZEN_INPUTS_VERIFIED")
        return
    cfg = load(PROTOCOL)
    idx = load(INDEX)
    gate = REPAIR/"current_repair_release.json"
    release = load(gate)
    assert release["scientific_method_gate"]=="HOLD_FOR_SCIENTIFIC_VALIDATION"
    assert not release["allow_full_scientific_analysis"] and not release["allow_production_website_import"]
    assert load(PREVIOUS/"checks/final_qa.json")["status"]=="PASS"
    assert sha(SOFT)==idx["local_soft_sha256"]
    pfm = idx["PFM"]
    assert pfm["matrix_id"]=="MA0024.3" and pfm["species_tax_id"]==9606
    count_record = json.dumps(pfm["counts_rows_ACGT"],sort_keys=True,separators=(",",":")).encode("utf-8")
    assert hashlib.sha256(count_record).hexdigest()==pfm["compact_sorted_counts_JSON_sha256"]
    prior_cases = read(CRC_TASK/"inputs/crc_scored_units.csv").set_index("unit_id",verify_integrity=True)
    rows,case_paths = [],[]
    for i,(donor,s) in enumerate(sorted(idx["samples"].items()),1):
        assert donor==f"P{i:03d}"
        fields = {"donor":donor,"donor_id":"GSE294559::"+donor,
                  "normal_unit":"GSE294559_"+donor+"_normal","tumor_unit":"GSE294559_"+donor}
        for tissue,prefix,g0,a0 in (("normal","NO",8911244,8911253),("tumor","TO",8911262,8911271)):
            entry = s[tissue]
            lib = prefix+f"{i:03d}"
            assert entry["GEX_library"]==lib+"_snRNA" and entry["ATAC_library"]==lib+"_snATAC"
            assert entry["GEX_gsm"]=="GSM"+str(g0+i) and entry["ATAC_gsm"]=="GSM"+str(a0+i)
            hname = f"GSE294559_{lib}.h5"
            afname = f'{entry["ATAC_gsm"]}_{lib}_atac_fragments.tsv.gz'
            assert entry["h5"]==f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294559/suppl/{hname}"
            assert entry["fragments"]==f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8911nnn/{entry["ATAC_gsm"]}/suppl/{afname}'
            for k in ("GEX_gsm","ATAC_gsm","GEX_library","ATAC_library","h5","fragments"):
                fields[tissue+"_"+k] = entry[k]
            fields[tissue+"_h5_file"],fields[tissue+"_fragment_file"] = hname,afname
        saved = s["tumor"]
        fields |= {"tumor_h5_source":saved["local_h5"],"tumor_h5_sha256":saved["recorded_h5_sha256"],
                   "tumor_n_nuclei":saved["native_RNA_nuclei"],"tumor_native_peaks":saved["native_peaks"],
                   "tumor_fragment_bytes":saved["fragments_HEAD"]["bytes"],"normal_h5_bytes":s["normal"]["h5_HEAD"]["bytes"]}
        arc = prior_cases.loc[fields["tumor_unit"]]
        p = CRC_TASK/arc.case_file
        assert sha(p)==arc.case_sha256 and arc.n_input_nuclei==fields["tumor_n_nuclei"]
        fields |= {"tumor_case":loc(p),"tumor_case_sha256":arc.case_sha256}
        case_paths.append(p)
        rows.append(fields)
    assert len(rows)==9 and sum(r["tumor_n_nuclei"] for r in rows)==48827
    write(MANIFEST,rows)
    write(INPUT/"MA0024.3_PFM.csv",pd.DataFrame(pfm["counts_rows_ACGT"]).transpose().rename_axis("base").reset_index())
    assets = [gate,REPAIR/"README.md",REPAIR/release["active_eligibility_errata"],REPAIR/release["overview"],
              REPAIR/"supervision/POLICY.md",REPAIR/"supervision/registry.json",INDEX,INSTRUCTIONS,PROTOCOL,
              SOFT,OLD_DONOR,OLD_DB,REFINE/"support_lib.R",PILOT/"assets/drug_signatures.json",
              IND/"score_formulas.py",IND/"score_adapter.R",PRIOR/"scripts/author_adapter_local.R",
              IND/"assets/proposed_program_gene_sets.json",PREVIOUS/"checks/final_qa.json",
              PREVIOUS/"checks/reproduction.json",PREVIOUS/"结果与文章安排.md",
              *(PREVIOUS/"manuscript"/x for x in ("Results.md","Methods.md","Discussion.md","图注.md")),
              CRC_TASK/"manuscript/Methods.md",CRC_TASK/"tables/crc_input_qualification.csv",
              CRC_TASK/"inputs/public/Yu_2025_author_article.pdf",INPUT/"MA0024.3_PFM.csv",*case_paths]
    save(CHECK/"freeze.json",{"time_beijing":now(),"before_new_A_or_B_effects":True,
        "known_RNA":cfg["known"],"protocol_sha256":sha(PROTOCOL),"roster_sha256":sha(MANIFEST),
        "inputs_not_yet_downloaded":True,"sources":attestation(assets)})
    event("freeze","complete","Nine fixed GSE294559 paired donors, A and B support/QC rules and motif fixed before comparisons",
          ("database-lookup","statistical-analysis"))
    print("FROZEN_MULTIOME",len(rows),now())


if __name__=="__main__":
    main()
