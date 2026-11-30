"""Bind GEO author-designated GEX and ATAC exports to each tissue and donor."""
from common import *
from qualify_crc import soft_entities


def main():
    frozen()
    data = soft_entities(SOFT)
    series = data["^SERIES","GSE294559"]
    files = {x.replace("ftp://","https://",1) for x in series["!Series_supplementary_file"]}
    rows = []
    for r in ordered_roster().itertuples(index=False):
        for tissue in ("tumor","normal"):
            def field(x): return getattr(r,tissue+"_"+x)
            g,a = [data.get(("^SAMPLE",field(m+"_gsm")),{}) for m in ("GEX","ATAC")]
            prefix = f"Multiome,colorectal organoid,{tissue}_organoid_{r.donor},"
            why = []
            if g.get("!Sample_title")!=[prefix+"GEX"] or a.get("!Sample_title")!=[prefix+"ATAC"]:
                why.append("donor_tissue_title_mismatch")
            extras = Path(field("h5_file")).name.removeprefix("GSE294559_")
            for assay,record,molecule in (("GEX",g,"total RNA"),("ATAC",a,"genomic DNA")):
                desc = record.get("!Sample_description",[])
                if (record.get("!Sample_source_name_ch1")!=["colorectal organoid"] or
                        record.get("!Sample_molecule_ch1")!=[molecule] or
                        record.get("!Sample_taxid_ch1")!=["9606"] or
                        "Library name: "+field(assay+"_library") not in desc or extras not in desc):
                    why.append(assay+"_file_or_library_description_unverified")
            direct_atac = [v.replace("ftp://","https://",1) for v in a.get("!Sample_supplementary_file_1",[])]
            expected_basename = field("fragment_file").removeprefix(field("ATAC_gsm")+"_")
            if (field("h5") not in files or direct_atac!=[field("fragments")] or
                    expected_basename not in a.get("!Sample_description",[])):
                why.append("supplementary_file_link_unverified")
            g_processing = g.get("!Sample_data_processing",[])
            digest = any("vireo" in x.casefold() and "barcode" in x.casefold() for x in g_processing)
            if not digest:
                why.append("author_demultiplex_description_missing")
            rows.append({"donor":r.donor,"donor_id":r.donor_id,"tissue":tissue,"unit_id":field("unit"),
                         "GEX_gsm":field("GEX_gsm"),"ATAC_gsm":field("ATAC_gsm"),
                         "GEX_library":field("GEX_library"),"ATAC_library":field("ATAC_library"),
                         "rna_barcode_namespace":field("GEX_gsm")+"::"+field("GEX_library"),
                         "GEX_title":"|".join(g.get("!Sample_title",[])),"ATAC_title":"|".join(a.get("!Sample_title",[])),
                         "GEX_h5_author_description":extras,"H5_url":field("h5"),"fragments_url":field("fragments"),
                         "demultiplex_evidence":"author processed mixed GEM datasets using SNP-based Vireo assignment",
                         "original_GEM_pool_identity":"not exported as a separate public key",
                         "identity_status":"PASS" if not why else "HOLD","identity_reason":"|".join(why)})
    frame = pd.DataFrame(rows)
    assert len(frame)==18 and frame.unit_id.is_unique and frame.GEX_gsm.is_unique and frame.ATAC_gsm.is_unique
    write(ASSIGNED,frame)
    event("author_identity","complete",f"Author SOFT has {int(frame.identity_status.eq('PASS').sum())}/18 directly assigned RNA/ATAC units",
          ("database-lookup",))
    print("AUTHOR_IDENTITY",frame.identity_status.value_counts().to_dict())


if __name__=="__main__":
    main()
