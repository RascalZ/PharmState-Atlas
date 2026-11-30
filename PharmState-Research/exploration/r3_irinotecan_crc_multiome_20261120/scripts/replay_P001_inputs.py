"""Rebuild P001 fragment streaming output and normal RNA features in a fresh workspace."""
from tempfile import TemporaryDirectory

from common import *
from prepare_atac import ATAC,BED,TSS
from count_atac import run_counter
from normal_rna import qualify,score
from build_db import same


def main():
    frozen()
    row = next(ordered_roster().itertuples(index=False))
    assert row.donor=="P001"
    raw = PUBLIC/row.tumor_fragment_file
    rank = ATAC/"P001"
    count = load(rank/"count_receipt.json")
    assert count["status"]=="PASS" and assess_download(raw.name)[0]
    normal = INPUT/"normal_scoring"/row.normal_unit
    old = load(normal/"scoring_receipt.json")
    ids = read(ASSIGNED).set_index("unit_id",verify_integrity=True)
    sig, = [z for z in load(IND/"assets/drug_signatures.json") if z["signature_id"]==SIGID]
    versions = load(IND/"assets/proposed_program_gene_sets.json")["cycle_program"]
    tmp_parent = (TASK/"runtime").resolve()
    assert tmp_parent.parent==TASK.resolve()
    scratch = TemporaryDirectory(prefix="P001_clean_",dir=tmp_parent)
    temp = Path(scratch.name).resolve()
    assert temp.parent==tmp_parent and temp.name.startswith("P001_clean_")
    try:
        prefix = temp/"fragment"
        run_counter(raw,BED,PUBLIC/"hg38.chrom.sizes",TSS,rank/"barcodes.txt",prefix,LOG/"P001_clean_fragment.log")
        raw_rows = []
        for suffix in ("summary.tsv","nuclei.tsv","triplets.bin","overlap_audit.tsv"):
            files = [x/(f"fragment_{suffix}") for x in (rank,temp)]
            digests = [sha(x) for x in files]
            assert digests[0]==digests[1]
            raw_rows.append({"source":rel(files[0]),"bytes":files[0].stat().st_size,"sha256":digests[0]})
        q = qualify(row,ids.loc[row.normal_unit],temp,sig,{v:versions[v] for v in (REDUCED,VERSION)})
        assert q["eligibility"]=="PASS" and q["matrix_sha256"]==old["input_sha256"]
        z = score(q,temp,sig,{v:versions[v] for v in (REDUCED,VERSION)})
        assert z["status"]=="PASS" and z["groups"]==old["groups"] and z["overlap"]==old["overlap"]
        files = [x/"cells.csv.gz" for x in (normal,temp)]
        same(*[read(p) for p in files])
        record = {"status":"PASS","time_beijing":now(),"P001_fragment_counter_output_exact":raw_rows,
                  "P001_normal_fresh_scoring_source_sha256":q["matrix_sha256"],
                  "same_numeric_normal_table":True,"normal_case_sha256":[sha(p) for p in files],
                  "normal_n_scored":z["n_scoring_nuclei"],"normal_batch_fixture":z["numerical_fixture"]}
        with (LOG/"P001_clean_normal.log").open("w",encoding="utf-8") as f:
            for p in sorted(temp.glob("R_*.log")):
                f.write(p.name+"\n"+p.read_text(encoding="utf-8",errors="replace")+"\n")
        save(CHECK/"P001_clean_replay.json",record)
        print("P001_CLEAN_INPUT_REPLAY",len(raw_rows),z["n_scoring_nuclei"],flush=True)
    finally:
        assert temp.resolve().parent==tmp_parent and temp.name.startswith("P001_clean_")
        scratch.cleanup()


if __name__=="__main__":
    main()
