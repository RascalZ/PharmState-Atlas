"""Prepare validated fragment counts and label-blind per-nucleus diagnostics."""
import argparse
import gzip
import subprocess

from scipy import sparse
from common import *
from prepare_atac import ATAC,BED,TSS,CONS

EXE = TASK/"runtime/count_fragments.exe"


def run_counter(fragment,peaks,sizes,tss,barcodes,prefix,log):
    paths = [fragment,peaks,sizes,tss,barcodes,prefix]
    line = [str(EXE),*(rel(p) for p in paths)]
    with log.open("wb") as sink:
        subprocess.run(line,cwd=TASK,stdout=sink,stderr=subprocess.STDOUT,check=True)


def fixture():
    root = INPUT/"counter_fixture"
    root.mkdir(parents=True,exist_ok=True)
    a,b = "AAAAAAAAAAAAAAAA-1","CCCCCCCCCCCCCCCC-1"
    tests = [("chr1",0,10,a,5),("chr1",10,11,a,2),("chr1",19,26,a,1),
             ("chr1",19,26,a,3),("chr1",20,25,a,1),("chr1",25,30,b,4),("chr1",30,32,b,1),
             ("chr1",32,33,"AAAAAAAAAAAAAAAA-2",2),("chrUn_KI270442v1",0,2,a,1)]
    p = root/"fixture.tsv.gz"
    with gzip.open(p,"wt",encoding="ascii",newline="\n") as f:
        for z in tests:
            f.write("\t".join(map(str,z))+"\n")
    bed,ann,tags = [root/n for n in ("fixture_peaks.bed","fixture_tss.tsv","fixture_barcodes.txt")]
    bed.write_text("chr1\t10\t20\t1\nchr1\t25\t30\t2\n",encoding="ascii")
    ann.write_text("chr1\t9\t11\tC\t1\nchr1\t25\t30\tF\t1\n",encoding="ascii")
    tags.write_text(a+"\n"+b+"\n",encoding="ascii")
    run_counter(p,bed,PUBLIC/"hg38.chrom.sizes",ann,tags,root/"counts",root/"run.log")
    x = np.fromfile(root/"counts_triplets.bin",dtype="<u4").reshape(-1,3)
    np.testing.assert_array_equal(x,[[0,0,2],[1,0,1],[1,1,1]])
    stats = pd.read_csv(root/"counts_nuclei.tsv",sep="\t")
    assert stats.usable_fragments.tolist()==[4,2] and stats.in_peak_unique_fragments.tolist()==[2,1]
    assert stats.multi_peak_fragments.tolist()==[1,0] and stats.fragment_read_support_sum.tolist()==[9,5]
    assert stats.duplicate_rows.tolist()==[1,0] and stats.tss_center.tolist()==[3,0] and stats.tss_flank.tolist()==[1,2]
    save(CHECK/"counter_fixture.json",{"status":"PASS","time_beijing":now(),
        "executable_sha256":sha(EXE),"tests":["start/end half-open","bridging fragment yields two peak counts but one FRiP fragment",
              "read-support ignored in count","exact barcode suffix","duplicate row","nonstandard contig","TSS adjusted ends"],
        "outputs":attestation([root/"counts_triplets.bin",root/"counts_nuclei.tsv",root/"counts_summary.tsv"])})
    print("COUNTER_FIXTURE_PASS",flush=True)


def audit_prefix(fragment,sample,peaks):
    plan = pd.read_csv(sample,sep="\t").sort_values("fragment_row")
    if not len(plan):
        return {"verified_rows":0,"reason":"no matching fragment in fixed 5,000,000-row prefix"}
    subsets = {ch:g for ch,g in peaks.groupby("chrom",sort=False)}
    locs = {int(z.fragment_row):z for z in plan.itertuples(index=False)}
    hit = 0
    i = 0
    with gzip.open(fragment,"rt",encoding="ascii") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            i+=1
            d = locs.get(i)
            if d is None:
                continue
            chrom,a,b,barcode,copies = line.rstrip().split("\t")
            a,b,copies = map(int,(a,b,copies))
            assert (chrom,a,b,barcode,copies)==(d.chrom,d.start0,d.end,d.barcode,d.read_support)
            g = subsets.get(chrom,peaks.iloc[:0])
            cand = g[g.start0.lt(b)&g.end.gt(a)].peak_id.to_numpy()
            assert len(cand)==d.n_peaks and (int(cand[0]) if len(cand) else 0)==d.first_peak_id
            hit += 1
            if hit==len(locs):
                break
    assert hit==len(plan)
    return {"verified_rows":hit,"hit_counts":{str(k):int(v) for k,v in plan.n_peaks.clip(upper=2).value_counts().items()},
            "max_fragment_row_scanned":i}


def count_unit(u,peaks,identity):
    folder = ATAC/u.donor
    final = folder/"count_receipt.json"
    raw = PUBLIC/u.tumor_fragment_file
    if identity.identity_status!="PASS":
        return {"donor":u.donor,"status":"HOLD","reason":identity.identity_reason}
    okay,why = assess_download(raw.name)
    if not okay:
        return {"donor":u.donor,"status":"HOLD","reason":why}
    raw_receipt = load(download_receipt(raw.name))
    sources = { "gz_sha256":raw_receipt["sha256"],"native_barcodes_sha256":sha(folder/"barcodes.txt"),
                "peaks_sha256":sha(BED),"tss_sha256":sha(TSS),"counter_sha256":sha(EXE)}
    if final.is_file():
        prior = load(final)
        if prior["status"]=="PASS" and prior["sources"]==sources:
            check_attestation(prior["outputs"])
            return prior
    prefix = folder/"fragment"
    try:
        run_counter(raw,BED,PUBLIC/"hg38.chrom.sizes",TSS,folder/"barcodes.txt",prefix,folder/"fragment_count.log")
    except subprocess.CalledProcessError as exc:
        msg = (folder/"fragment_count.log").read_text(encoding="utf-8",errors="replace").strip()
        return {"donor":u.donor,"status":"HOLD","reason":f"fragment assembly/count failed: {msg}", "exit":exc.returncode}
    summary = pd.read_csv(folder/"fragment_summary.tsv",sep="\t").iloc[0]
    qc = pd.read_csv(folder/"fragment_nuclei.tsv",sep="\t")
    h5 = read(folder/"native_axis.csv.gz")
    d = h5.merge(qc,on="barcode",validate="one_to_one")
    assert len(h5)==len(qc)==len(d)==summary.barcodes==u.tumor_n_nuclei
    assert d.barcode.tolist()==h5.barcode.tolist() and len(peaks)==summary.peaks
    assert int(d.usable_fragments.sum())==summary.standard_unique_usable
    assert int(d.duplicate_rows.sum()+d.usable_fragments.sum()+summary.matched_nonstandard)==summary.matched_records_all_contigs
    assert d.in_peak_unique_fragments.le(d.usable_fragments).all()
    assert d.peak_assignments.ge(d.in_peak_unique_fragments).all()
    assert int(d.peak_assignments.sum())==summary.peak_assignments
    has = d.usable_fragments.gt(0)
    d["FRiP"] = d.in_peak_unique_fragments/d.usable_fragments.where(has)
    d["TSS_enrichment"] = 2*d.tss_center/d.tss_flank.where(d.tss_flank.gt(0))
    d["nucleosome_signal"] = d.mono/d.nfr.where(d.nfr.gt(0))
    median_d = float(d.loc[has,"usable_fragments"].median()) if has.any() else None
    median_p = float(d.loc[has,"FRiP"].median()) if has.any() else None
    min_d,min_p = max(500,.1*median_d) if median_d is not None else 500,.5*median_p if median_p is not None else None
    deep = d.usable_fragments.ge(min_d)
    frip = d.FRiP.ge(min_p) if min_p is not None else d.FRiP.notna()
    d["ATAC_qc"] = has&deep&frip
    d["ATAC_qc_reason"] = np.select([~has,~deep&~frip,~deep,~frip],
           ["no_matched_standard_fragment","low_depth_and_FRiP","low_depth","low_FRiP"],default="PASS")
    d["author_per_cell_ATAC_QC"] = "not deposited as a per-nucleus QC table"
    # Sparse conversion keeps a single feature-by-nucleus matrix or at most one file-sized temporary.
    trip = np.memmap(folder/"fragment_triplets.bin",dtype="<u4",mode="r",shape=(int(summary.nnz),3)) if summary.nnz else np.empty((0,3),np.uint32)
    W = sparse.coo_matrix((trip[:,2].astype(np.int32),(trip[:,0],trip[:,1])),
                          shape=(len(peaks),len(d)),dtype=np.int32).tocsc()
    assert W.nnz==summary.nnz and np.array_equal(np.asarray(W.sum(axis=0,dtype=np.int64)).ravel(),d.peak_assignments)
    for name,data in (("i",W.indices),("p",W.indptr),("x",W.data)):
        assert np.max(data,initial=0)<=np.iinfo(np.int32).max
        data.astype("<i4",copy=False).tofile(folder/(name+".bin"))
    dims = [len(peaks),len(d),int(W.nnz)]
    (folder/"shape.txt").write_text(" ".join(map(str,dims))+"\n",encoding="ascii")
    p = folder/"blind_QC.csv.gz"
    d.to_csv(p,index=False,compression={"method":"gzip","mtime":0})
    audit = audit_prefix(raw,folder/"fragment_overlap_audit.tsv",peaks) if u.donor=="P001" else None
    if audit is not None:
        assert audit["verified_rows"]>0
        save(CHECK/"P001_independent_fragment_audit.json",audit|{"status":"PASS","raw_H5_axis_checked":True,
            "fragments_sha256":raw_receipt["sha256"],"audit_rows_sha256":sha(folder/"fragment_overlap_audit.tsv")})
    cols = ["usable_fragments","FRiP","TSS_enrichment","nucleosome_signal","native_H5_peak_cut_sites","chrM_fragments"]
    distribution = {}
    for k in cols:
        f = d.loc[has,k].dropna()
        distribution[k] = {"n":len(f),"median":float(f.median()) if len(f) else None,
                "q05":float(f.quantile(.05)) if len(f) else None,"q95":float(f.quantile(.95)) if len(f) else None}
    result = {"donor":u.donor,"status":"PASS","sources":sources,"source_fragments":loc(raw),
       "n_native_RNA":len(d),"n_with_fragment":int(has.sum()),"n_ATAC_QC":int(d.ATAC_qc.sum()),
       "native_H5_zero_peak_counts":int(d.native_H5_peak_cut_sites.eq(0).sum()),
       "raw_total_records":int(summary.total_records),"matched_any_contig_records":int(summary.matched_records_all_contigs),
       "unique_assigned_standard_fragments":int(summary.standard_unique_usable),
       "assigned_duplicate_rows_detected":int(d.duplicate_rows.sum()),"decoded_bytes":int(summary.decoded_bytes),
       "decoded_crc32":int(summary.decoded_crc32),"multipeak_fragments":int(d.multi_peak_fragments.sum()),
       "n_dim":dims,"minimum_depth":min_d,"minimum_FRiP":min_p,
       "old_H5_cut_sites_scope":"native per-cell Peaks cutsites, diagnostic only",
       "median_native_cut_sites":float(d.native_H5_peak_cut_sites.median()),
       "distribution":distribution,"qc_table":rel(p),"count_prefix":rel(prefix),
       "gzip_fully_decoded":True,"audited_raw_prefix":audit,
       "outputs":attestation([p,*[folder/n for n in ("i.bin","p.bin","x.bin","shape.txt","fragment_summary.tsv")]])}
    save(final,result)
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage",choices=("fixture","count","report"))
    ap.add_argument("--donor",action="append")
    a = ap.parse_args()
    frozen()
    assert EXE.exists() and EXE.stat().st_size>0
    if a.stage=="fixture":
        fixture()
        return
    atlas = load(CHECK/"peak_atlas.json")
    check_attestation(atlas["sources_and_outputs"])
    assert load(CHECK/"counter_fixture.json")["executable_sha256"]==sha(EXE)
    peaks = pd.read_csv(BED,sep="\t",names=["chrom","start0","end","peak_id"])
    identity = read(ASSIGNED).set_index("unit_id")
    if a.stage=="count":
        for u in ordered_roster().itertuples(index=False):
            if a.donor and u.donor not in a.donor:
                continue
            z = count_unit(u,peaks,identity.loc[u.tumor_unit])
            if z["status"]!="PASS":
                save(ATAC/u.donor/"count_receipt.json",z)
            print("FRAGMENT_COUNT",u.donor,z["status"],z.get("n_ATAC_QC"),z.get("reason",""),flush=True)
    if a.stage=="report" or not a.donor:
        rows,stats = [],[]
        for u in ordered_roster().itertuples(index=False):
            p = ATAC/u.donor/"count_receipt.json"
            rec = load(p) if p.exists() else {"donor":u.donor,"status":"HOLD","reason":"count_not_available"}
            rows.append({k:v for k,v in rec.items() if not isinstance(v,(dict,list))}|{"receipt":rel(p)})
            for label,modal in rec.get("distribution",{}).items():
                stats.append({"donor":u.donor,"metric":label,**modal})
        write(TABLE/"atac_fragment_qualification.csv",rows)
        write(TABLE/"atac_qc_distributions.csv",pd.DataFrame(stats,columns=["donor","metric","n","median","q05","q95"]))


if __name__=="__main__":
    main()
