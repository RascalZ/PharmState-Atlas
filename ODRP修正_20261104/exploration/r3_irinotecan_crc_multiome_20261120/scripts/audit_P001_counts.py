"""Independently rebuild complete counts of the first 12 chr1 peaks from the raw P001 file."""
from collections import Counter
import csv
import gzip

from common import *
from prepare_atac import ATAC,BED
from scipy.sparse import csc_matrix


def main():
    frozen()
    d = ATAC/"P001"
    r = load(d/"count_receipt.json")
    assert r["status"]=="PASS"
    spot = load(CHECK/"P001_independent_fragment_audit.json")
    assert spot["status"]=="PASS"
    raw = PROJECT/r["source_fragments"]
    assert sha(raw)==r["sources"]["gz_sha256"]
    peaks = pd.read_csv(BED,sep="\t",header=None,names=["chrom","start0","end","peak_id"])
    fixed = peaks[peaks.chrom.eq("chr1")].head(12)
    assert len(fixed)==12 and fixed.end.max()>fixed.start0.max()
    x0 = int(fixed.end.max())
    tags = (d/"barcodes.txt").read_text(encoding="ascii").splitlines()
    by_tag = {b:i for i,b in enumerate(tags)}
    selected = list(fixed[["start0","end","peak_id"]].itertuples(index=False,name=None))
    expected = {k:Counter() for _,_,k in selected}
    read_rows = set()
    nonassigned_n = 0
    first_after = None
    with gzip.open(raw,"rt",encoding="ascii",newline="") as stream:
        for i,row in enumerate(csv.reader(stream,delimiter="\t"),1):
            if not row or row[0].startswith("#"):
                continue
            if row[0]!="chr1":
                if i<5:
                    continue
                raise ValueError("the P001 first chromosome ends before the fixed overlap region")
            ch,a,b,tag,n = row
            a,b = int(a),int(b)
            if a>=x0:
                first_after = a
                break
            if tag not in by_tag:
                nonassigned_n += 1
                continue
            key = (a,b,tag)
            if key in read_rows:
                continue
            read_rows.add(key)
            for left,right,p in selected:
                if max(a,left)<min(b,right):
                    expected[p][by_tag[tag]] += 1
    assert first_after is not None
    arrays = {k:np.memmap(d/(k+".bin"),mode="r",dtype="<i4") for k in ("x","i","p")}
    shape = tuple(map(int,(d/"shape.txt").read_text().split()[:2]))
    X = csc_matrix((arrays["x"],arrays["i"],arrays["p"]),shape=shape,copy=False)
    row_ids = [p-1 for _,_,p in selected]
    actual = X[row_ids,:].tocsr()
    details = []
    for j,(a,b,p) in enumerate(selected):
        rr = actual.getrow(j)
        out = dict(zip(rr.indices.tolist(),rr.data.tolist()))
        assert out==dict(expected[p]),(p,len(out),len(expected[p]))
        details.append({"peak_id":p,"chrom":"chr1","start0":a,"end":b,"native_P001_H5_axis_n":len(tags),
                        "n_nuclei_nonzero":len(out),"sum_fragment_assignments":sum(out.values())})
    tab = CHECK/"P001_raw_peak_count_independent.csv"
    write(tab,details)
    evidence = {"status":"PASS","peaks_checked":len(details),"bounded_raw_rows":i,
                "distinct_assigned_fragments_read":len(read_rows),"other_barcodes_in_region":nonassigned_n,
                "last_complete_region_end":x0,"source_file_sha256":r["sources"]["gz_sha256"],
                "first_fragment_start_after_region":first_after,"checks":attestation([tab])}
    save(CHECK/"P001_raw_peak_count_independent.json",evidence)
    print("P001_INDEPENDENT_FULL_PEAK_ROWS",len(details),sum(d["sum_fragment_assignments"] for d in details))


if __name__=="__main__":
    main()
