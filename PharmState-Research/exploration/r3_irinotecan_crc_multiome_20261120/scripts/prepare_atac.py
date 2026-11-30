"""Prepare the label-blind common atlas, native cut-site diagnostics and motif sequence."""
import argparse
from collections import defaultdict
import gzip
import hashlib
import mmap
import re
import struct
import subprocess

from common import *
from qualify_crc import h5py

CONS = INPUT/"consensus"
ATAC = INPUT/"atac"
CHR = tuple(f"chr{k}" for k in (*range(1,23),"X","Y","M"))
BED = CONS/"combined_peaks.bed"
TSS = CONS/"tss_windows.tsv"
FA = CONS/"peaks.fa"


def chromosomes():
    okay,reason = assess_download("hg38.chrom.sizes")
    if not okay:
        raise RuntimeError(reason)
    sizes = dict(tuple(l.strip().split()) for l in (PUBLIC/"hg38.chrom.sizes").read_text(encoding="ascii").splitlines())
    return {k:int(sizes[k]) for k in CHR}


def reduce_bed(ranges):
    result = []
    for a,b in sorted(ranges):
        if not result or a>result[-1][1]:
            result.append([a,b])
        else:
            result[-1][1] = max(result[-1][1],b)
    return result


def h5_axis(u,sizes):
    p = PROJECT/u.tumor_h5_source
    assert sha(p)==u.tumor_h5_sha256
    with h5py.File(p,"r") as file:
        g = file["matrix"]
        f = g["features"]
        n,ncol = g["shape"][...].tolist()
        kind = f["feature_type"].asstr()[...]
        ix = kind=="Peaks"
        peak = f["id"].asstr()[...][ix]
        assert len(peak)==u.tumor_native_peaks and len(set(peak))==len(peak)
        assert (f["genome"].asstr()[...][ix]=="hg38").all()
        assert np.array_equal(f["name"].asstr()[...][ix],peak)
        tags = g["barcodes"].asstr()[...].tolist()
        assert len(tags)==len(set(tags))==u.tumor_n_nuclei==ncol and n==len(kind)
        ptr,indices,val = [g[k][...] for k in ("indptr","indices","data")]
        assert len(ptr)==len(tags)+1 and (np.diff(ptr)>0).all()
        is_peak = ix[indices]
        val[~is_peak] = 0
        assert np.isfinite(val).all() and (val>=0).all() and np.equal(val,np.floor(val)).all()
        cuts = np.add.reduceat(val,ptr[:-1],dtype=np.int64)
        assert (cuts>=0).all()
    case = PROJECT/u.tumor_case
    assert sha(case)==u.tumor_case_sha256
    cells = read(case,usecols=["cell_id","n_counts"])
    namespaced = [u.tumor_GEX_gsm+"::"+u.tumor_GEX_library+"::"+z for z in tags]
    assert cells.cell_id.tolist()==namespaced
    found = defaultdict(set)
    excluded = 0
    for k in peak:
        ch,start,end = re.fullmatch(r"([^:]+):(\d+)-(\d+)",k).groups()
        start,end = int(start),int(end)
        assert end>start>=0
        if ch not in sizes:
            excluded += 1
            continue
        assert end<=sizes[ch]
        found[ch].add((start,end))
    folder = ATAC/u.donor
    folder.mkdir(parents=True,exist_ok=True)
    (folder/"barcodes.txt").write_text("\n".join(tags)+"\n",encoding="ascii",newline="\n")
    pd.DataFrame({"barcode":tags,"cell_id":namespaced,"n_counts_RNA":cells.n_counts,
                  "native_H5_peak_cut_sites":cuts}).to_csv(folder/"native_axis.csv.gz",index=False,
                                                          compression={"method":"gzip","mtime":0})
    import hashlib
    h = hashlib.sha256("\n".join(peak).encode("ascii")).hexdigest()
    return found,{"donor":u.donor,"registered_RNA_nuclei":len(tags),"native_H5_peak_features":len(peak),
                  "nonstandard":excluded,"peak_axis_sha256":h,"native_H5_aggregate_cut_sites":int(cuts.sum()),
                  "cells_no_peak_cut_sites":int((cuts==0).sum()),"native_H5_path":loc(p),
                  "H5_sha256":u.tumor_h5_sha256,"barcodes_sha256":sha(folder/"barcodes.txt")}


def tss_windows(sizes):
    p = PUBLIC/"gencode.v44.annotation.gtf.gz"
    good,reason = assess_download(p.name)
    events = defaultdict(lambda:defaultdict(int))
    tss = set()
    if good:
        with gzip.open(p,"rt",encoding="utf-8") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                ch,_,kind,a,b,_,strand,_,attrs = line.rstrip().split("\t")
                if ch in sizes and kind=="gene" and 'gene_type "protein_coding"' in attrs:
                    assert strand in ("+","-")
                    tss.add((ch,int(a)-1 if strand=="+" else int(b)-1))
        for ch,pos in tss:
            for typ,a,b in (("C",pos-50,pos+50),("F",pos-1000,pos-900),("F",pos+900,pos+1000)):
                a,b = max(0,a),min(sizes[ch],b)
                if b>a:
                    events[ch,typ][a]+=1
                    events[ch,typ][b]-=1
    with TSS.open("w",encoding="ascii",newline="\n") as f:
        for chrom in CHR:
            for typ in ("C","F"):
                points = events[chrom,typ]
                active = 0
                start = 0
                for end in sorted(points):
                    if active and end>start:
                        f.write(f"{chrom}\t{start}\t{end}\t{typ}\t{active}\n")
                    active += points[end]
                    start = end
                assert active==0
    save(CHECK/"tss_provenance.json",{"status":"PASS" if good and tss else "MISSING","reason":reason,
        "source":loc(p),"reference":load(download_receipt(p.name)) if good else None,"distinct_gene_TSS":len(tss),
        "center_window_bp":100,"two_flanks_total_bp":200,"definition":"mean adjusted-fragment ends per base near TSS / flanks"})


def atlas():
    sizes = chromosomes()
    assert assess_download("blacklist_hg38_unified.rda")[0]
    subprocess.run([str(R),"--vanilla","scripts/blacklist.R"],cwd=TASK,check=True)
    blacklist = pd.read_csv(CONS/"blacklist_hg38.bed",sep="\t",names=["chrom","start","end"])
    result = defaultdict(set)
    receipts = []
    for u in ordered_roster().itertuples(index=False):
        ranges,record = h5_axis(u,sizes)
        receipts.append(record)
        for chrom,regs in ranges.items():
            result[chrom].update(regs)
        print("NATIVE_PEAK_AXIS",u.donor,record["native_H5_peak_features"],flush=True)
    ids = 0
    audit = []
    output = []
    for ch in CHR:
        values = reduce_bed(result[ch])
        allowed = [(a,b) for a,b in values if 20<b-a<10000]
        block = iter(reduce_bed(blacklist[blacklist.chrom.eq(ch)][["start","end"]].itertuples(index=False,name=None)))
        current = next(block,None)
        begin = len(output)
        for a,b in allowed:
            while current and current[1]<=a:
                current = next(block,None)
            if current is not None and current[0]<b:
                continue
            ids += 1
            output.append((ch,a,b,ids))
        audit.append({"chrom":ch,"n_distinct_native":len(result[ch]),"n_merged":len(values),
                      "n_width_qualified":len(allowed),"n_after_blacklist":len(output)-begin})
    for ch,a,b,k in output:
        assert 20<b-a<10000 and 0<=a<b<=sizes[ch]
    with BED.open("w",encoding="ascii",newline="\n") as f:
        for ch,a,b,k in output:
            f.write(f"{ch}\t{a}\t{b}\t{k}\n")
    write(TABLE/"native_peak_axes.csv",receipts)
    write(TABLE/"consensus_peak_QC.csv",audit)
    tss_windows(sizes)
    assets = [BED,TSS,CONS/"blacklist_hg38.bed",TABLE/"native_peak_axes.csv",
              TABLE/"consensus_peak_QC.csv",PUBLIC/"hg38.chrom.sizes",
              PUBLIC/"blacklist_hg38_unified.rda",*(ATAC/u/"barcodes.txt" for u in ordered_roster().donor)]
    save(CHECK/"peak_atlas.json",{"status":"PASS","time_beijing":now(),"n_consensus_peaks":len(output),
        "boundary":"0-based half-open; rectified at R intake via GRanges(start0+1,end)",
        "scope":"all nine registered tumor peak axes without inspecting S/R labels",
        "sources_and_outputs":attestation(assets)})
    event("consensus_ATAC","complete",f"{len(output)} hg38 peaks after the width and unified hg38 blacklist filters")
    print("CONSENSUS_PEAKS",len(output),flush=True)


class TwoBit:
    """Decode UCSC 2bit sequence exactly, preserving genomic N blocks."""
    expansion = np.asarray([[b[col>>sh&3] for sh in (6,4,2,0)] for col in range(256)
                            for b in [b"TCAG"]],dtype=np.uint8)

    def __init__(self,stream):
        self.data = stream
        sig = stream[0:4]
        self.order = "<" if sig==b"C'A\x1a" else ">"
        magic,version,n,reserved = struct.unpack_from(self.order+"IIII",stream,0)
        assert magic==0x1a412743 and version==reserved==0
        self.index = {}
        p = 16
        for _ in range(n):
            length = stream[p]
            name = stream[p+1:p+1+length].decode("ascii")
            self.index[name] = struct.unpack_from(self.order+"I",stream,p+1+length)[0]
            p += 5+length
        assert len(self.index)==n

    def read_chrom(self,name):
        p = self.index[name]
        length,ns = struct.unpack_from(self.order+"II",self.data,p)
        p += 8
        starts = struct.unpack_from(self.order+f"{ns}I",self.data,p)
        widths = struct.unpack_from(self.order+f"{ns}I",self.data,p+4*ns)
        p += 8*ns
        masked, = struct.unpack_from(self.order+"I",self.data,p)
        p += 4+8*masked
        reserved, = struct.unpack_from(self.order+"I",self.data,p)
        assert reserved==0
        p += 4
        packed = np.frombuffer(self.data,dtype=np.uint8,count=(length+3)//4,offset=p)
        bases = self.expansion[packed].ravel()[:length]
        del packed
        for a,w in zip(starts,widths):
            bases[a:a+w] = ord("N")
        return bases


def reference():
    sizes = chromosomes()
    good,why = assess_download("hg38.2bit")
    if not good:
        raise RuntimeError(why)
    digest = PUBLIC/"UCSC_hg38_md5sum.txt"
    if not digest.is_file():
        raise RuntimeError("retrieve the official UCSC hg38 md5sum.txt")
    matches = [a for a,b in (line.split() for line in digest.read_text(encoding="ascii").splitlines() if line.strip())
               if b.lstrip("*")=="hg38.2bit"]
    with (PUBLIC/"hg38.2bit").open("rb") as source:
        verified_md5 = hashlib.file_digest(source,"md5").hexdigest()
    assert matches==[verified_md5]
    rr = load(CHECK/"peak_atlas.json")
    check_attestation(rr["sources_and_outputs"])
    peaks = pd.read_csv(BED,sep="\t",names=["chrom","start","end","id"])
    out = []
    counts = np.zeros(4,dtype=np.int64)
    with (PUBLIC/"hg38.2bit").open("rb") as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as ref:
        genome = TwoBit(ref)
        with FA.open("wb") as dest:
            for ch,z in peaks.groupby("chrom",sort=False):
                bases = genome.read_chrom(ch)
                assert len(bases)==sizes[ch]
                for r in z.itertuples(index=False):
                    piece = bases[r.start:r.end]
                    bc = np.array([(piece==a).sum() for a in b"ACGT"])
                    known = int(bc.sum())
                    assert ((piece==ord("N")).sum()+known)==r.end-r.start
                    counts += bc
                    out.append({"peak_id":r.id,"chrom":ch,"start0":r.start,"end":r.end,"ACGT":known,
                                "ambiguous":int(len(piece)-known),"GC":float((bc[1]+bc[2])/known) if known else np.nan})
                    dest.write(f">{r.id}\n".encode("ascii")+piece.tobytes()+b"\n")
                del bases
    write(CONS/"peak_sequence_QC.csv",out)
    assert len(out)==rr["n_consensus_peaks"]
    bg = {b:float(n/counts.sum()) for b,n in zip("ACGT",counts)}
    assert abs(sum(bg.values())-1.0)<1e-12
    save(CONS/"sequence_base_frequencies.json",bg)
    save(CHECK/"sequence_reference.json",{"status":"PASS","time_beijing":now(),
        "standard_chromosome_length_check":True,"total_acgt_bases":int(counts.sum()),
        "bg":bg,"UCSC_verified_md5":verified_md5,"sources_and_outputs":attestation([PUBLIC/"hg38.2bit",digest,FA,CONS/"peak_sequence_QC.csv",
                                                  CONS/"sequence_base_frequencies.json"])})
    print("SEQUENCE_REFERENCE",len(out),bg,flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage",choices=("atlas","sequence"))
    a = ap.parse_args()
    frozen()
    CONS.mkdir(exist_ok=True,parents=True)
    if a.stage=="atlas":
        atlas()
    else:
        reference()


if __name__=="__main__":
    main()
