"""Measure QC losses and cut-site/fragment correspondence without using S/R labels."""
from scipy.sparse import csc_matrix
from scipy.stats import spearmanr

from common import *
from prepare_atac import ATAC,CONS

OUTPUT = TABLE/"atac_count_unit_diagnostics.csv"


def unit(d,motif):
    path = d/"count_receipt.json"
    q = load(path) if path.exists() else {}
    out = {"donor":d.name,"count_status":q.get("status","HOLD"),
           "n_native":q.get("n_native_RNA"),"n_QC":q.get("n_ATAC_QC"),
           "n_match":q.get("n_with_fragment"),"median_cuts_native_peak_H5":None,
           "median_unique_fragments_before_QC":None,"median_FRiP_before_QC":None,
           "median_TSS_enrichment_before_QC":None,"median_nucleosome_signal_before_QC":None,
           "H5_vs_fragment_depth_Spearman_same_barcodes":None,"n_H5_positive_but_no_fragment":None,
           "n_fragment_positive_but_no_H5_cuts":None,"n_motif_peak_assignments_before_QC":None,
           "fraction_motif_assignments_excluded_all_QC":None,
           "fraction_motif_assignments_lost_depth_fail":None,"fraction_motif_assignments_lost_FRiP_only":None,
           "fraction_motif_assignments_lowest_decile_retained_depth":None}
    if q.get("status")!="PASS":
        return out
    a = read(d/"blind_QC.csv.gz")
    positive = a.usable_fragments.gt(0)
    native = a.native_H5_peak_cut_sites
    m = a[positive]
    out |= {"median_cuts_native_peak_H5":float(native.median()),
            "median_unique_fragments_before_QC":float(m.usable_fragments.median()),
            "median_FRiP_before_QC":float(m.FRiP.median()),
            "median_TSS_enrichment_before_QC":float(m.TSS_enrichment.median()),
            "median_nucleosome_signal_before_QC":float(m.nucleosome_signal.median()),
            "H5_vs_fragment_depth_Spearman_same_barcodes":float(
                spearmanr(m.usable_fragments,m.native_H5_peak_cut_sites).statistic) if len(m)>1 else None,
            "n_H5_positive_but_no_fragment":int((~positive&native.gt(0)).sum()),
            "n_fragment_positive_but_no_H5_cuts":int((positive&native.eq(0)).sum())}
    if motif is None:
        return out
    size = tuple(map(int,(d/"shape.txt").read_text(encoding="ascii").split()))
    assert size[:2]==(len(motif),len(a))
    data = [np.memmap(d/(f+".bin"),mode="r",dtype="<i4") for f in ("x","i","p")]
    X = csc_matrix(tuple(data),shape=size[:2],copy=False)
    x = np.asarray(X[motif,:].sum(axis=0,dtype=np.int64)).ravel()
    total = int(x.sum())
    out["n_motif_peak_assignments_before_QC"] = total
    if total:
        qc_pass = a.ATAC_qc.to_numpy()
        depth_fail = ~qc_pass & (a.usable_fragments.lt(q["minimum_depth"]).to_numpy())
        frip_only = ~qc_pass & a.ATAC_qc_reason.eq("low_FRiP").to_numpy()
        out |= {"fraction_motif_assignments_excluded_all_QC":float(x[~qc_pass].sum()/total),
                "fraction_motif_assignments_lost_depth_fail":float(x[depth_fail].sum()/total),
                "fraction_motif_assignments_lost_FRiP_only":float(x[frip_only].sum()/total)}
        if np.any(qc_pass) and x[qc_pass].sum()>0:
            low = np.quantile(a.usable_fragments.to_numpy()[qc_pass],.10)
            out["fraction_motif_assignments_lowest_decile_retained_depth"] = float(
                x[qc_pass & a.usable_fragments.le(low).to_numpy()].sum()/x[qc_pass].sum())
    return out


def main():
    frozen()
    path = CONS/"motif_atlas.csv.gz"
    data = read(path,usecols=["motif_hit"]) if path.exists() else None
    x = data.motif_hit.to_numpy(dtype=bool) if data is not None else None
    rows = [unit(ATAC/d,x) for d in ordered_roster().donor]
    write(OUTPUT,rows)
    print("ATAC_COUNT_DIAGNOSTICS",sum(r["count_status"]=="PASS" for r in rows),flush=True)


if __name__=="__main__":
    main()
