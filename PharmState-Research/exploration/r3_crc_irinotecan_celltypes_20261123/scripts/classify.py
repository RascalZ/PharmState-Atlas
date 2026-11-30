"""Validate a single blind normal-PDO label transfer and enumerate all target nuclei."""
import sys
from collections import Counter
from scipy.optimize import minimize
from scipy.special import logsumexp
from common import *

sys.path.append(str(REPAIR/"expression/GSE217956/.validation_deps"))
import h5py

REF=IN/"reference"
FEATURES=REF/"fixed_features.csv"
TRUTH=REF/"qualified_control_cells.csv"
PANEL=REF/"extracted/control_panel.csv.gz"
CLASSES=("absorptive","goblet","stem","enteroendocrine","other")

def feature_ids(matrix, panel):
    f=matrix["features"]
    names=f["name"].asstr()[...]
    kinds=f["feature_type"].asstr()[...]
    indexes={g:[] for g in panel}
    for i in np.flatnonzero(kinds=="Gene Expression"):
        if names[i] in indexes:
            indexes[names[i]].append(i)
    return {g:ii[0] for g,ii in indexes.items() if len(ii)==1}

def target_axes(units, panel):
    available=set(panel)
    rows=[]
    for u in units.itertuples(index=False):
        with h5py.File(TASK/u.raw_path,"r") as h5:
            hits=feature_ids(h5["matrix"],panel)
        available.intersection_update(hits)
        rows.extend({"unit_id":u.unit_id,"gene":g,"unique_GEX_row":g in hits} for g in panel)
    write(TAB/"reference_target_feature_axes.csv",rows)
    return available

def training_features(counts, selected, donor, axes, rule):
    g=[g for g in counts.columns if g in axes]
    x=counts[g].to_numpy()[selected]
    enough=np.stack([(x[donor[selected]==d]>0).sum(axis=0)>=rule["count_detect_min_per_training_donor"]
                     for d in sorted(set(donor[selected]))])
    return [f for f,keep in zip(g,enough.sum(axis=0)>=rule["min_donors_detected"]) if keep]

def transform(x):
    totals=np.maximum(x.sum(axis=1,keepdims=True),1)
    return np.log1p(1000*x/totals)

def train(x, labels, donor, l2):
    # Equal class weight and equal donor weight within each class.
    n,k=len(labels),len(CLASSES)
    y=np.eye(k)[[CLASSES.index(c) for c in labels]]
    groups=Counter(zip(donor,labels))
    class_donors=Counter(c for d,c in groups)
    assert set(labels)==set(CLASSES)
    w=np.array([1/(k*class_donors[c]*groups[d,c]) for d,c in zip(donor,labels)])
    assert abs(w.sum()-1)<1e-12
    z=transform(x)
    center=w@z
    sd=np.sqrt(np.maximum(w@np.square(z-center),1e-6))
    design=np.column_stack([np.ones(n),(z-center)/sd])
    size=design.shape[1]

    def objective(v):
        coefficients=v.reshape(size,k)
        a=design@coefficients
        lp=a-logsumexp(a,axis=1,keepdims=True)
        loss=-np.sum(w*np.sum(y*lp,axis=1))+0.5*l2*np.square(coefficients[1:]).sum()
        grad=design.T@((np.exp(lp)-y)*w[:,None])
        grad[1:]+=l2*coefficients[1:]
        return loss,grad.ravel()

    fit=minimize(objective,np.zeros(size*k),jac=True,method="L-BFGS-B",
                 options={"ftol":1e-12,"gtol":1e-7,"maxiter":700})
    if not fit.success:
        raise RuntimeError("Reference fit failed: "+fit.message)
    return center,sd,fit.x.reshape(size,k),int(fit.nit)

def classify(x,fit,genes,assigned_classes,min_markers,rule):
    center,sd,beta,_=fit
    a=np.column_stack([np.ones(len(x)),(transform(x)-center)/sd])@beta
    pr=np.exp(a-logsumexp(a,axis=1,keepdims=True))
    assert np.allclose(pr.sum(axis=1),1) and np.isfinite(pr).all()
    best=np.argmax(pr,axis=1)
    winner=np.asarray(CLASSES)[best]
    chance=pr[np.arange(len(pr)),best]
    margin=chance-np.partition(pr,-2,axis=1)[:,-2]
    detected=(x>0).sum(axis=1)
    per_class_detect=np.column_stack([(x[:,assigned_classes.loc[genes].to_numpy()==k]>0).sum(axis=1) for k in CLASSES])
    own=per_class_detect[np.arange(len(pr)),best]
    eligible_marker_set=np.isin(winner,tuple(sorted(min_markers)))
    assert eligible_marker_set.tolist()==[c in min_markers for c in winner]
    annotation=np.select(
        [detected<rule["panel_any_detect_min"],winner=="other",~eligible_marker_set,
         own<rule["positive_winner_markers_min"],chance<rule["probability_min"],margin<rule["margin_min"]],
        ["low_panel_detection","nuisance_or_cycle_like","not_enough_markers_in_model",
         "low_winner_marker_detection","low_probability","ambiguous_margin"],default="assigned")
    r=pd.DataFrame({"winner":winner,"probability":chance,"margin":margin,"n_panel_detected":detected,
                    "n_winner_markers_detected":own,"transfer_status":annotation})
    for i,c in enumerate(CLASSES):
        r["prob_"+c]=pr[:,i]
    r["candidate_type"]=np.where(r.transfer_status.eq("assigned"),r.winner,"unknown")
    return r

def candidate_classes(genes, assigned_classes, how_many):
    counts=assigned_classes.loc[genes].value_counts().to_dict()
    return {c for c in CLASSES[:-1] if counts.get(c,0)>=how_many}

def cv_summary(s,qual):
    by=[]
    pooled=[]
    for k in CLASSES[:-1]:
        for d,r in s.groupby("ref_donor",sort=True):
            actual=r.truth.eq(k)
            pred=r.candidate_type.eq(k)
            tp=(pred&actual).sum()
            by.append({"lineage":k,"ref_donor":d,"n_reference":len(r),"n_truth":int(actual.sum()),
                "n_called":int(pred.sum()),"n_confirmed":int(tp),"precision":tp/pred.sum() if pred.any() else None,
                "recall":tp/actual.sum() if actual.any() else None})
        a=[r for r in by if r["lineage"]==k]
        tp=sum(r["n_confirmed"] for r in a)
        n=sum(r["n_truth"] for r in a)
        pred=sum(r["n_called"] for r in a)
        supported_truth=sum(r["n_truth"]>=qual["named_truth_cells_min_per_donor"] for r in a)
        supported_precision=sum(r["n_called"]>=qual["heldout_predicted_cells_min_per_donor"] and
                                r["precision"]>=qual["heldout_precision_min"] for r in a)
        precision=tp/pred if pred else None
        recall=tp/n if n else None
        failures=[]
        if supported_truth<qual["truth_supported_donors_min"]: failures.append("truth_donors")
        if supported_precision<qual["precision_supported_donors_min"]: failures.append("precision_donors")
        if precision is None or precision<qual["pooled_precision_min"]: failures.append("precision")
        if recall is None or recall<qual["pooled_recall_min"]: failures.append("recall")
        pooled.append({"lineage":k,"n_truth":n,"n_called":pred,"n_confirmed":tp,
            "precision":precision,"recall":recall,"donors_with_enough_truth":supported_truth,
            "donors_with_enough_precision":supported_precision,"valid":not failures,"hold_reason":"+".join(failures)})
    return pd.DataFrame(by),pd.DataFrame(pooled)

def target_panel(unit,genes):
    with h5py.File(TASK/unit.raw_path,"r") as h5:
        m=h5["matrix"]
        tags=m["barcodes"].asstr()[...].tolist()
        ids=feature_ids(m,genes)
        assert set(genes)==set(ids)
        gex_map=np.full(len(m["features/name"]),-1,dtype=np.int32)
        gex_map[[ids[g] for g in genes]]=np.arange(len(genes))
        ptr=m["indptr"][...].astype(np.int64)
        count=np.zeros((len(tags),len(genes)),dtype=np.int32)
        for begin in range(0,len(tags),256):
            stop=min(begin+256,len(tags))
            i,j=ptr[begin],ptr[stop]
            feat=gex_map[m["indices"][i:j]]
            active=feat>=0
            rows=np.repeat(np.arange(begin,stop),np.diff(ptr[begin:stop+1]))[active]
            vals=m["data"][i:j][active]
            assert np.equal(vals,np.floor(vals)).all() and (vals>=0).all()
            np.add.at(count,(rows,feat[active]),vals.astype(np.int32))
    return tags,count

def main():
    proto=load(TASK/"reference_protocol.json")
    verify(proto["frozen_inputs"])
    rules=proto["estimator"]
    feature_rules=proto["features"]
    scope=read(IN/"units.csv")
    features=read(FEATURES).set_index("gene",verify_integrity=True)["class"]
    control=read(TRUTH)
    x=read(PANEL).set_index("ref_cell",verify_integrity=True)
    assert x.index.tolist()==control.ref_cell.tolist()
    assert (x>=0).all().all() and np.equal(x.to_numpy(),np.floor(x.to_numpy())).all()
    donor=control.assignment.to_numpy()
    truth=control.truth.to_numpy()
    axes=target_axes(scope[scope.tissue.eq("normal")],features.index)
    preds=[]
    folds=[]
    for d in sorted(set(donor)):
        test=donor==d
        train_set=~test
        genes=training_features(x,train_set,donor,axes,feature_rules)
        marks=candidate_classes(genes,features,feature_rules["min_eligible_markers_per_named_lineage"])
        fit=train(x.loc[train_set,genes].to_numpy(),truth[train_set],donor[train_set],rules["ridge"])
        r=classify(x.loc[test,genes].to_numpy(),fit,genes,features,marks,rules)
        preds.append(r.assign(ref_cell=control.ref_cell[test].to_numpy(),ref_donor=d,truth=truth[test]))
        folds.append({"held_out":d,"training_donors":sorted(set(donor[train_set])),
                      "n_train":int(train_set.sum()),"n_test":int(test.sum()),"features":genes,
                      "eligible_marker_sets":sorted(marks),"iterations":fit[3]})
    cv=pd.concat(preds,ignore_index=True)
    assert len(cv)==len(control) and not cv.ref_cell.duplicated().any()
    by,val=cv_summary(cv,rules["holdout"])
    save(CHECK/"normal_reference_cv_folds.json",folds)
    write(TAB/"normal_reference_cv_predictions.csv.gz",cv,True)
    write(TAB/"normal_reference_cv_by_donor.csv",by)
    write(TAB/"normal_reference_cv.csv",val)
    cm=cv.groupby(["ref_donor","truth","candidate_type"],sort=True).size().rename("n").reset_index()
    write(TAB/"normal_reference_cv_confusion.csv",cm)
    genes=training_features(x,np.ones(len(x),dtype=bool),donor,axes,feature_rules)
    marks=candidate_classes(genes,features,feature_rules["min_eligible_markers_per_named_lineage"])
    accepted=set(val.loc[val.valid,"lineage"])&marks
    f=train(x[genes].to_numpy(),truth,donor,rules["ridge"])
    write(TAB/"normal_reference_final_features.csv",pd.DataFrame({"gene":genes,"lineage":features.loc[genes].tolist()}))
    params={"trained_before_reading_any_target_outcome":True,"date_and_time_beijing":now(),
            "genes":genes,"classes":CLASSES,"centering":f[0].tolist(),"scales":f[1].tolist(),
            "coefficients":f[2].tolist(),"iterations":f[3],"accepted_lineages":sorted(accepted)}
    save(CHECK/"normal_reference_final_model.json",params)
    rows=[]
    for u in scope.itertuples(index=False):
        d=read(TASK/u.case_path,usecols=["cell_id"])
        tags=d.cell_id.str.rsplit("::",n=1).str[-1]
        assert not tags.duplicated().any() and d.cell_id.eq(u.namespace+"::"+tags).all()
        if u.tissue=="normal":
            native_tag,counts=target_panel(u,genes)
            assert native_tag==tags.tolist()
            r=classify(counts,f,genes,features,marks,rules)
            did_pass=r.candidate_type.isin(accepted)
            unsupported=r.transfer_status.eq("assigned")&~did_pass
            r.loc[unsupported,"transfer_status"]="held_reference_validation"
            r["lineage"]=r.candidate_type.where(did_pass,"unknown")
            r["label_source"]=np.where(did_pass,"capeling_reference_inferred_exploratory","reference_unresolved")
        else:
            r=pd.DataFrame({"lineage":"unknown","label_source":"no_tumor_truth",
                            "transfer_status":"no_source_appropriate_tumor_reference"},index=range(len(d)))
        r["author_match_status"]="no_public_keyed_author_labels"
        rows.append(r.assign(cell_id=d.cell_id.to_numpy(),native_barcode=tags.to_numpy(),
                    row_index=np.arange(1,len(d)+1),unit_id=u.unit_id,donor=u.donor,
                    tissue=u.tissue,gsm=u.gsm,library=u.library))
    out=pd.concat(rows,ignore_index=True)
    assert len(out)==83152 and not out.cell_id.duplicated().any() and len(out.groupby(["unit_id","native_barcode"]))==len(out)
    assert not out.loc[out.tissue.eq("tumor"),"lineage"].ne("unknown").any()
    write(SUPPORT/"nucleus_labels.csv.gz",out,True)
    s=out.groupby(["unit_id","donor","tissue","lineage","transfer_status"]).size().rename("n_nuclei").reset_index()
    write(TAB/"label_resolution_all_nuclei.csv",s)
    record("reference_validation","complete",{"n_held_out_reference_cells":len(cv),"n_donors":3,
           "observed_validated_lineages":sorted(accepted),
           "target_strong_calls":int(out.lineage.ne("unknown").sum()),"tumor_HOLD":True},
           ("statistical-analysis","database-lookup"))
    print("REFERENCE_CV",val.to_dict("records"),flush=True)
    print("TARGET_LABELS",out.groupby(["tissue","lineage"]).size().to_dict(),flush=True)

if __name__=="__main__":
    main()
