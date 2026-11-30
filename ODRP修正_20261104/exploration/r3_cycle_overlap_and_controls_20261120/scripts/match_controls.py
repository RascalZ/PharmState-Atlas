"""Construct the fixed CRC reference sets from native RNA profiles alone."""
from common import *
from qualify_crc import read_counts

PROFILE = INPUT/"crc_native_gene_profiles.csv.gz"
POOL = INPUT/"crc_background_pool.csv"
GROUPS = INPUT/"matched_gene_sets.json"
RECEIPT = CHECK/"matched_generation.json"


def crc_units():
    x = read(CRC_QUAL).sort_values("candidate")
    assert len(x)==9 and x.eligibility.eq("PASS").all() and x.donor_id.is_unique
    assert x.nuclei_positive_RNA.sum()==48827 and x.nuclei_zero_RNA.eq(0).all()
    return x


def read_native(u):
    path = PROJECT/u.matrix_source
    assert sha(path)==u.matrix_sha256 and path.stat().st_size==u.matrix_bytes
    x,genes,tags,counts,ids,_ = read_counts(path)
    assert x.shape==(u.RNA_features,u.nuclei_positive_RNA)
    assert int(counts.sum())==u.total_GEX_UMI and (counts>0).all()
    return x,genes,tags,counts,ids


def normalize(x,counts):
    x.data *= np.repeat(10000/counts,np.diff(x.indptr))
    np.log1p(x.data,out=x.data)
    return x


def make_profiles(full,target):
    donors = crc_units()
    profiles,coverage = [],[]
    supplies = []
    r4 = load(BASE/"inputs/colow_programs.json")
    for u in donors.itertuples(index=False):
        x,genes,_,totals,ids = read_native(u)
        present = set(genes)
        assert set(full)<=present and set(target)<=present
        num = len(totals)
        detected = np.bincount(x.indices,minlength=len(genes))/num
        z = normalize(x,totals)
        mean = np.bincount(z.indices,weights=z.data,minlength=len(genes))/num
        f = pd.DataFrame({"gene":genes,"stable_id":ids,f"expression__{u.unit_id}":mean,
                          f"detection__{u.unit_id}":detected})
        f = f[~f.gene.str.startswith("__AMBIGUOUS_NATIVE_")].set_index(["gene","stable_id"],verify_integrity=True)
        profiles.append(f)
        for name,key in (("EMT","EMT_program"),("hypoxia","hypoxia_program"),("apoptosis","apoptosis_program")):
            gs = set(r4[key])
            coverage.append({"dataset_id":CRC,"unit_id":u.unit_id,"donor_id":u.donor_id,"program":name,
                             "required":len(gs),"matched":len(gs&present),"missing":"|".join(sorted(gs-present)),
                             "GPX1_stable_id_present":any(i.split(".")[0]=="ENSG00000233276" for i in ids)})
        supplies.append({"dataset_id":CRC,"unit_id":u.unit_id,"n_nuclei":num,"n_GEX":len(genes),
                         "matrix_source":u.matrix_source,"matrix_sha256":u.matrix_sha256})
        print("NATIVE_PROFILE",u.unit_id,num,len(genes),flush=True)
        del x,z
    p = pd.concat(profiles,axis=1,join="inner").sort_index().reset_index()
    assert p.gene.is_unique
    coverage = pd.DataFrame(coverage)
    assert (coverage.groupby("program").matched.nunique()==1).all()
    assert coverage[coverage.program.eq("apoptosis")].missing.eq("GPX1").all()
    assert not coverage.GPX1_stable_id_present.any()
    write(TABLE/"crc_fixed_r4_gene_coverage.csv",coverage)
    write(CHECK/"crc_native_profile_sources.csv",supplies)
    return p,donors.unit_id.tolist()


def nearest_orders(names,features,det_by_donor,targets,candidate_pool,any_detect,cfg):
    sigma = np.std(features,axis=0,ddof=1)
    assert np.isfinite(sigma).all() and (sigma>0).all()
    values = np.column_stack([features/sigma,det_by_donor/.08/np.sqrt(det_by_donor.shape[1])])
    eligible = np.flatnonzero(candidate_pool)
    neighbors = cfg["neighbors"]
    orders = []
    for g in targets:
        select = eligible[any_detect[eligible]==any_detect[g]]
        if not len(select):
            raise ValueError(f"No eligible detected-status peer for target {names[g]}")
        dist = np.sum((values[select]-values[g])**2,axis=1)
        order = np.lexsort((select,dist))
        # With 164 slots, at most 163 earlier assignments can have used closer genes.
        orders.append(select[order[:len(targets)+neighbors]])
    return orders,sigma


def draw_controls(profiles,donors,target,cfg):
    names = profiles.gene.to_numpy()
    lookup = {g:i for i,g in enumerate(names)}
    targets = np.array([lookup[g] for g in target])
    expr = profiles[[f"expression__{x}" for x in donors]].to_numpy()
    det = profiles[[f"detection__{x}" for x in donors]].to_numpy()
    values = np.column_stack((expr.mean(axis=1),det.mean(axis=1)))
    good = profiles.candidate_pool.to_numpy()
    groups,quality,members,attempts = [],[],[],[]
    seen = set()
    rng = np.random.Generator(np.random.PCG64(cfg["seed"]))
    n = len(targets)
    try:
        orders,sd = nearest_orders(names,values,det,targets,good,profiles.cohort_detected.to_numpy(),cfg)
    except ValueError as exc:
        return groups,quality,members,[{"attempt":0,"result":"HOLD","reason":str(exc)}]
    reference = values[targets].mean(axis=0)
    det_reference = det[targets].mean(axis=0)
    quantiles = (.10,.50,.90)
    ref_q = np.quantile(values[targets],quantiles,axis=0)
    for attempt in range(1,cfg["max_attempts"]+1):
        chosen = np.empty(n,dtype=int)
        used = set()
        for j in rng.permutation(n):
            choices = [g for g in orders[j] if g not in used][:cfg["neighbors"]]
            if not choices:
                break
            g = int(rng.choice(choices))
            chosen[j] = g
            used.add(g)
        trace = {"attempt":attempt,"result":"REJECT","reason":""}
        if len(used)!=n:
            attempts.append(trace|{"reason":"assignment_capacity"})
            continue
        key = tuple(sorted(used))
        if key in seen:
            attempts.append(trace|{"reason":"duplicate_gene_group"})
            continue
        diff = values[chosen].mean(axis=0)-reference
        smd = diff/sd
        don = det[chosen].mean(axis=0)-det_reference
        trace |= {"max_abs_SMD":max(abs(smd)),"max_abs_donor_detection_gap":max(abs(don))}
        if (trace["max_abs_SMD"]>cfg["group_qc"]["abs_smd_max"] or
                trace["max_abs_donor_detection_gap"]>cfg["group_qc"]["abs_donor_detection_gap_max"]):
            attempts.append(trace|{"reason":"profile_balance"})
            continue
        seen.add(key)
        gid = f"BG{len(groups)+1:03d}"
        repl = names[chosen].tolist()
        groups.append({"draw_id":gid,"genes":repl})
        attempts.append(trace|{"result":"PASS","draw_id":gid})
        qdiff = np.quantile(values[chosen],quantiles,axis=0)-ref_q
        for j,k in enumerate(("expression","detection")):
            quality.append({"draw_id":gid,"attempt":attempt,"scope":"cohort_feature","feature":k,
                            "difference":diff[j],"smd":smd[j],"q10_difference":qdiff[0,j],
                            "q50_difference":qdiff[1,j],"q90_difference":qdiff[2,j]})
        for unit,delta in zip(donors,don):
            quality.append({"draw_id":gid,"attempt":attempt,"scope":"donor_detection","feature":unit,
                            "difference":delta,"smd":None})
        members.extend({"draw_id":gid,"position":i,"target_gene":t,"reference_gene":g}
                       for i,(t,g) in enumerate(zip(target,repl),1))
        if len(groups)==cfg["planned_groups"]:
            break
    return groups,quality,members,attempts


def overall_quality(q,cfg):
    ans = []
    for (scope,feature),g in q.groupby(["scope","feature"],sort=False):
        typ = "smd" if scope=="cohort_feature" else "difference"
        values = g[typ].abs()
        key = "smd" if scope=="cohort_feature" else "donor_gap"
        mid,hi = [cfg["collection_qc"][f"abs_{key}_{kind}_max"] for kind in ("median","p95")]
        m,p = values.median(),values.quantile(.95)
        ans.append({"scope":scope,"feature":feature,"n":len(g),"median_abs":float(m),"p95_abs":float(p),
                    "max_abs":float(values.max()),"median_limit":mid,"p95_limit":hi,"passed":bool(m<=mid and p<=hi)})
    return ans


def main():
    cfg = frozen()["background"]
    assert (TABLE/"unit_model_pairs.csv").exists(), "Complete the first-stage historical fits"
    event("crc_profiles","start","Generate matches blinded to labels and outcomes, from nine native RNA count sources",("statistical-analysis",))
    full,target,_,union,_ = gene_sets()
    profile,donors = make_profiles(full,target)
    d = profile[[f"detection__{u}" for u in donors]]
    profile["cohort_detected"] = d.gt(0).any(axis=1)
    profile["excluded_cycle_312"] = profile.gene.isin(full)
    profile["excluded_any_signature"] = profile.gene.isin(union)
    profile["candidate_pool"] = ~(profile.excluded_cycle_312|profile.excluded_any_signature)
    profile["mean_expression_equal_donor"] = profile[[f"expression__{u}" for u in donors]].mean(axis=1)
    profile["mean_detection_equal_donor"] = d.mean(axis=1)
    write(POOL,profile[["gene","stable_id","cohort_detected","excluded_cycle_312","excluded_any_signature","candidate_pool"]])
    profile.to_csv(PROFILE,index=False,compression={"method":"gzip","mtime":0})
    draws,quality,members,attempts = draw_controls(profile,donors,target,cfg)
    save(GROUPS,draws)
    q = pd.DataFrame(quality,columns=["draw_id","attempt","scope","feature","difference","smd",
                                      "q10_difference","q50_difference","q90_difference"])
    overall = overall_quality(q,cfg)
    valid = len(draws)==cfg["planned_groups"] and len(overall)==11 and all(x["passed"] for x in overall)
    status = "PASS" if valid else "HOLD_MATCH_QUALITY_OR_CAPACITY"
    write(TABLE/"background_matching_quality.csv",q)
    write(TABLE/"background_quality_summary.csv",pd.DataFrame(overall,
          columns=["scope","feature","n","median_abs","p95_abs","max_abs","median_limit","p95_limit","passed"]))
    write(TABLE/"background_matching_attempts.csv",attempts)
    write(TABLE/"background_gene_members.csv",pd.DataFrame(members,
          columns=["draw_id","position","target_gene","reference_gene"]))
    save(RECEIPT,{"status":status,"created_beijing":now(),"no_SR_or_model_effect_used":True,
        "protocol_sha256":sha(PROTOCOL),"sets_sha256":sha(GROUPS),"pool_sha256":sha(POOL),
        "profiles_sha256":sha(PROFILE),"requested":cfg["planned_groups"],"accepted":len(draws),
        "attempts":len(attempts),"candidate_pool_n":int(profile.candidate_pool.sum()),
        "targets_detected_in_any_donor":int(profile[profile.gene.isin(target)].cohort_detected.sum()),
        "n_donors":len(donors),"set_size":len(target),"qc":overall})
    event("crc_matching","complete" if valid else "HOLD",f"{status}, {len(draws)}/{cfg['planned_groups']} groups")
    print("MATCHED_BACKGROUND",status,len(draws),"groups after",len(attempts),"proposals",flush=True)


if __name__=="__main__":
    main()
