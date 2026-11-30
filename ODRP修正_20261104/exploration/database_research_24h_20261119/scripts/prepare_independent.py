from scoring import *
import gzip
import tarfile
from collections import Counter
from scipy.io import mmread

design=jread(TASK/"independent_branch_freeze.json")
ds=design["accession"]
root=TASK/"inputs"/"independent_214295"
root.mkdir(exist_ok=True)
src=PROJECT/design["source_archive"]
metadata=IND/"metadata"/(ds+"_records.json")
study=jread(metadata)
auth={r["id"]:r for r in study if r["entity"]=="^SAMPLE"}
sources=Sources()
for path,role in [(src,"local author GEO counts tar"),
                  (metadata,"GEO SOFT records, author study and sample pairs"),
                  (TASK/"independent_branch_freeze.json","pre-outcome accession and endpoints"),
                  (OLD_FORMULA,"original unmodified Python scoring and labels"),
                  (LIVE_SCORE,"original official UCell R adapter"),(AUTHOR_SCORE,"original author BCS fixture"),
                  (STATE_ASSETS,"fixed consensus state programs"),(SCORE_ASSETS,"fixed signature definitions"),
                  (IND/"support_lib.R","original M1/M2 support definition")]:
    sources.add(path,role)
cover,inputs,receipt,groups=[],[],[],[]
with tarfile.open(src,"r:") as tar:
    entries=tar.getmembers()
    names=[x.name for x in entries]
    assert len(names)==len(set(names)) and len(entries)==18 and all(x.isfile() for x in entries)
    for gsm,pdo,primary_gsm,primary_id in design["units"]:
        row={"dataset_id":ds,"unit_id":ds+"_"+pdo,"donor_id":ds+"::"+pdo[-3:],"gsm":gsm,"pdo":pdo,
             "paired_primary_gsm":primary_gsm,"paired_primary_name":primary_id,"registered_donors":3,
             "unit_condition":"pancreatic cancer organoid, GEO treatment=No treatment",
             "upstream_source":diskpath(src),"study_role":"independent descriptive directional check"}
        box=root/row["unit_id"]
        box.mkdir(exist_ok=True)
        rr=auth[gsm]
        assert rr["!Sample_title"][0].startswith(pdo+",") and auth[primary_gsm]["!Sample_title"][0].startswith(primary_id+",")
        assert rr["!Sample_characteristics_ch1"]==["tissue: Pancreatic cancer organoid","treatment: No treatment"]
        assert rr["!Sample_taxid_ch1"]==["9606"]
        assert "UMI counting" in rr["!Sample_data_processing"][0]
        stem=gsm+"_"+pdo
        expected=[stem+"_"+n for n in ["barcodes.tsv.gz","genes.tsv.gz","matrix.mtx.gz"]]
        urls=[Path(v).name for k,l in rr.items() if k.startswith("!Sample_supplementary_file") for v in l]
        assert set(expected)==set(urls)
        try:
            with gzip.open(tar.extractfile(expected[0]),"rt",encoding="utf-8") as f:
                cells=[x.strip() for x in f]
            with gzip.open(tar.extractfile(expected[1]),"rt",encoding="utf-8") as f:
                rows=[x.rstrip("\n").split("\t") for x in f]
            assert all(len(x)>=2 for x in rows) and all(len(x)==len(rows[0]) for x in rows)
            source_syms=[x[1] for x in rows]
            assert len(set(x[0] for x in rows))==len(rows) and all(source_syms) and len(set(cells))==len(cells)
            if len(rows[0])>2:
                assert all(x[2]=="Gene Expression" for x in rows)
            with gzip.open(tar.extractfile(expected[2]),"rb") as f:
                X=mmread(f).tocsc()
            X.sum_duplicates();X.sort_indices();X.eliminate_zeros()
            assert X.shape==(len(rows),len(cells)) and X.nnz>0
            assert np.isfinite(X.data).all() and (X.data>0).all() and (X.data==np.floor(X.data)).all()
            total=np.asarray(X.sum(axis=0,dtype=np.int64)).ravel()
            assert (total>0).all() and total.sum(dtype=np.int64)==X.data.sum(dtype=np.int64)
            freq=Counter(source_syms)
            genes=[g if freq[g]==1 else "__AMBIGUOUS_NATIVE_ROW_"+str(i) for i,g in enumerate(source_syms)]
            gi=set(genes)
            good=[]
            for sid in SIG:
                s=SIGNATURES[sid]
                arm_ct=[]
                for arm in ["up","down"]:
                    gl=set(s[arm])
                    hit=gl & gi
                    arm_ct.append(len(hit))
                    cover.append(row|{"kind":"signature","name":sid,"version_or_arm":arm,"n_planned":len(gl),
                          "n_matched":len(hit),"missing_genes":"|".join(sorted(gl-gi)),
                          "status":"PASS" if len(hit)>=200 else "HOLD"})
                if min(arm_ct)>=200:
                    good.append(s)
            for p in PROGRAMS:
                for v in (VERSION,REDUCED):
                    gl=set(DEFS[p][v])
                    hit=gl & gi
                    cover.append(row|{"kind":"program","name":p,"version_or_arm":v,"n_planned":len(gl),"n_matched":len(hit),
                          "missing_genes":"|".join(sorted(gl-gi)),"status":"PASS" if gl==hit else "HOLD"})
            write("independent_input_coverage.csv",cover)
            write_bin(box,X,genes,cells)
            pd.DataFrame({"native_index":range(len(genes)),"gene_id":[x[0] for x in rows],"symbol":source_syms,
                          "scoring_axis":genes}).to_csv(box/"feature_mapping.csv.gz",index=False,compression="gzip")
            mm=jread(box/"matrix.json")
            q=row|{"n_cells":len(cells),"n_native_genes":len(genes),"nnz":int(X.nnz),
                "total_UMI":int(total.sum(dtype=np.int64)),"n_duplicate_symbol_rows":sum(freq[g]>1 for g in source_syms),
                "unit_tar_files":expected,"raw_stage":"PASS_INTEGER_UMI_AXES","n_eligible_signatures":len(good)}
            q["fixture"]=fixture(X,genes,cells,good,box/"fixture")
            assert q["fixture"]["status"]=="PASS_NUMERICAL_ONLY"
            # Finish the diagnostic adaptation before computing any outcome effects.
            values=program_scores(X,genes)
            pred,group=score_full(X,genes,cells,good,box)
            r=jread(box/"R_receipt.json")
            assert int(r["total_UMI"])==q["total_UMI"] and r["n_cells"]==len(cells)
            cols={"cell_id":cells,"n_counts":total,"n_genes":np.diff(X.indptr),"D":np.log1p(total),
                  **values,**pred}
            dat=box/"cells.csv.gz"
            pd.DataFrame(cols).to_csv(dat,compression="gzip",index=False)
            groups.extend(row|g for g in group)
            inputs.append(row|{"n_cells":len(cells),"status":"PASS","reason":"",
                "case_file":dat.relative_to(TASK).as_posix(),"sha256":sha(dat)})
            receipt.append(q|{"R_raw_readback":r,"status":"PASS","source_scale":"author Cell Ranger raw UMI"})
            print(row["unit_id"],"n",len(cells),"fixture PASS, full signatures",len(good),flush=True)
        except Exception as err:
            receipt.append(row|{"status":"HOLD","reason":str(err)})
            inputs.append(row|{"n_cells":None,"status":"HOLD","reason":str(err),"case_file":"","sha256":""})
            print(row["unit_id"],"HOLD",repr(err),flush=True)
        write("independent_unit_qualification.csv",inputs)
        write("independent_scoring_groups.csv",groups)
        jwrite(CHECK/"independent_read_and_score.json",{"utc":now(),"receipts":receipt})
sources.save("independent_input_hashes.csv")
