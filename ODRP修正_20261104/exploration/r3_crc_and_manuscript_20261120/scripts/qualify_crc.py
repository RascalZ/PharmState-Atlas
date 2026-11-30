"""Verify donor-level GEO exports and native RNA counts before any scoring."""
import gzip
import re

from context import *
from scipy import sparse

sys.path.append(str(REPAIR/"expression/GSE217956/.validation_deps"))
import h5py

SOFT = PUBLIC/"GSE294559_family.soft.gz"
H5_ROOT = PUBLIC/"matrices"
DOCUMENT = PUBLIC/"Yu_2025_author_article.pdf"


def soft_entities(path):
    entities = {}
    with gzip.open(path,"rt",encoding="utf-8") as stream:
        for line in stream:
            field, sep, value = line.rstrip("\r\n").partition(" = ")
            if not sep:
                continue
            if field.startswith("^"):
                key = (field,value)
                assert key not in entities
                entities[key] = {}
            elif field.startswith("!"):
                entities[key].setdefault(field,[]).append(value)
    return entities


def decode(node):
    return node.asstr()[...].tolist()


def read_counts(path):
    with h5py.File(path,"r") as f:
        g = f["matrix"]
        n_features,n_nuclei = map(int,g["shape"][...])
        feat = g["features"]
        gene_symbols,gene_ids,types,genomes = [decode(feat[k]) for k in ("name","id","feature_type","genome")]
        barcodes = decode(g["barcodes"])
        assert n_features==len(types)==len(gene_symbols)==len(gene_ids)==len(genomes)
        assert len(barcodes)==n_nuclei==len(set(barcodes))
        assert all(re.fullmatch(r"[ACGT]+-\d+",tag) for tag in barcodes)
        ptr,idx,data = [g[k][...] for k in ("indptr","indices","data")]
        assert len(ptr)==n_nuclei+1 and ptr[0]==0 and ptr[-1]==len(idx)==len(data)
        assert (np.diff(ptr.astype(np.int64))>=0).all()
        assert idx.min()>=0 and idx.max()<n_features
        keep = np.asarray(types)=="Gene Expression"
        assert keep.any()
        raw_dtype = str(data.dtype)
        gex = sparse.csc_matrix((data,idx,ptr),shape=(n_features,n_nuclei))[keep,:].tocsc()
        gex.sort_indices()
        assert gex.has_canonical_format and gex.nnz>0
        assert np.isfinite(gex.data).all() and (gex.data>=0).all()
        assert np.equal(gex.data,np.floor(gex.data)).all(), "Gene Expression rows contain fractional values"
        gex.eliminate_zeros()
        counts = np.asarray(gex.sum(axis=0,dtype=np.int64)).ravel()
        assert counts.min()>=0 and counts.sum()==gex.data.sum(dtype=np.int64)
        sym = pd.Series(gene_symbols,dtype=object)[keep]
        ids = pd.Series(gene_ids,dtype=object)[keep]
        assert ids.is_unique and ids.str.len().gt(0).all()
        assert sym.str.len().gt(0).all()
        unique = ~sym.duplicated(keep=False)
        loss = sym[~unique]
        names = [g if ok else f"__AMBIGUOUS_NATIVE_{j}" for j,(g,ok) in enumerate(zip(sym,unique))]
        assert len(names)==len(set(names))
        r = {"native_features":n_features,"RNA_features":gex.shape[0],"nonRNA_features":int((~keep).sum()),
             "nuclei_native":n_nuclei,"nuclei_positive_RNA":int((counts>0).sum()),
             "nuclei_zero_RNA":int((counts==0).sum()),"GEX_nnz":int(gex.nnz),"total_GEX_UMI":int(counts.sum()),
             "min_GEX_UMI":int(counts.min()),"median_GEX_UMI":float(np.median(counts)),
             "max_GEX_UMI":int(counts.max()),"stored_dtype":raw_dtype,"integer_values_verified":True,
             "unused_feature_types":"|".join(sorted(set(types)-{"Gene Expression"})),
             "GEX_genome":"|".join(sorted(set(np.asarray(genomes)[keep]))),
             "barcode_suffixes":"|".join(sorted({b.rsplit("-",1)[1] for b in barcodes})),
             "ambiguous_RNA_symbol_rows":len(loss),"root_metadata_fields":"|".join(sorted(f.attrs.keys())),
             "matrix_metadata_fields":"|".join(sorted(g.attrs.keys()))}
    return gex,names,barcodes,counts,ids.tolist(),r


def identity_rows(entities,roster):
    series = entities["^SERIES",CRC]
    idx = {url.replace("ftp://","https://",1) for url in series["!Series_supplementary_file"]}
    samples = {name:data for (typ,name),data in entities.items() if typ=="^SAMPLE"}
    assert len(samples)==72
    out = []
    for u in roster.itertuples(index=False):
        gsm = samples[u.gsm_GEX]
        descriptions = gsm["!Sample_description"]
        files = [v for v in descriptions if re.fullmatch(r"TO00[1-9]\.h5",v)]
        libs = [v.removeprefix("Library name: ") for v in descriptions if
                re.fullmatch("Library name: TO00[1-9]_snRNA",v)]
        file_evidence = (len(files)==len(libs)==1 and
                         INDEX+CRC+"_"+files[0]==u.candidate_url_only and
                         libs[0]==files[0].removesuffix(".h5")+"_snRNA" and
                         u.candidate_url_only in idx)
        design_evidence = (gsm["!Sample_title"]==[u.author_title] and
               gsm["!Sample_source_name_ch1"]==["colorectal organoid"] and
               gsm["!Sample_taxid_ch1"]==["9606"] and gsm["!Sample_molecule_ch1"]==["total RNA"] and
               any("vireo" in v and "assigning 10x barcodes" in v for v in gsm["!Sample_data_processing"]))
        if file_evidence and design_evidence:
            status,reason = "AUTHOR_DONOR_EXPORT_VERIFIED",""
        else:
            status,reason = "HOLD_IDENTITY","Author GSM to donor RNA H5 link or demultiplexing description incomplete"
        out.append({"dataset_id":CRC,"candidate":u.candidate,"gsm_GEX":u.gsm_GEX,
                    "donor_id":CRC+"::"+u.candidate,"unit_id":CRC+"_"+u.candidate,
                    "author_GSM_title":u.author_title,
                    "author_RNA_library":libs[0] if len(libs)==1 else None,
                    "author_H5_description":files[0] if len(files)==1 else None,
                    "public_H5":u.candidate_url_only,"H5_filename":u.candidate_filename,
                    "sample_level_supplementary_file":"|".join(gsm.get("!Sample_supplementary_file_1",[])),
                    "identity_status":status,"identity_HOLD_reason":reason,
                    "identity_method":"author sample-specific accession description to public H5 plus study demultiplexing",
                    "original_GEM_pool_id":"not available in these author exports",
                    "rna_barcode_namespace":u.gsm_GEX+"::"+libs[0] if len(libs)==1 else None,
                    "clinical_model":"CRC tumour PDO, CTM expansion and four days differentiation",
                    "rna_unit":"single_nucleus","author_record":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="+u.gsm_GEX})
    assert len(out)==len({r["donor_id"] for r in out})==9
    qualified = [r for r in out if r["identity_status"]=="AUTHOR_DONOR_EXPORT_VERIFIED"]
    assert len(qualified)==len({x["author_RNA_library"] for x in qualified})==len({x["public_H5"] for x in qualified})
    return out


def column_fingerprint(x, column):
    a,b = x.indptr[column:column+2]
    h = hashlib.sha256(x.indices[a:b].astype("<i4",copy=False).tobytes())
    h.update(x.data[a:b].astype("<i8",copy=False).tobytes())
    return h.hexdigest()


def main():
    protocol = frozen()
    event("CRC_qualification","start","Check source-author designation and raw GEX input without computing scores",
          ("database-lookup",))
    record = load(CHECK/"public_metadata_receipt.json")
    check_attestation(record["files"])
    roster = read(INPUT/"candidate_roster.csv")
    units = identity_rows(soft_entities(SOFT),roster)
    docs = [SOFT,DOCUMENT,PUBLIC/"author_github_tree.json"]
    assets = load(IND/"assets/proposed_program_gene_sets.json")["cycle_program"]
    sig = {x["signature_id"]:x for x in load(IND/"assets/drug_signatures.json")}
    coverage,hashes,fingerprints = [],[],{}
    for info in units:
        receipt = CHECK/"download_receipts"/(Path(info["H5_filename"]).stem+".json")
        matrix = H5_ROOT/info["H5_filename"]
        info["matrix_status"] = "HOLD"
        info["matrix_HOLD_reason"] = "download_incomplete"
        if not receipt.exists() or not matrix.exists():
            continue
        cache = load(receipt)
        if cache["status"]!="PASS":
            continue
        entry, = attestation([matrix])
        assert entry["sha256"]==cache["sha256"] and entry["bytes"]==cache["bytes"]
        hashes.append(entry)
        try:
            x, genes,tags,totals,gene_ids,obs = read_counts(matrix)
        except (ValueError,RuntimeError,AssertionError,KeyError,OSError) as e:
            info["matrix_HOLD_reason"] = str(e) or "invalid native 10x axes or RNA UMI counts"
            continue
        info.update(obs,matrix_status="PASS_INTEGER_GEX",matrix_HOLD_reason="",
                    matrix_sha256=entry["sha256"],matrix_bytes=entry["bytes"],matrix_source=entry["path"])
        out = INPUT/"qualified_counts"/info["unit_id"]/"nucleus_rna_depth.csv.gz"
        out.parent.mkdir(exist_ok=True,parents=True)
        pd.DataFrame({"barcode":tags,"library_namespace":info["rna_barcode_namespace"],"RNA_UMI":totals,
                      "n_detected_RNA_genes":np.diff(x.indptr)}).to_csv(out,index=False,
                                compression={"method":"gzip","mtime":0})
        info["nucleus_rna_depth_source"] = loc(out)
        info["nucleus_rna_depth_sha256"] = sha(out)
        axes = set(genes)
        cov = []
        for version,n in protocol["versions"].items():
            targets = set(assets[version])
            assert len(targets)==n
            missing = sorted(targets-axes)
            cov.append(("cycle_program",version,targets,missing,not missing))
        for id,d in protocol["signatures"].items():
            record = sig[id]
            assert record["measured_drug"]==d["drug"] and record["study"]==d["source"]
            for arm in ("up","down"):
                targets = set(record[arm])
                missing = sorted(targets-axes)
                cov.append((id,arm,targets,missing,len(targets)-len(missing)>=200))
        for item,version,targets,missing,ok in cov:
            coverage.append({"dataset_id":CRC,"donor_id":info["donor_id"],"unit_id":info["unit_id"],
                             "item_id":item,"version_or_arm":version,"expected":len(targets),
                             "unique_matches":len(targets)-len(missing),"missing_or_ambiguous":"|".join(missing),
                             "status":"PASS" if ok else "HOLD"})
        # Cross-file exact equality is a technical duplicate check. Bare barcodes
        # are never treated as globally identifying and are not merged.
        fingerprints[info["unit_id"]] = {
            b:column_fingerprint(x,j) for j,b in enumerate(tags) if totals[j]>=50
        }
        print("H5_GEX_VALID",info["candidate"],obs["nuclei_native"],obs["RNA_features"],
              obs["stored_dtype"],flush=True)

    comparisons = []
    duplicates = set()
    for i,a in enumerate(units):
        x = fingerprints.get(a["unit_id"])
        if x is None:
            continue
        for b in units[i+1:]:
            y = fingerprints.get(b["unit_id"])
            if y is None:
                continue
            shared = x.keys() & y.keys()
            match = sum(x[k]==y[k] for k in shared)
            if match:
                duplicates.update((a["unit_id"],b["unit_id"]))
            comparisons.append({"unit_1":a["unit_id"],"unit_2":b["unit_id"],
                                "shared_bare_barcode_ge50_RNA_UMI":len(shared),
                                "also_exactly_same_GEX_sparse_column":match})
    for info in units:
        cov = [r for r in coverage if r["unit_id"]==info["unit_id"]]
        if info["identity_status"]=="HOLD_IDENTITY":
            status,why = "HOLD",info["identity_HOLD_reason"]
        elif info["matrix_status"]!="PASS_INTEGER_GEX":
            status,why = "HOLD",info["matrix_HOLD_reason"]
        elif info["unit_id"] in duplicates:
            status,why = "HOLD","Identical RNA expression columns with shared barcode across donor exports"
        elif info["nuclei_positive_RNA"]<400:
            status,why = "HOLD","Fewer than 400 positive RNA nuclei"
        elif any(r["status"]!="PASS" for r in cov):
            status,why = "PARTIAL","Programme or signature arm coverage limited to eligible positions"
        else:
            status,why = "PASS",""
        info.update(eligibility=status,reason=why)
    write(TABLE/"crc_input_qualification.csv",units)
    write(TABLE/"crc_program_signature_coverage.csv",pd.DataFrame(coverage,columns=[
        "dataset_id","donor_id","unit_id","item_id","version_or_arm","expected","unique_matches",
        "missing_or_ambiguous","status"]))
    write(CHECK/"crc_cross_file_barcode_check.csv",pd.DataFrame(comparisons,columns=[
        "unit_1","unit_2","shared_bare_barcode_ge50_RNA_UMI","also_exactly_same_GEX_sparse_column"]))
    save(CHECK/"crc_eligibility.json",{"checked_at":now(),"before_outcomes":True,
        "protocol_hash":sha(CONFIG),"roster_hash":sha(INPUT/"candidate_roster.csv"),
        "source_files":attestation(docs)+hashes,
        "qualification_table_sha256":sha(TABLE/"crc_input_qualification.csv"),
        "coverage_table_sha256":sha(TABLE/"crc_program_signature_coverage.csv"),
        "n_registered":len(units),"n_author_mapped":sum(x["identity_status"]=="AUTHOR_DONOR_EXPORT_VERIFIED" for x in units),
        "n_PASS":sum(x["eligibility"]=="PASS" for x in units),"n_PARTIAL":sum(x["eligibility"]=="PARTIAL" for x in units),
        "h5py":h5py.__version__,"files_with_duplicate_signal":sorted(duplicates),
        "scope":"Author-deposited donor RNA count objects with barcode keys namespaced to author RNA library. No independent re-genotyping. Position support assessed after scoring."})
    event("CRC_qualification","complete","Identity, positive RNA and fixed feature coverage reviewed before scores",
          ("database-lookup","statistical-analysis"))


if __name__=="__main__":
    main()
