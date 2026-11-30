"""Stream the author integer MTX once, retaining only frozen QC columns."""
import gzip
import hashlib
import os
import re
import time
from collections import defaultdict
from pathlib import Path

from prepare_inputs import OUT, RAW, GENES, read_csv, read_json, save_json, sha256

os.environ.update({name: "1" for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")})
import numpy as np
import psutil


class HashReader:
    def __init__(self, stream):
        self.stream = stream
        self.digest = hashlib.sha256()

    def read(self, size=-1):
        data = self.stream.read(size)
        self.digest.update(data)
        return data


def checkpoint(folder, source_path, selected, counts, row_stream, value_stream, raw_identity):
    row_stream.close()
    value_stream.close()
    assert (counts > 0).all(), source_path
    ptr = np.r_[0, np.cumsum(counts)].astype("<i4")
    assert int(ptr[-1])*4 == (folder/"rows.part").stat().st_size == (folder/"counts.part").stat().st_size
    (folder/"rows.part").replace(folder/"rows.bin")
    (folder/"counts.part").replace(folder/"counts.bin")
    ptr.tofile(folder/"ptr.bin")
    save_json(folder/"matrix_checkpoint.json", {
        "raw_source_identity": raw_identity,
        "gsm": folder.name,
        "matrix_source_column_first": selected[0],
        "matrix_source_column_last": selected[-1],
        "cells": len(selected),
        "nnz": int(ptr[-1]),
        "sha256": {name:sha256(folder/name) for name in ("rows.bin", "counts.bin", "ptr.bin")},
    })
    print("CHECKPOINT", folder.name, len(selected), "cells", int(ptr[-1]), "coordinates", flush=True)


def main():
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    protocol = read_json(OUT/"protocol.json")
    axis_file = OUT/"cache/selected_columns.csv"
    assert sha256(axis_file)==protocol["column_table_sha256"]
    st = RAW.stat()
    assert st.st_size==protocol["raw_pinned_size"]
    raw_identity = {"size":st.st_size, "modified_ns":st.st_mtime_ns, "expected_sha256":protocol["raw_pinned_sha256"]}
    selected = defaultdict(list)
    for row in read_csv(axis_file):
        choices = selected[row["gsm"]]
        assert len(choices)==int(row["local_column_0based"])
        choices.append(int(row["matrix_column_1based"]))
    gsms = list(selected)
    cached = OUT/"checks/raw_stream.json"
    if cached.exists():
        receipt = read_json(cached)
        assert receipt["raw_source_identity"] == raw_identity and receipt["status"]=="SOURCE_MATCHED"
        print("REUSE_VERIFIED_MTX",len(gsms),"sample checkpoints",flush=True)
        return

    with gzip.open(GENES,"rt",encoding="utf-8") as file:
        n_genes = sum(1 for _ in file)
    owner = np.full(86532+1,-1,dtype=np.int32)
    local = np.full_like(owner,-1)
    active = {}
    for num,gsm in enumerate(gsms):
        folder = OUT/"cache"/gsm
        folder.mkdir(exist_ok=True)
        found = folder/"matrix_checkpoint.json"
        if found.exists():
            past = read_json(found)
            assert past["raw_source_identity"]==raw_identity and past["cells"]==len(selected[gsm])
            assert all(sha256(folder/name)==h for name,h in past["sha256"].items())
            continue
        cols = selected[gsm]
        assert cols == sorted(set(cols))
        owner[cols] = num
        local[cols] = np.arange(len(cols))
        active[num] = (folder, np.zeros(len(cols),dtype=np.int64),
                       (folder/"rows.part").open("wb"), (folder/"counts.part").open("wb"))
    records = 0
    last_key = -1
    time_of_report = time.monotonic()
    started = time_of_report
    bad = re.compile(rb"[^0-9\s]")
    try:
        with RAW.open("rb") as compressed:
            hashed = HashReader(compressed)
            with gzip.GzipFile(fileobj=hashed,mode="rb") as matrix:
                assert matrix.readline().strip()==b"%%MatrixMarket matrix coordinate integer general"
                line = matrix.readline()
                while line.startswith(b"%"):
                    line = matrix.readline()
                source_genes, source_cells, expected = map(int,line.split())
                assert (source_genes,source_cells)==(n_genes,86532)
                while chunk := matrix.read(8 * 2**20):
                    if not chunk.endswith(b"\n"):
                        chunk += matrix.readline()
                    assert bad.search(chunk) is None
                    data = np.fromstring(chunk, sep=" ", dtype=np.int64).reshape(-1,3)
                    assert len(data)==chunk.count(b"\n")
                    records += len(data)
                    row, col, value = data.T
                    assert row.min()>0 and row.max()<=n_genes and col.min()>0 and col.max()<=source_cells
                    assert value.min()>=0 and value.max()<=np.iinfo(np.int32).max
                    keys = (col-1)*n_genes + row
                    assert keys[0]>last_key and (np.diff(keys)>0).all()
                    last_key = int(keys[-1])
                    sample_id = owner[col]
                    selected_here = sample_id>=0
                    if selected_here.any():
                        row_take, col_take, value_take = data[selected_here].T
                        id_take = sample_id[selected_here]
                        for ident in np.unique(id_take):
                            folder, counts, rf, vf = active[int(ident)]
                            within = id_take==ident
                            (row_take[within]-1).astype("<i4").tofile(rf)
                            value_take[within].astype("<i4").tofile(vf)
                            counts += np.bincount(local[col_take[within]],minlength=len(counts))
                    done = [ident for ident in active if selected[gsms[ident]][-1]<col[-1]]
                    for ident in done:
                        folder, counts, rf, vf = active.pop(ident)
                        checkpoint(folder, RAW, selected[gsms[ident]], counts, rf, vf, raw_identity)
                    if time.monotonic()-time_of_report>19:
                        print("STREAM",records,"/",expected,"coordinates",flush=True)
                        time_of_report=time.monotonic()
                assert records==expected
            assert hashed.digest.hexdigest()==raw_identity["expected_sha256"]
        assert RAW.stat().st_mtime_ns==raw_identity["modified_ns"]
        for ident in list(active):
            folder, counts, rf, vf = active.pop(ident)
            checkpoint(folder, RAW, selected[gsms[ident]], counts, rf, vf, raw_identity)
    finally:
        for _, _, rf, vf in active.values():
            rf.close()
            vf.close()
    refs = {gsm:sha256(OUT/"cache"/gsm/"matrix_checkpoint.json") for gsm in gsms}
    save_json(cached, {"status":"SOURCE_MATCHED", "raw_source_identity":raw_identity,
                       "rows_genes_cells_nnz":[source_genes,source_cells,records], "gzip_crc_valid":True,
                       "unique_canonical_coordinates":True, "sample_checkpoint_hashes":refs,
                       "independent_process_threads":1,"run_seconds":round(time.monotonic()-started,3)})
    print("SOURCE_MATCHED",records,"coordinates",len(gsms),"checkpoints",flush=True)


if __name__ == "__main__":
    main()
