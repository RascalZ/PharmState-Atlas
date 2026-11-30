"""Replay the frozen sampler on the native profiles and save the start state of each named list."""
import inspect
import tempfile
from study import *
import match as frozen

def main():
    scope=STUDIES if load(CHK/"expansion_decision.json")["expand"] else PRIMARY
    order=["shared_primary"]+sorted({load(CHK/(s+"_bank.json"))["selected_bank"] for s in scope}-{"shared_primary"})
    phases=["primary","extension"] if len(scope)>2 else ["primary"]
    ro=pd.concat([roster(ph) for ph in phases],ignore_index=True);ro=ro[ro.input_present]
    state_file=CHK/"replicate_random_states.csv.gz";ck=CHK/"generator_replay.json"
    if ck.exists():
        r=load(ck);verify(r["evidence"]);assert r["banks"]==order
        return
    starts=[];comparisons=[]
    def checkpoint(name,key,state):
        starts.append((name,key,state["bit_generator"],str(state["state"]["state"]),str(state["state"]["inc"]),state["has_uint32"],state["uinteger"]))
    # A recording callback at the head of the original replicate loop preserves the complete RNG state.
    original=inspect.getsource(frozen.bank)
    line='key=f"C{rep:03d}";ixmap={};used=set()'
    assert original.count(line)==1
    source=original.replace(line,line+";checkpoint(name,key,rng.bit_generator.state)")
    case=frozen.__dict__.copy();case.update(checkpoint=checkpoint,genes_off=frozen.genes_off_axis())
    target=CACHE.resolve();stage=Path(tempfile.mkdtemp(prefix="verify_sampler_",dir=target)).resolve()
    assert stage.parent==target and stage.name.startswith("verify_sampler_")
    case["ROOT"]=stage
    exec(compile(source,str(ROOT/"scripts/match.py"),"exec"),case)
    try:
        for name in order:
            ref=ROOT/"controls"/name
            receipt=load(ref/"bank_receipt.json")
            case["bank"](ro[ro.dataset_id.isin(receipt["studies"])],name,receipt["seed"])
            other=stage/"controls"/name
            for dest in ("all_sets.json","arm_quality.csv","attempts.csv","slot_mapping.csv.gz","mask_supply.csv","mask_unit_order.csv"):
                # Compression metadata can vary across machines; hash both uncompressed tables when needed.
                if dest.endswith(".gz"):pd.testing.assert_frame_equal(read(ref/dest),read(other/dest),check_exact=True)
                else:assert sha(ref/dest)==sha(other/dest),(name,dest)
            comparisons.append({"bank":name,"seed":receipt["seed"],"planned":199,"exact_rebuilt_sets":len(load(ref/"all_sets.json")),
                  "genes_slots_QC_flags_and_masks_equal":True})
        assert len(starts)==len(order)*199
        write(state_file,pd.DataFrame(starts,columns=["bank","set_id","generator","state_decimal","increment_decimal","has_uint32","buffered_uint32"]),gz=True)
        save(ck,{"time":now(),"banks":order,"comparisons":comparisons,"note":"Each bank uses a fixed PCG64 seed, then successive list draws from its generator. A recorded full state recovers each named replicate. The protocol phrase independent replicate seeds refers to draws; this implementation uses one seed per bank.","evidence":[ack(state_file),ack(ROOT/"scripts/match.py"),ack(ROOT/"scripts/bank_replay.py")]})
    finally:
        # Remove only the new, verified temporary files and empty directories underneath our dedicated folder.
        contents=sorted(stage.rglob("*"),key=lambda a:len(a.parts),reverse=True)
        for p in contents:
            if not p.resolve().is_relative_to(stage):raise RuntimeError("Invalid sampler audit output path")
            if p.is_file():p.unlink()
            elif p.is_dir():p.rmdir()
        stage.rmdir()
    print("GENERATOR_REPLAY",len(starts))
if __name__=="__main__": main()
