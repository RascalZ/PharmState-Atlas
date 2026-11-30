import {useEffect,useState} from "react";
import {useLocation,useSearchParams} from "react-router-dom";
import {siteUrl} from "./siteUrl";
import type {EvidenceToolKey} from "./toolLinks";

export type Nullable = number | null;
export interface Enrichment {
  pathway:string; nes:Nullable; p:Nullable; qWithin:Nullable; qFamily:Nullable;
  nGenes:Nullable; nRankedGenes:Nullable; status:string; sourceRow:number; leadingEdge:string[];
}
export interface Comparison {
  id:string; analysisId:string; drug:string; signature:string; origin:string; method:string;
  nDonors:number; primary:boolean; tail:number; stratum:string; covariate:string; missingPathways:string[];
  family:string; background:string; study:string; sourceKey?:string; rows:Enrichment[];
}
export interface CaseDonor {
  study:string; donor:string; unit:string; model:string; geneset:string; high_n:number; low_n:number;
  n_genes:number; status:string; reason:string|null; effect:Nullable; sourceRow?:number; sourceKey?:string;
}
export interface CaseSummary {
  study:string; model:string; geneset:string; n_registered:number; n_eligible:number; mean:Nullable;
  ci_low:Nullable; ci_high:Nullable; loo_min:Nullable; loo_max:Nullable; n_positive:number;
}
export interface CaseGene {
  study:string; gene:string; in_signature:boolean; in_cycle:boolean; measured_all_units:boolean;
  primary:boolean; full:boolean; common:boolean;
}
export interface CaseData {
  status:string; note:string; donors:CaseDonor[]; summaries:CaseSummary[]; genes:CaseGene[];
  sourceKeys?:Record<string,string>; controls?:{study:string;reference:string;planned:number;match_pass:number;member_qualified:number;complete:number;ge:Nullable;le:Nullable;smoothed_upper:Nullable;limited:boolean}[];
}
interface Snapshot {version:string; publicationStatus:string}
export interface PathwayData extends Snapshot {
  hallmark:{comparisons:Comparison[]; source:string; sourceKey?:string; correction:string; untested:{analysisId:string; drug:string; status:string; sourceRow:number}[]};
  case:CaseData;
}
export interface PairPoint {
  line:string; donor:string; x:Nullable; y:Nullable; censored:boolean; source:string; sourceRow:number;
  scoreSource:string; scoreRow:number; authorRows:string; sourceKey:string; scoreSourceKey:string;
}
export interface PairSeries {
  study:string; drug:string; signature:string; origin:string; primary:boolean; predictor:string;
  predictorLabel:string; endpoint:string; endpointLabel:string; unit:string; direction:string; exposure:string;
  registered:number; points:PairPoint[]; rho:Nullable; ci:[number,number]|null; summaryNote:string;
  excluded?:{line:string;donor:string;reason:string;sourceRow:number}[]; registrationSourceKey?:string;
}
export interface PairedData extends Snapshot {series:PairSeries[]}
export type SnapshotData = PathwayData | PairedData;
export type Update = (fields:Record<string,string|null>)=>void;

export function useToolQuery() {
  const [params,setParams]=useSearchParams();
  const location=useLocation();
  const update:Update=fields=>{
    const next=new URLSearchParams(params);
    for (const [key,value] of Object.entries(fields)) {
      if (value) next.set(key,value); else next.delete(key);
    }
    setParams(next,{replace:true,preventScrollReset:true,state:location.state});
  };
  return {params,update};
}

export function useSnapshot(tool:EvidenceToolKey) {
  const [data,setData]=useState<SnapshotData|null>(null);
  const [error,setError]=useState(false);
  const [attempt,setAttempt]=useState(0);
  useEffect(()=>{
    const controller=new AbortController();
    setError(false);
    fetch(siteUrl("/api/tools/"+tool),{signal:controller.signal}).then(async response=>{
      if (!response.ok) throw Error("Unavailable");
      const json=await response.json();
      const valid=tool==="pathways"
        ? Array.isArray(json.hallmark?.comparisons) && Array.isArray(json.case?.donors) && Array.isArray(json.case?.summaries) && Array.isArray(json.case?.genes)
        : Array.isArray(json.series);
      if (!json.version || !valid) throw Error("Invalid dataset");
      if (!controller.signal.aborted) setData(json);
    }).catch(()=>{if (!controller.signal.aborted) setError(true);});
    return ()=>controller.abort();
  },[tool,attempt]);
  return {data,error,retry:()=>setAttempt(n=>n+1)};
}
export const unique=(values:string[])=>[...new Set(values.filter(Boolean))];
const drugLabels:Record<string,string>={"5-fu":"5-FU",erlotinib:"Erlotinib",gemcitabine:"Gemcitabine",irinotecan:"Irinotecan",oxaliplatin:"Oxaliplatin",paclitaxel:"Paclitaxel"};
export const drugName=(key:string)=>drugLabels[key] || key;
export const sourceUrl=(key:string)=>siteUrl("/api/tools/sources/"+encodeURIComponent(key));
export const finite=(n:unknown):n is number=>typeof n==="number" && Number.isFinite(n);
export const fmt=(n:Nullable|undefined,precision=3)=>finite(n)?n.toFixed(precision).replace(/^-/,"−"):"—";
export const range=(lo:Nullable,hi:Nullable)=>finite(lo)&&finite(hi)?fmt(lo)+" to "+fmt(hi):"—";
export const textValue=(value:string|number|null|undefined)=>value==null || value===""?"—":String(value);
export function supportReason(value:string|null) {
  const labels:Record<string,string>={supported_tail_lt100:"Fewer than 100 cells or nuclei in at least one group within common support",joint_bin_overlap_insufficient:"Insufficient overlap across joint cell-cycle and sequencing-depth strata",C_empty_common_interval:"No common support interval for the cell-cycle readout"};
  return (value || "").split(";").filter(Boolean).map(k=>labels[k] || k).join(", ");
}

