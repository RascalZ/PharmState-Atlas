export type Panel = "1A" | "1B" | "1C" | "2";
export type Method = "UCell" | "Beyondcell";
export type Metric = "value" | "rna" | "atac" | "highPct" | "lowPct";
export interface FigureRow {
  studySlug: string; sourceRow: number; donor: string | null; plotted: boolean;
  reason: string | null; highN: number | null; lowN: number | null; unitIds: string[];
  upstreamFile: string | null; upstreamLine: number | null;
  measurement?: string; value?: number | null; nearZero?: boolean; fitUnits?: number; registeredUnits?: number;
  kind?: "real" | "control"; setId?: string; bank?: string; donors?: string[]; donorN?: number; unitN?: number;
  realHighN?: number; realLowN?: number; matchPass?: boolean;
  rna?: number; atac?: number;
  method?: Method; highEvents?: number | null; lowEvents?: number | null; highPct?: number | null; lowPct?: number | null;
  differencePP?: number | null; modelStatus?: string; modelReason?: string | null;
  candidateHighN?: number | null; candidateLowN?: number | null;
}
export interface FigureResponse {
  releaseId: string; panel: Panel; studies: string[];
  source: {panel: Panel; path: string; sha256: string; rowCount: number};
  rows: FigureRow[];
}
export type Selection = {row: number; metric?: Metric};
export const panelMeta: Record<Panel,{label:string; title:string; description:string; unit:string}> = {
  "1A":{label:"Cell-cycle RNA",title:"Cell-cycle RNA difference between concordant high and low groups",description:"Cells or nuclei enter a group when both UCell and Beyondcell place them in the same tail. After adjusting for RNA depth within each culture unit, high-minus-low differences are averaged equally across eligible units from each donor.",unit:"164-gene mean log1p(CP10k)"},
  "1B":{label:"Matched gene sets",title:"Observed signatures and matched gene sets",description:"The 164-gene cell-cycle readout is held fixed. Groups are rebuilt using gene sets matched on mean expression and detection rate. Each point represents the equally weighted mean across donors covered by one set.",unit:"164-gene mean log1p(CP10k)"},
  "1C":{label:"Same-nucleus RNA–ATAC",title:"Two readouts from the same nuclei",description:"For colorectal tumor PDOs, both readouts use the same donor nuclei, concordant high and low groups and jointly adjusted sequencing depths. The readouts are the 164-gene cell-cycle RNA difference and accessibility difference for the E2F1-like motif MA0024.3.",unit:"RNA · mean log1p(CP10k) / ATAC · chromVAR Z"},
  "2":{label:"Three-program joint-low state",title:"Observed joint-low fractions in high and low groups from the same donor",description:"An oxaliplatin CTRP signature defines the groups. A cell or nucleus is joint-low when its mesenchymal-like, hypoxia and apoptosis scores are each strictly below the pooled 25th percentile for that PDO and method. The apoptosis program uses all 159 genes.",unit:"Joint-low events / eligible cells or nuclei in each group (%)"}
};
export function pretty(n:number|null|undefined, digits=4){return n==null?"—":n.toFixed(digits).replace(/^-/,"−");}
export function integer(n:number|null|undefined){return n==null?"—":n.toLocaleString("en");}
export function donorName(value:string|null|undefined){return value?.split("::").pop() || "—";}
export function rowName(panel:Panel,row:FigureRow){return panel==="1B"?(row.kind==="real"?"Observed signature":row.setId || "Matched gene sets"):donorName(row.donor);}
export function studyName(slug:string){return slug==="krieger"?"Krieger":slug.toUpperCase();}
export function statusLabel(panel:Panel,row:FigureRow){
  if(!row.plotted)return panel==="1B"?"Matching failed":"On hold";
  if(panel==="2" && row.modelStatus==="HOLD_conditional")return "Observed fraction reportable · Conditional model on hold";
  return "Eligible";
}
export function reasonLabel(code:string|null|undefined){
  if(!code)return "";
  if(code==="match_quality")return "Matching quality below threshold";
  if(code==="binary_event_zero_variance_in_group")return "Zero events in one group. Conditional model on hold";
  const fragments=[];
  if(code.includes("fewer_than400"))fragments.push("Fewer than 400 registered cells");
  if(code.includes("grouping_ineligible")||code.includes("grouping_HOLD"))fragments.push("Original grouping on hold");
  if(code.includes("tail_lt100"))fragments.push("Fewer than 100 cells in a strict tail or within common support");
  if(code.includes("overlap_insufficient"))fragments.push("Insufficient common support");
  return fragments.length?fragments.join(", "):code;
}
export function valueLabel(panel:Panel,r:FigureRow){
  if(!r.plotted)return "—";
  if(panel==="1C")return pretty(r.rna)+" / "+pretty(r.atac);
  if(panel==="2")return pretty(r.highPct,2)+"% / "+pretty(r.lowPct,2)+"%";
  return pretty(r.value);
}

