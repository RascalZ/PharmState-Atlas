import sources from "../../figures/datasets.json";
import type {Panel} from "./FigureData";
import {siteUrl} from "./siteUrl";

export const toolCatalog = {
  "cycle-rna": {name:"Cell-cycle RNA contrasts", question:"Which donors have higher cell-cycle RNA in the high-score group?", singleDrug:"Irinotecan", panels:["1A","1C"]},
  "matched-sets": {name:"Matched gene sets", question:"Where does the observed signature rank among matched controls in the same study?", singleDrug:"Irinotecan", panels:["1B"]},
  "joint-low": {name:"Joint-low state comparison", question:"How large is the high–low difference, and do both methods agree on direction?", singleDrug:"Oxaliplatin", panels:["2"]},
  "pathways": {name:"Pathway explorer", question:"Which donors contribute to pathway expression differences between signature groups?", description:"Pathway expression and enrichment", panels:[]},
  "paired-response": {name:"Paired drug response", question:"How do signature or state readouts relate to a measured response in the same culture line?", description:"In vitro drug response", panels:[]},
  "signature-overlap": {name:"Signature overlap", question:"Which genes do two drug-response signatures share?", description:"Drug-response signatures", panels:[]}
} as const;
export type ToolKey = keyof typeof toolCatalog;
export type PanelToolKey = "cycle-rna" | "matched-sets" | "joint-low";
export type EvidenceToolKey = "pathways" | "paired-response";
export const panelToolKeys:PanelToolKey[] = ["cycle-rna","matched-sets","joint-low"];
export const evidenceStudies:Record<EvidenceToolKey,readonly string[]> = {
  pathways:["krieger","gse294559"], "paired-response":["krieger","gse64392"]
};
export const toolKeys = Object.keys(toolCatalog) as ToolKey[];

export function overlapUrl(a?:string,b?:string) {
  const params = new URLSearchParams();
  if (a) params.set("a",a);
  if (b) params.set("b",b);
  return "/tools/signature-overlap" + (params.size ? "?" + params : "");
}

export function analysisUrl(panel:Panel, study?:string, previous?:URLSearchParams) {
  const key = panel === "1C" ? "cycle-rna" : sources[panel].key;
  const params = new URLSearchParams(previous);
  params.delete("panel");
  params.delete("view");
  if (panel === "1C") params.set("mode","paired");
  if (study) params.set("study",study);
  return "/tools/" + key + (params.size ? "?" + params : "");
}
export function readerPointUrl(path:string) {
  const [pathname,search] = path.split("?");
  const base = pathname.replace(/\/+$/, "");
  if (!/^\/(?:search|figures)\/(?:irinotecan|oxaliplatin)$/.test(base)) return path;
  const params = new URLSearchParams(search);
  const value = params.get("panel") as Panel;
  const panel = base.endsWith("oxaliplatin") ? "2" : ["1A","1B","1C"].includes(value) ? value : "1A";
  return analysisUrl(panel,undefined,params);
}
export const datasetUrl = (panel:Panel) => "/api/datasets/" + sources[panel].key;
export const sourceUrl = (panel:Panel) => siteUrl(datasetUrl(panel) + "/english.csv");
export const sourceTitle = (panel:Panel) => sources[panel].label;
export function knownSource(filename:string) {
  return Object.entries(sources).find(([,s]) => s.original === filename)?.[0] as Panel | undefined;
}
export function readerSource(value:string) {
  const panel=knownSource(value);
  return panel ? sources[panel].label : value;
}


export function datasetPanel(key:string) {
  return Object.entries(sources).find(([,s]) => s.key === key)?.[0] as Panel | undefined;
}
