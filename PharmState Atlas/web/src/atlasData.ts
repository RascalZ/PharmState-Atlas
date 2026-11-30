import {useEffect, useState} from "react";
import {siteUrl} from "./siteUrl";

export interface AtlasStudy {
  slug:string; name:string; disease:string; model:string; records:number; donors:number; evaluableDonors:number;
  tissue:{id:string; label:string}; measuredRecords:number;
  drugs:Record<string,number>; signatures:Record<string,number>; ucell:number; beyondcell:number; joint:number;
  jointLowAgreement:{paired:number;same:number;opposite:number;zero:number};
}
export interface AtlasTissue {
  id:string; label:string; registeredStudies:number; measuredStudies:number; records:number; measuredRecords:number;
}
export interface AtlasDrug {
  id:string; name:string; label:string; records:number; studies:number; signatures:number; donors:number; evaluableDonors:number;
}
export interface AtlasSignature {
  id:string; source:string; drug:string; cid:string|null; up:number; down:number; genes:number; records:number; studies:number;
}
export interface AtlasDonor {id:string; study:string; drugs:number; drugIds:string[]; evaluatedDrugs:string[]; records:number; evaluable:boolean;
  points:{url:string;type:string;method:string;status:string;drug:string}[]}
export interface AtlasData {
  releaseId:string; checkedOn:string;
  totals:{studies:number; scopedStudies:number; evidenceStudies:number; records:number; drugs:number;
    diseases:number; models:number; signatures:number; donors:number; evaluableDonors:number; genes:number};
  studies:AtlasStudy[]; tissues:AtlasTissue[]; drugs:AtlasDrug[]; signatures:AtlasSignature[]; donors:AtlasDonor[];
  types:{id:string; label:string; records:number; statuses:Record<string,number>}[];
  statuses:Record<string,string>;
}

let response:Promise<AtlasData>|undefined;
let latest:AtlasData|undefined;
function load() {
  response ??= fetch(siteUrl("/api/atlas")).then(async r => {
    if (!r.ok) throw new Error("Atlas unavailable");
    const data:AtlasData = await r.json();
    if (!data.totals || !Array.isArray(data.donors) || !Array.isArray(data.tissues)) throw new Error("Incomplete atlas");
    latest=data;
    return data;
  }).catch(error => {response=undefined; throw error;});
  return response;
}
export function useAtlas() {
  const [data,setData] = useState(latest);
  const [error,setError] = useState(false);
  const [attempt,setAttempt] = useState(0);
  useEffect(() => {
    let active=true;
    setError(false);
    load().then(value => { if (active) setData(value); }).catch(() => { if (active) setError(true); });
    return () => {active=false;};
  }, [attempt]);
  return {data,error,retry:() => setAttempt(n => n+1)};
}
export const donorSearch = (d:AtlasDonor) => "/search?" + new URLSearchParams({study:d.study,donor:d.study+"::"+d.id});
