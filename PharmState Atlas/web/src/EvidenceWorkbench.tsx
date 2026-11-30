import {useEffect} from "react";
import {setPageTitle} from "./brand";
import {toolCatalog,type EvidenceToolKey} from "./toolLinks";
import {ToolNavigation} from "./ToolNavigation";
import {useSnapshot,useToolQuery} from "./evidenceWorkbenchData";
import PathwaysTool from "./PathwaysTool";
import PairedResponseTool from "./PairedResponseTool";
import "./evidence-workbench.css";

export default function EvidenceWorkbench({tool}:{tool:EvidenceToolKey}) {
  const {data,error,retry}=useSnapshot(tool);
  const {params,update}=useToolQuery();
  const title=toolCatalog[tool];
  const matrix=tool==="paired-response" && params.get("view")==="matrix";
  let question:string=title.question;
  if (matrix) {
    question="How did each culture line respond to each drug?";
  }
  const study=(matrix && params.get("matrixStudy")) || params.get("study") || "krieger";
  const drug=matrix ? params.get("matrixSelectedDrug") || params.get("matrixDrug") || undefined : params.get("drug") || "irinotecan";
  const scopeDonor=params.get("donor") || params.get("selectedDonor");
  const matrixDonor=params.get("matrixDonor") ?? (!params.has("matrixStudy") ? params.get("donor") : null);
  const donor=matrix ? (matrixDonor==="all"?null:matrixDonor) : scopeDonor;
  const signature=matrix ? undefined : params.get("signature") || (drug==="irinotecan"?"sig-20898":undefined);
  if (tool==="pathways" && params.get("model")==="compare" && params.get("view")==="case") {
    question="How does cell-cycle adjustment change the DNA repair contrast?";
  }
  useEffect(()=>setPageTitle(title.name+" · Tools"),[title]);
  return <article className="shell tools-page evidence-workbench">
    <ToolNavigation tool={tool} study={study} donor={donor} drug={drug} signature={signature}/>
    <div className="tool-heading"><div><h2>{question}</h2></div></div>
    {!data ? <div role="status" className="tool-load">{error?<>Data could not be loaded. <button className="outline" onClick={retry}>Reload</button></>:"Loading analysis data…"}</div>
      : <>{tool==="pathways" && "hallmark" in data ? <PathwaysTool data={data} params={params} update={update}/>
        : "series" in data ? <PairedResponseTool data={data} params={params} update={update}/> : null}
      <p className="eb-version">Data version {data.version} · local preview</p></>}
  </article>;
}

