import {lazy,useEffect,useRef,useState} from "react";
import {useLocation,useParams,useSearchParams} from "react-router-dom";
import {siteUrl} from "./siteUrl";
import {NotFound} from "./App";
import {setPageTitle} from "./brand";
import {PointDetails} from "./FigureDetails";
import {studyName,donorName,type FigureResponse,type Metric,type Panel} from "./FigureData";
import {toolCatalog,datasetUrl,type PanelToolKey} from "./toolLinks";
import {ToolNavigation} from "./ToolNavigation";
import {ToolDrugScope} from "./ToolDrugScope";
import EvidenceWorkbench from "./EvidenceWorkbench";
import type {ToolProps} from "./toolKit";
import CycleTool from "./CycleTool";
import MatchedTool from "./MatchedTool";
import JointLowTool, {jointLowSelection} from "./JointLowTool";
import "./Figures.css";
import "./tools.css";

const SignatureOverlapTool = lazy(() => import("./SignatureOverlapTool"));

const components={ "cycle-rna":CycleTool, "matched-sets":MatchedTool, "joint-low":JointLowTool };
const cache=new Map<Panel,Promise<FigureResponse>>();
function loadPanel(panel:Panel) {
  const found=cache.get(panel);
  if (found) return found;
  const promise=fetch(siteUrl(datasetUrl(panel))).then(async response=>{
    if (!response.ok) throw new Error("Could not load the data.");
    const data:FigureResponse=await response.json();
    if (data.panel!==panel || !Array.isArray(data.rows) || data.rows.length!==data.source.rowCount) throw new Error("The dataset is incomplete.");
    return data;
  }).catch(err=>{cache.delete(panel);throw err;});
  cache.set(panel,promise);
  return promise;
}
const modes:Record<PanelToolKey,Panel[]>={"cycle-rna":["1A","1C"],"matched-sets":["1B"],"joint-low":["2"]};
function Workspace({tool}:{tool:PanelToolKey}) {
  const [params,setParams]=useSearchParams();
  const location=useLocation();
  const [state,setState]=useState<{tool:PanelToolKey; datasets?:ToolProps["datasets"]; error?:boolean}>();
  const [attempt,setAttempt]=useState(0);
  const trigger=useRef<HTMLElement|null>(null);
  const detailsRef=useRef<HTMLDialogElement>(null);
  const [compact,setCompact]=useState(()=>window.matchMedia("(max-width:960px)").matches);
  const meta=toolCatalog[tool], Component=components[tool];
  const study=params.get("study") ?? "";
  const datasets=state?.tool===tool ? state.datasets : undefined;
  const activePanel:Panel=tool==="cycle-rna" ? (params.get("mode")==="paired" ? "1C" : "1A") : tool==="matched-sets" ? "1B" : "2";
  const selectedData=datasets?.[activePanel];
  const studyChoices=selectedData?.studies ?? [];
  const jointSelection=activePanel==="2" && selectedData && params.has("point") ? jointLowSelection(selectedData.rows,study,params) : undefined;
  const row=activePanel==="2" ? jointSelection?.row : selectedData?.rows.find(r=>r.sourceRow===Number(params.get("point")) && (!study || r.studySlug===study));
  const metric=params.get("metric") as Metric|undefined;
  const requestedDonor=params.get("donor");
  const requestedRecord=requestedDonor && selectedData?.rows.find(r=>r.studySlug===study && donorName(r.donor)===requestedDonor);
  useEffect(()=>{setPageTitle(meta.name+" · Tools");},[meta]);
  useEffect(()=>{
    let current=true;
    Promise.all(modes[tool].map(loadPanel)).then(values=>{
      if (current) setState({tool,datasets:Object.fromEntries(values.map(d=>[d.panel,d]))});
    }).catch(()=>{if(current) setState({tool,error:true});});
    return ()=>{current=false;};
  },[tool,attempt]);
  useEffect(()=>{
    const mq=window.matchMedia("(max-width:960px)");
    const changed=()=>setCompact(mq.matches);
    mq.addEventListener("change",changed);
    return ()=>mq.removeEventListener("change",changed);
  },[]);
  useEffect(()=>{
    const dialog=detailsRef.current;
    if (!dialog || !row) return;
    if (compact) dialog.showModal(); else dialog.show();
    return ()=>dialog.close();
  },[compact,row]);

  function apply(fields:Record<string,string>, record:boolean) {
    const next=new URLSearchParams(params);
    if ("study" in fields || "point" in fields) next.delete("donor");
    if (!record) { next.delete("point"); next.delete("metric"); }
    if (fields.mode==="paired" && study && datasets?.["1C"] && !datasets["1C"].studies.includes(study)) next.delete("study");
    for (const [key,value] of Object.entries(fields)) { if(value) next.set(key,value); else next.delete(key); }
    setParams(next,{replace:true,preventScrollReset:true,state:location.state});
  }
  function select(panel:Panel, point:number, which?:Metric) {
    if (!row) trigger.current=document.activeElement instanceof HTMLElement ? document.activeElement : null;
    if (!datasets?.[panel]?.rows.some(r=>r.sourceRow===point && (!study || r.studySlug===study))) return;
    apply({point:String(point),metric:which??"",...(tool==="cycle-rna"?{mode:panel==="1C"?"paired":""}:{})},true);
  }
  function close(){
    apply({point:"",metric:""},true);
    requestAnimationFrame(()=>{if (trigger.current?.isConnected) trigger.current.focus({preventScroll:true});});
  }
  return <article className="shell tools-page">
    <ToolNavigation tool={tool} study={row?.studySlug || study} donor={row?.donor} drug={tool==="joint-low"?"oxaliplatin":"irinotecan"} signature={tool==="joint-low"?"sig-21426":"sig-20898"}/>
    <div className="tool-heading"><div><ToolDrugScope tool={tool}/><h2>{meta.question}</h2></div>
      <label>Study<select aria-label="Study selection" value={study} onChange={e=>apply({study:e.target.value},false)}>
        <option value="">All studies</option>{study && !studyChoices.includes(study) && <option value={study}>{studyName(study)}</option>}
        {studyChoices.map(s=><option key={s} value={s}>{studyName(s)}</option>)}</select></label>
    </div>
    {requestedDonor && selectedData && <div className="tool-controls">Donor {requestedDonor}
      {requestedRecord ? <button type="button" className="outline" onClick={()=>select(activePanel,requestedRecord.sourceRow)}>View donor record</button> : <span>This comparison has no record for the selected donor.</span>}
      <button type="button" className="outline" onClick={()=>apply({donor:""},false)}>Clear donor filter</button></div>}
    {!datasets ? <div className="tool-load" role="status">{state?.tool===tool && state.error?
      <>Could not load the analysis data. <button type="button" className="outline" onClick={()=>{setState(undefined);setAttempt(n=>n+1);}}>Retry</button></>:"Loading data…"}</div>
      : study && !studyChoices.includes(study) ? <div className="tool-load" role="status">This readout is unavailable for the selected study. <button className="outline" onClick={()=>apply({study:""},false)}>View all studies</button></div>
      : <div className={"tool-workspace"+(row&&!compact?" has-selection":"")}>
          <div className="tool-output"><Component datasets={datasets} study={study} params={params} update={fields=>apply(fields,false)} select={select}/></div>
          {row && selectedData && <dialog ref={detailsRef} className="tool-detail" aria-label="Selected record" onCancel={e=>{e.preventDefault();close();}}
            onKeyDown={e=>{if(e.key==="Escape"&&!compact){e.preventDefault();close();}}}>
            {jointSelection && params.get("method")==="paired" && <div className="tool-detail-method" role="group" aria-label="Scoring records for the selected donor">
              {(["UCell","Beyondcell"] as const).map(method=>{
                const record=jointSelection.byMethod[method];
                return <button key={method} disabled={!record} type="button" aria-pressed={row.method===method}
                  onClick={()=>{if(record) select("2",record.sourceRow);}}>{method}</button>;
              })}
            </div>}
            <PointDetails panel={activePanel} row={row} source={selectedData.source} metric={metric}
              reference={activePanel==="1B" && row.kind==="control"?selectedData.rows.find(r=>r.studySlug===row.studySlug&&r.kind==="real"):undefined}
              onPick={p=>select(activePanel,p.row,p.metric)} onClose={close}/>
          </dialog>}
        </div>}
  </article>;
}

export default function Tools() {
  const {tool="cycle-rna"}=useParams();
  if (tool==="signature-overlap") return <SignatureOverlapTool/>;
  if (tool==="pathways" || tool==="paired-response") return <EvidenceWorkbench key={tool} tool={tool}/>;
  return Object.hasOwn(modes,tool) ? <Workspace tool={tool as PanelToolKey}/> : <NotFound/>;
}

