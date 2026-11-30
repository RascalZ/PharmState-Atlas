import {useChartPalette,type ChartPalette} from "./chartTheme";
import type {EChartsOption} from "echarts";
import {studyName} from "./FigureData";
import {downloadCsv,ToolChart} from "./toolKit";
import {Choice,EmptySelection,Export,HeaderRow,Metrics,Source} from "./EvidenceWidgets";
import {drugName,fmt,finite,unique,type Enrichment,type PathwayData,type Update} from "./evidenceWorkbenchData";

const backgroundName=(s:string)=>s==="full"?"Full ranked gene list":s==="remove_all11_inputs"?"Exclude input genes from all 11 signatures":s;
const methodName=(s:string)=>s==="ucell_signed"?"UCell":s==="bcs"?"Beyondcell":s==="consensus"?"Concordant UCell and Beyondcell groups":s;
const short=(s:string)=>s.replace(/^HALLMARK_/,"").replaceAll("_"," ");
const probability=(n:number|null)=>finite(n)?n===0?"0":n<0.001?n.toExponential(2):fmt(n,4):"—";
function plot(rows:Enrichment[],c:ChartPalette):EChartsOption {
  return {grid:{left:8,right:26,top:8,bottom:28,containLabel:true},tooltip:{trigger:"item",confine:true,renderMode:"richText",formatter:p=>Array.isArray(p)?"":p.name},
    xAxis:{type:"value",axisLabel:{hideOverlap:true},splitLine:{lineStyle:{color:c.grid,type:"dashed"}}},
    yAxis:{type:"category",inverse:true,data:rows.map(r=>short(r.pathway)),axisLabel:{width:138,overflow:"truncate",fontSize:11}},
    series:[{type:"bar",barMaxWidth:14,data:rows.map(r=>({value:r.nes!,pathway:r.pathway,name:r.pathway+"\nNES "+fmt(r.nes,3)+" · family-wide q "+probability(r.qFamily),itemStyle:{color:r.nes!>=0?c.accent:c.copper}}))}]};
}

export default function HistoricalPathways({data,params,update}:{data:PathwayData;params:URLSearchParams;update:Update}) {
  const c=useChartPalette();
  const hist=data.hallmark;
  const study=params.get("study") || "krieger";
  const drug=params.get("drug") || "irinotecan";
  const drugModels=hist.comparisons.filter(c=>c.drug===drug && c.study===study);
  const signature=params.get("signature") || drugModels.find(c=>c.primary)?.signature || drugModels[0]?.signature || "";
  const signed=drugModels.filter(c=>c.signature===signature);
  const method=params.get("hMethod") || signed.find(c=>c.method==="ucell_signed")?.method || signed[0]?.method || "";
  const available=signed.filter(c=>c.method===method);
  const model=params.get("analysis") || available.find(c=>c.family==="primary_U25")?.analysisId || available[0]?.analysisId || "";
  const models=available.filter(c=>c.analysisId===model);
  const background=params.get("background") || models.find(c=>c.background==="remove_all11_inputs")?.background || models[0]?.background || "";
  const comparison=models.find(c=>c.background===background);
  const pathway=params.get("pathway") || "";
  const rows=(comparison?.rows || []).filter(r=>!pathway || r.pathway===pathway);
  const top=rows.filter(r=>finite(r.nes)).sort((a,b)=>Math.abs(b.nes!)-Math.abs(a.nes!)).slice(0,10);
  const id=params.get("geneRow") || pathway;
  const selected=rows.find(r=>r.pathway===id);
  const set=(fields:Record<string,string|null>)=>update({geneRow:null,...fields});
  const reset=()=>set({study:"krieger",drug:null,signature:null,hMethod:null,analysis:null,background:null,pathway:null,donor:null});
  function exportRows() {
    if (!comparison) return;
    downloadCsv("hallmark-"+comparison.analysisId+"-"+background+".csv",["release","study","drug","signature","origin","method","analysis","family","background","scope","pathway","NES","p","q_within","q_family","tested_genes_in_set","ranked_genes","n_donors","status","leading_edge","source","source_row"],
      rows.map(r=>[data.version,study,drug,signature,comparison.origin,method,model,comparison.family,background,pathway?"selected_pathway":"complete_comparison",r.pathway,r.nes,r.p,r.qWithin,r.qFamily,r.nGenes,r.nRankedGenes,comparison.nDonors,r.status,r.leadingEdge.join("|"),hist.source,r.sourceRow]));
  }
  return <>
    <div className="tool-controls">
      <Choice label="Study" value={study} options={["krieger"]} format={studyName} onChange={v=>set({study:v,donor:null,analysis:null,background:null})}/>
      <Choice label="Drug" value={drug} options={unique(hist.comparisons.map(c=>c.drug))} format={drugName} onChange={v=>set({drug:v,signature:null,hMethod:null,analysis:null,background:null})}/>
      <Choice label="Source signature" value={signature} options={unique(drugModels.map(c=>c.signature))} format={id=>[id,drugModels.find(c=>c.signature===id)?.origin].filter(Boolean).join(" · ")} onChange={v=>set({signature:v,hMethod:null,analysis:null,background:null})}/>
      <Choice label="Scoring method" value={method} options={unique(signed.map(c=>c.method))} format={methodName} onChange={v=>set({hMethod:v,analysis:null,background:null})}/>
      <Choice label="Original comparison" value={model} options={unique(available.map(c=>c.analysisId))} format={id=>available.find(c=>c.analysisId===id)?.family || id} onChange={v=>set({analysis:v,background:null})}/>
      <Choice label="Ranked background" value={background} options={unique(models.map(c=>c.background))} format={backgroundName} onChange={v=>set({background:v})}/>
      <Choice label="Pathway" value={pathway} options={["",...(comparison?.rows || []).map(r=>r.pathway)]} format={v=>v?short(v):"All reported pathways"} onChange={v=>set({pathway:v})}/>
    </div>
    {!comparison?<EmptySelection message="No cohort enrichment results are available for this study and signature." reset={reset}/>:<>
      <Metrics list={[["Donors in comparison",comparison.nDonors],["Reported / prespecified pathways",comparison.rows.length+" / 50"],["Pathways shown",rows.length],["Genes in ranked background",comparison.rows[0]?.nRankedGenes??"—"]]}/>
      <p className="eb-note">{methodName(method)} · {comparison.family} · {backgroundName(background)}. NES is the normalized enrichment score for the pooled cohort analysis. {hist.correction}
        {params.get("donor")?" For donor "+params.get("donor")+", individual effects are available in the donor-level analysis.":""}</p>
      {!!comparison.missingPathways.length && <p className="eb-note">Pathways without results in this comparison: {comparison.missingPathways.join(", ")}.</p>}
      {top.length>0 && <><div className="tool-section-head"><h3>{rows.length>10?"Top 10 pathways by absolute NES":"Normalized enrichment scores"}</h3></div>
        <ToolChart label="Normalized enrichment scores for Hallmark pathways" option={plot(top,c)} height={Math.max(120,top.length*26+50)}
          onPick={pt=>{const k=(pt as {pathway?:string})?.pathway;if(k) update({geneRow:k});}}/></>}
      {selected && <div className="eb-detail" aria-live="polite"><strong>{short(selected.pathway)} · NES {fmt(selected.nes)}</strong>
        <p>Leading-edge genes: {selected.leadingEdge.length} · <Source id={comparison.sourceKey || hist.sourceKey}>{hist.source}, row {selected.sourceRow}</Source></p><p className="eb-genes">{selected.leadingEdge.join(" · ")}</p></div>}
      <div className="tool-section-head"><h3>{pathway?"Selected pathway":"All pathway records"}</h3><Export count={rows.length} onClick={exportRows}/></div>
      {rows.length?<div className="tool-scroll" role="region" tabIndex={0} aria-label="Hallmark enrichment results"><table className="tool-table"><HeaderRow columns={["Pathway","NES","P","Within-comparison q","Family-wide q","Genes tested in set","Status"]}/>
        <tbody>{rows.map(r=><tr key={r.pathway} className={r.pathway===id?"eb-active":undefined}><td><button type="button" className="eb-action" onClick={()=>update({geneRow:r.pathway})}>{short(r.pathway)}</button></td>
          <td>{fmt(r.nes)}</td><td>{probability(r.p)}</td><td>{probability(r.qWithin)}</td><td>{probability(r.qFamily)}</td><td>{r.nGenes??"—"}</td><td>{r.status==="tested"?"Tested":r.status}</td></tr>)}</tbody></table></div>:<EmptySelection message="No results match this selection." reset={()=>set({pathway:null})}/>}
      {hist.untested.some(r=>r.drug===drug) && <details><summary>Comparisons on hold for this drug</summary><ul className="eb-genes">{hist.untested.filter(r=>r.drug===drug).map(r=><li key={r.analysisId}>{r.analysisId} · {r.status} · model table, row {r.sourceRow}</li>)}</ul></details>}
    </>}
  </>;
}

