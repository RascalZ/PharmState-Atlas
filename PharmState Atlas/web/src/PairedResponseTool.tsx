import {useChartPalette,type ChartPalette} from "./chartTheme";
import {Link} from "react-router-dom";
import type {EChartsOption} from "echarts";
import {studyName} from "./FigureData";
import {ToolChart,downloadCsv} from "./toolKit";
import {Choice,EmptySelection,Export,HeaderRow,Metrics,Source} from "./EvidenceWidgets";
import CultureResponseMatrix from "./CultureResponseMatrix";
import {drugName,finite,fmt,range,unique,textValue,supportReason,type PairedData,type PairPoint,type PairSeries,type Update} from "./evidenceWorkbenchData";

function pairedPlot(series:PairSeries,points:PairPoint[],selectedLine:string|null,c:ChartPalette):EChartsOption {
  const dots=points.filter(p=>finite(p.x)&&finite(p.y)).map(p=>({
    value:[p.x!,p.y!],name:p.line+" · "+p.donor+"\n"+series.predictorLabel+"  "+fmt(p.x,4)+"\n"+series.endpointLabel+"  "+(p.censored?"> ":"")+fmt(p.y,4),
    line:p.line,donor:p.donor,symbol:p.censored?"triangle":"circle",symbolSize:p.line===selectedLine?15:10,
    itemStyle:{color:p.censored?c.copper:c.accent,borderColor:p.line===selectedLine?c.ink:c.sheet,borderWidth:p.line===selectedLine?2:1}
  }));
  return {grid:{top:15,bottom:30,left:10,right:26,containLabel:true},
    tooltip:{trigger:"item",renderMode:"richText",confine:true,formatter:p=>Array.isArray(p)?"":p.name},
    xAxis:{type:"value",scale:true,splitNumber:5,axisLabel:{hideOverlap:true},splitLine:{lineStyle:{type:"dashed",color:c.grid}}},
    yAxis:{type:"value",scale:true,splitNumber:5,axisLabel:{hideOverlap:true},splitLine:{lineStyle:{type:"dashed",color:c.grid}}},
    series:[{type:"scatter",data:dots}]};
}

type ResponseProps = {data:PairedData;params:URLSearchParams;update:Update};
export default function PairedResponseTool(props:ResponseProps) {
  const matrix = props.params.get("view") === "matrix";
  return <>
    <div className="eb-mode" role="group" aria-label="Drug response view">
      <button type="button" aria-pressed={!matrix} onClick={()=>props.update({view:null})}>Single-drug pairing</button>
      <button type="button" aria-pressed={matrix} onClick={()=>props.update({view:"matrix"})}>Culture × drug matrix</button>
    </div>
    {matrix ? <CultureResponseMatrix {...props}/> : <SingleDrugPairing {...props}/>}
  </>;
}

function SingleDrugPairing({data,params,update}:ResponseProps) {
  const c=useChartPalette();
  const study=params.get("study") || "krieger";
  const studied=data.series.filter(s=>s.study===study);
  const drug=params.get("drug") || (studied.some(s=>s.drug==="irinotecan")?"irinotecan":studied[0]?.drug || "");
  const drugSeries=studied.filter(s=>s.drug===drug);
  const signature=params.get("signature") || drugSeries.find(s=>s.primary)?.signature || drugSeries[0]?.signature || "";
  const signed=drugSeries.filter(s=>s.signature===signature);
  const predictor=params.get("predictor") || signed.find(s=>s.predictor==="ucell_signed")?.predictor || signed[0]?.predictor || "";
  const byPredictor=signed.filter(s=>s.predictor===predictor);
  const endpoint=params.get("endpoint") || byPredictor.find(s=>s.endpoint==="proliferation_inhibition_AUC")?.endpoint || byPredictor[0]?.endpoint || "";
  const selected=byPredictor.find(s=>s.endpoint===endpoint);
  const donors=unique((selected?.points || []).map(p=>p.donor));
  const donor=params.get("donor") || "";
  const visible=(selected?.points || []).filter(p=>!donor || p.donor===donor);
  const selectedLine=params.get("line");
  const point=visible.find(p=>p.line===selectedLine);
  const set=(fields:Record<string,string|null>)=>update({line:null,selectedDonor:null,...fields});
  const reset=()=>set({study:null,drug:null,signature:null,predictor:null,endpoint:null,donor:null});
  function exportPairs(){
    if (!selected) return;
    downloadCsv("paired-"+study+"-"+drug+"-"+signature+"-"+predictor+"-"+endpoint+".csv",
      ["release","study","drug","signature","signature_source","predictor","endpoint","y_unit","effect_direction","exposure","registered_lines","scope","line","donor","x","y_or_lower_bound","right_censored","measurement_source","measurement_source_row","author_rows","predictor_source","predictor_source_row"],
      visible.map(p=>[data.version,study,drug,signature,selected.origin,predictor,endpoint,selected.unit,selected.direction,selected.exposure,selected.registered,donor?"donor_subset":"complete_series",p.line,p.donor,p.x,p.y,Number(p.censored),p.source,p.sourceRow,String(p.authorRows),p.scoreSource,p.scoreRow]));
  }
  return <>
    <div className="tool-controls">
      <Choice label="Study" options={unique(data.series.map(s=>s.study))} value={study} format={studyName} onChange={v=>set({study:v,drug:null,signature:null,predictor:null,endpoint:null,donor:null})}/>
      <Choice label="Drug" options={unique(studied.map(s=>s.drug))} value={drug} format={drugName} onChange={v=>set({drug:v,signature:null,predictor:null,endpoint:null})}/>
      <Choice label="Source signature" options={unique(drugSeries.map(s=>s.signature))} value={signature} format={id=>{const s=drugSeries.find(item=>item.signature===id);return s?id+" · "+s.origin+(s.primary?" · primary signature":""):id;}} onChange={v=>set({signature:v,predictor:null,endpoint:null})}/>
      <Choice label="Expression readout" options={unique(signed.map(s=>s.predictor))} value={predictor} format={key=>signed.find(s=>s.predictor===key)?.predictorLabel || key} onChange={v=>set({predictor:v,endpoint:null})}/>
      <Choice label="Measured endpoint" options={unique(byPredictor.map(s=>s.endpoint))} value={endpoint} format={key=>byPredictor.find(s=>s.endpoint===key)?.endpointLabel || key} onChange={v=>set({endpoint:v})}/>
      <Choice label="Donor" options={["",...unique([...donors,...(selected?.excluded || []).map(r=>r.donor)])]} value={donor} format={d=>d || "All donors"} onChange={v=>set({donor:v})}/>
    </div>
    {!selected ? <EmptySelection message="No same-line measurements are available for this study, drug, and signature." reset={reset}/> : <>
      <div className="tool-section-head"><h3>Full comparison · {studyName(study)} · {drugName(drug)}</h3></div>
      <Metrics list={[
        ["Paired / registered lines",unique(selected.points.filter(p=>finite(p.x)&&finite(p.y)).map(p=>p.line)).length+" / "+selected.registered],
        ["Paired donors",donors.length],["Spearman ρ",fmt(selected.rho)],
        ["Descriptive 95% interval",selected.ci?range(...selected.ci):"—"]
      ]}/>
      <p className="eb-note">{selected.exposure} · {selected.direction}. {selected.summaryNote}</p>
      {!!selected.excluded?.length && <details open={donor && selected.excluded.some(r=>r.donor===donor)?true:undefined}><summary>{selected.excluded.length} lines lack a paired expression readout</summary>
        <ul>{selected.excluded.map(r=><li key={r.line}>{r.line} ({r.donor}) · {supportReason(r.reason)} · <Source id={selected.registrationSourceKey}>Registry row {r.sourceRow}</Source></li>)}</ul></details>}
      <div className="tool-section-head"><h3>{donor?"Donor subset · "+donor:"All paired lines"}</h3><Export count={visible.length} onClick={exportPairs}/></div>
      {!visible.length ? <EmptySelection message="No paired lines match this selection." reset={()=>set({donor:null})}/> : <>
        <p className="eb-note">Y axis: {selected.endpointLabel} ({selected.unit}). Each point represents one culture line. {visible.some(p=>p.censored)?"Triangles mark right-censored measurements at the reported lower bound.":""}</p>
        <ToolChart label={selected.predictorLabel+" versus "+selected.endpointLabel+" across matched lines"} option={pairedPlot(selected,visible,selectedLine,c)}
          onPick={data=>{const picked=data as {line?:string;donor?:string};if (picked?.line && picked.donor) update({line:picked.line,selectedDonor:picked.donor});}}/>
        <p className="eb-caption">X axis · {selected.predictorLabel}</p>
        {point && <div className="eb-detail" aria-live="polite"><strong>{point.line} · donor {point.donor}</strong>
          <p>{selected.predictorLabel} {fmt(point.x,5)}, {selected.endpointLabel} {point.censored?"> ":""}{fmt(point.y,5)} {selected.unit}</p>
          <p>Expression source: <Source id={point.scoreSourceKey}>{point.scoreSource}</Source>, row {point.scoreRow}. Response source: <Source id={point.sourceKey}>{point.source}</Source>, row {point.sourceRow}. Author record: {textValue(point.authorRows)}.</p>
          {study==="krieger" && <Link to={"/tools/pathways?"+new URLSearchParams({study,drug,signature,donor:point.donor})}>View pathway evidence for this donor</Link>}
        </div>}
        <div className="tool-scroll" tabIndex={0} role="region" aria-label="Paired measurements from the same line"><table className="tool-table">
          <HeaderRow columns={["Culture line","Study-specific donor",selected.predictorLabel,selected.endpointLabel+" ("+selected.unit+")","Expression source row","Response source row"]}/>
          <tbody>{visible.map(p=><tr key={p.line} className={p.line===selectedLine?"eb-active":undefined}>
            <td><button className="eb-action" type="button" onClick={()=>update({line:p.line,selectedDonor:p.donor})}>{p.line}</button></td><td>{p.donor}</td>
            <td>{fmt(p.x,5)}</td><td>{p.censored?"> ":""}{fmt(p.y,5)}</td><td><Source id={p.scoreSourceKey}>{p.scoreRow}</Source></td><td><Source id={p.sourceKey}>{p.sourceRow}</Source></td></tr>)}</tbody></table></div>
      </>}
    </>}
  </>;
}

