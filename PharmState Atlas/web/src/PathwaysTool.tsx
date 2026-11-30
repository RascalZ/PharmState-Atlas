import {useChartPalette,type ChartPalette} from "./chartTheme";
import {Link} from "react-router-dom";
import type {EChartsOption} from "echarts";
import {studyName} from "./FigureData";
import {ToolChart,downloadCsv} from "./toolKit";
import {Choice,EmptySelection,Export,HeaderRow,Metrics,Source} from "./EvidenceWidgets";
import {finite,fmt,range,unique,supportReason,type CaseDonor,type PathwayData,type Update} from "./evidenceWorkbenchData";
import HistoricalPathways from "./HistoricalPathways";
import RepairModelComparison from "./RepairModelComparison";

const models:Record<string,string>={depth:"Depth only",depth_cycle:"Depth + cell cycle",compare:"Compare models"};
const panels:Record<string,string>={primary:"Overlap removed",full:"All measured genes",common:"Shared across cohorts"};
const studies=["krieger","gse294559"];
const caseUnit="high minus low mean log1p(CP10k)";

function donorChart(rows:CaseDonor[],selected:string|null,c:ChartPalette):EChartsOption {
  const ordered=Array.from(rows).sort((a,b)=>(a.effect??0)-(b.effect??0));
  return {grid:{top:9,bottom:35,left:5,right:25,containLabel:true},
    tooltip:{trigger:"item",renderMode:"richText",confine:true,formatter:p=>Array.isArray(p)?"":p.name},
    yAxis:{type:"category",data:ordered.map(r=>r.donor),axisLabel:{interval:0}},
    xAxis:{type:"value",splitNumber:5,axisLabel:{hideOverlap:true},splitLine:{lineStyle:{type:"dashed",color:c.grid}}},
    series:[{type:"scatter",symbolSize:11,data:ordered.filter(r=>finite(r.effect)).map(r=>({value:[r.effect!,r.donor],donor:r.donor,
      name:r.donor+" · "+fmt(r.effect,5)+"\nHigh / low "+r.high_n+" / "+r.low_n,
      itemStyle:{color:r.effect!>=0?c.accent:c.copper,borderWidth:r.donor===selected?2:0,borderColor:c.ink}})),
      markLine:{silent:true,symbol:"none",label:{show:false},lineStyle:{color:c.axis},data:[{xAxis:0}]}}]};
}

function RepairCase({data,params,update}:{data:PathwayData;params:URLSearchParams;update:Update}) {
  const c=useChartPalette();
  const analysis=data.case;
  const study=params.get("study") || "krieger", model=params.get("model") || "depth_cycle", geneset=params.get("geneset") || "primary";
  const donors=analysis.donors.filter(r=>r.study===study && r.geneset===geneset && (r.model===model || model==="compare" && (r.model==="depth" || r.model==="depth_cycle")));
  const donor=params.get("donor") || "";
  const selectedId=params.get("selectedDonor");
  const visible=donors.filter(r=>!donor || r.donor===donor);
  const selected=visible.find(r=>r.donor===selectedId);
  const summary=analysis.summaries.find(s=>s.study===study && s.model===model && s.geneset===geneset);
  const otherRows=analysis.donors.filter(r=>r.study===study && r.model===(model==="depth_cycle"?"depth":"depth_cycle") && r.geneset===geneset);
  const genes=analysis.genes.filter(g=>g.study===study);
  const included=genes.filter(g=>g[geneset as "primary"|"full"|"common"]===true).map(g=>g.gene);
  const overlap=genes.filter(g=>g.in_signature || g.in_cycle);
  const reset=()=>update({study:null,donor:null,selectedDonor:null,selectedUnit:null,model:null,geneset:null,drug:null,signature:null});
  const change=(fields:Record<string,string|null>)=>update({selectedDonor:null,selectedUnit:null,...fields});
  const pairUrl=(d:string)=>"/tools/paired-response?"+new URLSearchParams({study,drug:"irinotecan",signature:"sig-20898",donor:d,predictor:"repair_depth_cycle"});
  function exportResults() {
    downloadCsv("dna-repair-"+study+"-"+geneset+"-"+model+".csv",
      ["release","drug","signature","pathway","scope","study","donor","culture","gene_set","model","n_high","n_low","genes","effect","unit","status","reason","study_registered","study_eligible","study_mean","study_ci_low","study_ci_high","source_row"],
      visible.map(r=>[data.version,"irinotecan","sig-20898","HALLMARK_DNA_REPAIR",donor?"donor_subset":"complete_series",r.study,r.donor,r.unit,r.geneset,r.model,r.high_n,r.low_n,r.n_genes,r.effect,caseUnit,r.status,r.reason,summary?.n_registered??null,summary?.n_eligible??null,summary?.mean??null,summary?.ci_low??null,summary?.ci_high??null,r.sourceRow??null]));
  }
  if (analysis.status!=="available") return <EmptySelection message={analysis.note || "Donor estimates for the DNA repair analysis are unavailable in this version."}/>;
  return <>
    <div className="tool-controls">
      <Choice label="Study" value={study} options={studies} format={studyName} onChange={v=>change({study:v,donor:null})}/>
      <Choice label="Gene set" value={geneset} options={Object.keys(panels)} format={k=>panels[k]||k} onChange={v=>change({geneset:v})}/>
      <Choice label="Model" value={model} options={Object.keys(models)} format={k=>models[k]||k} onChange={v=>change({model:v})}/>
      <Choice label="Donor" value={donor} options={["",...unique(donors.map(r=>r.donor))]} format={v=>v || "All donors"} onChange={v=>change({donor:v})}/>
    </div>
    {model==="compare" ? <RepairModelComparison rows={visible} version={data.version} study={study} geneset={geneset} donor={donor}
      selectedDonor={selectedId} selectedUnit={params.get("selectedUnit")} update={update} clear={donor?()=>change({donor:null}):reset}/>
    : !summary || !donors.length ? <EmptySelection message="No DNA repair expression comparison was registered for this study and model." reset={reset}/> : <>
      <div className="tool-section-head"><h3>Irinotecan · GDSC sig-20898 · HALLMARK_DNA_REPAIR</h3></div>
      <Metrics list={[
        ["Eligible / registered donors",summary.n_eligible+" / "+summary.n_registered],
        ["Donor-weighted mean difference",fmt(summary.mean,4)],["Descriptive 95% interval",range(summary.ci_low,summary.ci_high)],
        ["Leave-one-donor-out mean range",range(summary.loo_min,summary.loo_max)]
      ]}/>
      <p className="eb-note">Expression difference: {caseUnit}. {summary.n_positive} eligible donors had positive differences. Both models use the same cells within common support. {geneset==="primary" && "The readout excludes genes in the drug signature or the cell-cycle set."}</p>
      <details><summary>Gene coverage and overlap ({included.length} members in selected set)</summary>
        <p className="eb-genes">{included.join(" · ") || "No measured members"}</p>
        <p className="eb-note">Original set members overlapping the drug signature: {genes.filter(g=>g.in_signature).length}. Overlapping the cell-cycle set: {genes.filter(g=>g.in_cycle).length}. Overlapping either set: {overlap.length}. {analysis.sourceKeys?.genes && <Source id={analysis.sourceKeys.genes}>Download gene-level coverage</Source>}</p>
      </details>
      <div className="tool-section-head"><h3>{donor?"Donor subset · "+donor:"Expression difference by donor"}</h3><Export count={visible.length} onClick={exportResults}/></div>
      {!visible.length?<EmptySelection message="No comparison was registered for this donor." reset={()=>change({donor:null})}/>:<>
        {visible.some(r=>finite(r.effect)) && <><ToolChart label="DNA repair expression difference by donor" option={donorChart(visible,selectedId,c)} height={Math.max(110,visible.length*25+58)}
          onPick={point=>{const id=(point as {donor?:string})?.donor;if (id) update({selectedDonor:id});}}/><p className="eb-caption">{caseUnit}</p></>}
        {selected && <div className="eb-detail" aria-live="polite"><strong>Donor {selected.donor} · {selected.unit}</strong><p>High group {selected.high_n}, low group {selected.low_n}, measured genes {selected.n_genes}. Expression difference {fmt(selected.effect,5)}. {supportReason(selected.reason)}</p>
          {study==="krieger" && <Link to={pairUrl(selected.donor)}>View irinotecan proliferation-inhibition AUC for this line</Link>}
          {selected.sourceRow!=null && <p><Source id={selected.sourceKey}>Donor-level source, row {selected.sourceRow}</Source></p>}</div>}
        <div className="tool-scroll" tabIndex={0} role="region" aria-label="Pathway expression comparisons by donor"><table className="tool-table">
          <HeaderRow columns={["Donor","Culture unit","High / low groups","Measured genes","Depth-adjusted","Cycle- and depth-adjusted","Estimate status"]}/>
          <tbody>{visible.map(r=>{const other=otherRows.find(o=>o.donor===r.donor && o.unit===r.unit);
            return <tr key={r.donor+"-"+r.unit} className={r.donor===selectedId?"eb-active":undefined}><td><button className="eb-action" type="button" onClick={()=>update({selectedDonor:r.donor})}>{r.donor}</button></td>
              <td>{r.unit}</td><td>{r.high_n} / {r.low_n}</td><td>{r.n_genes}</td><td>{fmt(model==="depth"?r.effect:other?.effect,5)}</td>
              <td>{fmt(model==="depth_cycle"?r.effect:other?.effect,5)}</td><td>{finite(r.effect)?"Estimated":supportReason(r.reason) || r.status}</td></tr>;})}</tbody></table></div>
      </>}
      {model==="depth_cycle" && geneset==="primary" && <details><summary>Matched signature controls for this cohort</summary>
        {(analysis.controls || []).filter(c=>c.study===study).length ? <>
          <p className="eb-note">Fixed-member controls share no input genes with the primary readout. Symmetric overlap removal uses the same remaining readout genes for each control and its paired observed groups. The denominator counts controls with complete data for all eligible donors.</p>
          <div className="tool-scroll"><table className="tool-table"><HeaderRow columns={["Reference definition","Matched / planned","Met gene criteria","Complete donor coverage","At or above observed effect","Add-one upper-tail fraction"]}/>
            <tbody>{analysis.controls!.filter(c=>c.study===study).map(c=><tr key={c.reference}><th scope="row">{c.reference==="fixed"?"Fixed members":"Symmetric overlap removal"}</th><td>{c.match_pass} / {c.planned}</td><td>{c.member_qualified}</td><td>{c.complete}{c.limited?" (limited reference)":""}</td><td>{c.ge??"—"}</td><td>{fmt(c.smoothed_upper,4)}</td></tr>)}</tbody></table></div>
          <p className="eb-note"><Source id={analysis.sourceKeys?.controls}>Download control summary</Source></p>
        </>:<p className="eb-note">Matched controls are unavailable for this cohort in this version.</p>}
      </details>}
    </>}
  </>;
}

export default function PathwaysTool({data,params,update}:{data:PathwayData;params:URLSearchParams;update:Update}) {
  const drug=params.get("drug"), signature=params.get("signature");
  const view=params.get("view") || (drug && drug!=="irinotecan" || signature && signature!=="sig-20898" || data.case.status!=="available"?"hallmark":"case");
  return <>
    <div className="eb-mode" role="group" aria-label="Pathway analysis">
      <button type="button" aria-pressed={view==="case"} onClick={()=>update({view:"case",drug:"irinotecan",signature:"sig-20898",selectedDonor:null})}>DNA repair expression by donor</button>
      <button type="button" aria-pressed={view==="hallmark"} onClick={()=>update({view:"hallmark",selectedDonor:null})}>Archived Hallmark enrichment</button>
    </div>
    {view==="hallmark"?<HistoricalPathways data={data} params={params} update={update}/>:<RepairCase data={data} params={params} update={update}/>}
  </>;
}

