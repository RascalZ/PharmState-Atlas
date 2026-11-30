import {useChartPalette,type ChartPalette} from "./chartTheme";
import {useMemo} from "react";
import type {EChartsCoreOption} from "echarts/core";
import {Download} from "lucide-react";
import {donorName, pretty, studyName} from "./FigureData";
import {analyzeCycle, cycleStatusLabels, type CycleMode} from "./cycleAnalysis";
import {downloadCsv, ToolChart, type ToolProps} from "./toolKit";
import "./cycle-tool.css";

const minSupports = [0,100,250,500,1000];
const cutoffs = [0,0.05,0.10,0.20];
const rnaUnit = "mean log1p(CP10k)";
const atacUnit = "chromVAR Z";
type Analysis = ReturnType<typeof analyzeCycle>;
type CyclePoint = {value:(number|string)[]; sourceRow?:number; labelText:string};

function parseChoice(value:string|null, choices:number[]) {
  const number = Number(value);
  return choices.includes(number) ? number : choices[0];
}
function dotChart(result:Analysis, mode:CycleMode, cutoff:number, selected:number, c:ChartPalette):EChartsCoreOption {
  const paired = mode === "paired";
  const points = result.included.map(({row,rna,atac}) => ({
    value:[rna!, paired ? atac! : studyName(row.studySlug)], sourceRow:row.sourceRow,
    labelText:[studyName(row.studySlug) + " · " + donorName(row.donor), "RNA contrast  " + pretty(rna),
      ...(paired ? ["ATAC contrast  " + pretty(atac)] : []), "High / low groups  " + row.highN + " / " + row.lowN].join("\n"),
    symbolSize:row.sourceRow === selected ? 14 : 9,
    itemStyle:row.sourceRow === selected ? {color:c.copper,borderColor:c.ink,borderWidth:2} : {color:c.accent,opacity:.74}
  }));
  const medians = result.studies.flatMap(s => s.rna == null ? [] : [{
    value:[s.rna,studyName(s.slug)], labelText:studyName(s.slug)+" · median donor contrast  "+pretty(s.rna)
  }]);
  const axis = {axisLabel:{color:c.muted,fontSize:11}, axisLine:{lineStyle:{color:c.axis}},
    splitLine:{lineStyle:{color:c.grid}}};
  const zeroLine = {silent:true,animation:false,symbol:"none",label:{show:false},lineStyle:{type:"dashed",width:1,color:c.axis}};
  return {
    animation:false,
    grid:{left:paired?58:102,right:24,top:paired?31:10,bottom:50},
    tooltip:{trigger:"item",renderMode:"richText",confine:true,formatter:(p:{data:CyclePoint})=>p.data?.labelText??""},
    xAxis:{...axis,type:"value",name:"Cell-cycle RNA contrast · "+rnaUnit,nameLocation:"middle",nameGap:30},
    yAxis:paired ? {...axis,type:"value",name:"Accessibility contrast · "+atacUnit,nameLocation:"end",nameGap:11,nameTextStyle:{align:"left"}}
      : {...axis,type:"category",data:result.studies.map(s=>studyName(s.slug)),inverse:true,axisTick:{show:false}},
    series:[{name:"Donor",type:"scatter",data:points,
      markLine:{...zeroLine,data:paired ? [{xAxis:0},{yAxis:0}] : [{xAxis:cutoff}]}},
      ...(!paired ? [{name:"median donor contrast",type:"scatter",symbol:"diamond",symbolSize:13,
        itemStyle:{color:c.copper,borderColor:c.sheet,borderWidth:1.2},data:medians,z:1}] : [])]
  };
}

function exportStudyRows(result:Analysis, release:string, mode:CycleMode, minN:number, cutoff:number) {
  const paired = mode === "paired";
  const headers = ["release","study","included_donors","source_donors","minimum_observations_per_group","median_rna_delta_log1p_cp10k",
    ...(paired ? ["median_atac_delta_chromvar_z","same_direction","opposite_direction","either_zero"] :
      ["rna_cutoff_log1p_cp10k","above_cutoff","positive","negative","zero"])];
  downloadCsv("cycle-"+mode+"-study-summary.csv",headers,result.studies.map(s=>[
    release,studyName(s.slug),s.n,s.total,minN,s.rna,...(paired ? [s.atac,s.same,s.opposite,s.neutral] : [cutoff,s.above,s.positive,s.negative,s.zero])
  ]));
}

export default function CycleTool({datasets,study,params,update,select}:ToolProps) {
  const c=useChartPalette();
  const mode:CycleMode = params.get("mode") === "paired" ? "paired" : "rna";
  const paired = mode === "paired";
  const panel = paired ? "1C" : "1A";
  const data = datasets[panel];
  const minN = parseChoice(params.get("minN"), minSupports);
  const cutoff = parseChoice(params.get("cutoff"), cutoffs);
  const result = useMemo(() => analyzeCycle(data?.rows ?? [],study,mode,minN,cutoff), [data,study,mode,minN,cutoff]);
  const point = Number(params.get("point"));
  const selected = result.entries.find(e => e.row.sourceRow === point);
  const showAll = params.get("allDonors") === "1" || Boolean(selected && selected.status !== "included");
  const ascending = params.get("rnaOrder") === "asc";
  const displayed = useMemo(() => {
    const rows = [...(showAll ? result.entries : result.included)];
    return rows.sort((a,b) => {
      const studyOrder = a.row.studySlug.localeCompare(b.row.studySlug);
      if (studyOrder) return studyOrder;
      if (a.rna == null || b.rna == null) return Number(a.rna == null) - Number(b.rna == null);
      return ascending ? a.rna - b.rna : b.rna - a.rna;
    });
  }, [showAll, result, ascending]);
  const chart = useMemo(() => dotChart(result,mode,cutoff,point,c), [result,mode,cutoff,point,c]);
  function exportDonors() {
    downloadCsv("cycle-"+mode+"-donors.csv",["release","study","donor","minimum_observations_per_group","rna_delta_log1p_cp10k",
      ...(paired ? ["atac_delta_chromvar_z"] : ["rna_cutoff_log1p_cp10k","above_cutoff"]),
      "high_n","low_n","measurement","source_sha256","source_row"],
      displayed.filter(e=>e.status==="included").map(({row,rna,atac}) => [data!.releaseId, studyName(row.studySlug), row.donor,minN,rna,
        ...(paired ? [atac] : [cutoff,Number(rna! > cutoff)]),row.highN,row.lowN,row.measurement??null,data!.source.sha256,row.sourceRow]));
  }
  function changeMode(next:string) {
    const target = next === "paired" ? datasets["1C"] : datasets["1A"];
    const nextStudy = !study || !target || target.studies.includes(study) ? study : "";
    update({mode:next === "paired" ? "paired" : "",study:nextStudy,point:"",metric:""});
  }
  return <div className="cycle-tool">
    <div className="tool-controls cycle-controls">
      <label>Readout<select value={mode} onChange={e => changeMode(e.target.value)}>
        <option value="rna">Cell-cycle RNA</option><option value="paired">Paired RNA and accessibility in the same nuclei</option></select></label>
      <label>Minimum cells or nuclei per group per donor<select value={minN} onChange={e=>update({minN:e.target.value==="0"?"":e.target.value,point:"",metric:""})}>
        {minSupports.map(n=><option value={n} key={n}>{n || "Any"}</option>)}</select></label>
      {!paired && <label>RNA contrast threshold<select value={cutoff} onChange={e=>update({cutoff:e.target.value==="0"?"":e.target.value})}>
        {cutoffs.map(n=><option key={n} value={n}>{n}</option>)}</select></label>}
    </div>
    {data && <>
      <dl className="tool-summary" aria-label="Donor selection" aria-live="polite">
        <div><dt>Included / selected donors</dt><dd>{result.included.length} / {result.entries.length}</dd></div>
        <div><dt>{paired?"RNA and accessibility contrasts agree":"RNA contrast > "+cutoff}</dt>
          <dd>{paired?result.studies.reduce((n,s)=>n+s.same,0):result.above} / {result.included.length}</dd></div>
        <div><dt>Held in source data</dt><dd>{result.held}</dd></div>
        <div><dt>Below minimum group size</dt><dd>{result.support}</dd></div>
      </dl>
      {result.included.length ? <section className="cycle-plot">
        <div className="tool-section-head"><h3>{paired?"Within-donor RNA and accessibility contrasts":"Donor-level cell-cycle RNA contrasts"}</h3>
          <span className="cycle-legend">{paired ? "E2F1 motif sites" : <><i className="cycle-diamond"/>Within-study median <i className="cycle-guide"/>Threshold {cutoff}</>}
            <span title="Both UCell and Beyondcell assign the cells to the high group or both to the low group">Concordant high − concordant low</span></span></div>
        <ToolChart option={chart} height={paired?290:Math.max(160, result.studies.length*35+66)}
          label={paired?"Within-donor cell-cycle RNA and E2F motif accessibility contrasts in the same nuclei":"Donor-level cell-cycle RNA contrasts and within-study medians"}
          onPick={item=>{const row=(item as CyclePoint | undefined)?.sourceRow;if (row) select(panel,row,paired?"rna":"value");}}/>
      </section> : <p className="cycle-empty" role="status">No donors meet the selected criteria.</p>}
      <section className="cycle-section">
        <div className="tool-section-head"><h3>Study summaries</h3><button className="tool-download" type="button" disabled={!result.studies.length}
          onClick={()=>exportStudyRows(result,data.releaseId,mode,minN,cutoff)}><Download size={14} aria-hidden="true"/>Download summary CSV</button></div>
        <div className="tool-scroll"><table className="tool-table" aria-label="Donor contrasts by study">
          <thead><tr><th scope="col">Study</th><th scope="col">Included / selected donors</th><th scope="col">Median RNA contrast<small>{rnaUnit}</small></th>
            {paired ? <><th scope="col">Median accessibility contrast<small>{atacUnit}</small></th><th scope="col">Concordant / discordant / zero</th></> :
            <><th scope="col">Positive / negative / zero</th><th scope="col">Above threshold / included</th></>}</tr></thead>
          <tbody>{result.studies.map(s=><tr key={s.slug}><th scope="row">{studyName(s.slug)}</th><td>{s.n} / {s.total}</td><td>{pretty(s.rna)}</td>
            {paired ? <><td>{pretty(s.atac)}</td><td>{s.same} / {s.opposite} / {s.neutral}</td></> :
            <><td>{s.positive} / {s.negative} / {s.zero}</td><td>{s.above} / {s.n}</td></>}</tr>)}</tbody>
        </table></div>
      </section>
      <section className="cycle-section">
        <div className="tool-section-head"><h3>Donor records</h3><div className="cycle-table-actions">
          {result.held+result.support>0 && <label><input type="checkbox" checked={showAll}
            onChange={e=>update({allDonors:e.target.checked?"1":"",point:"",metric:""})}/>Include excluded donors ({result.held+result.support})</label>}
          <button type="button" className="tool-download" disabled={!result.included.length} onClick={exportDonors}>
            <Download size={14} aria-hidden="true"/>Download included donors (CSV)</button></div></div>
        <div className="tool-scroll cycle-scroll" tabIndex={0} role="region" aria-label="Donor records and source rows">
          <table className="tool-table"><thead><tr><th scope="col">Donor</th><th scope="col">Study</th><th scope="col">
            <button type="button" className="cycle-order" aria-label={ascending?"RNA contrasts ascending within studies. Switch to descending.":"RNA contrasts descending within studies. Switch to ascending."}
              onClick={()=>update({rnaOrder:ascending?"":"asc"})}>RNA contrast {ascending?"↑":"↓"}</button><small>{rnaUnit}</small></th>
            {paired && <th scope="col">Accessibility contrast<small>{atacUnit}</small></th>}<th scope="col">High / low group sizes</th><th scope="col">Status</th></tr></thead>
            <tbody>{displayed.map(({row,rna,atac,status})=><tr key={row.sourceRow} data-selected={point===row.sourceRow}>
              <th scope="row"><button type="button" onClick={()=>select(panel,row.sourceRow,paired?"rna":"value")} aria-pressed={point===row.sourceRow}>
                {donorName(row.donor)}</button></th><td>{studyName(row.studySlug)}</td><td>{pretty(rna)}</td>
              {paired && <td>{pretty(atac)}</td>}<td>{row.highN??"—"} / {row.lowN??"—"}</td><td>{cycleStatusLabels[status]}</td></tr>)}</tbody>
          </table>
        </div>
      </section>
    </>}
  </div>;
}
