import { useMemo } from "react";
import { Download } from "lucide-react";
import { flexRender, getCoreRowModel, useReactTable, type ColumnDef } from "@tanstack/react-table";
import type { EChartsCoreOption } from "echarts/core";
import { studyName, donorName, type FigureRow, type Method } from "./FigureData";
import {useChartPalette,type ChartPalette} from "./chartTheme";
import { ToolChart, downloadCsv, type ToolProps } from "./toolKit";
import "./joint-low-tool.css";

type Comparison = Method | "paired";
type Direction = "same" | "opposite" | "zero" | "incomplete";
type Donor = {id:string; name:string; study:string; UCell?:FigureRow; Beyondcell?:FigureRow};
type RateMetric = "highPct" | "lowPct";

const methods: Method[] = ["UCell", "Beyondcell"];
const directions: Record<Direction,string> = {same:"Concordant", opposite:"Discordant", zero:"Zero contrast", incomplete:"Unpaired"};
const studyFilters = {all:"All donors", higher:"Higher in high group", lower:"Higher in low group", equal:"Equal in both groups", noEvents:"Zero events in either group", incomplete:"Missing estimate"};
const pairedFilters = {all:"All donors", ...directions};
const signed = (n:number) => (n > 0 ? "+" : "") + Number(n.toFixed(2)).toLocaleString("en-US",{maximumFractionDigits:2});
const percentage = (n:number) => Number(n.toFixed(2)).toLocaleString("en-US",{maximumFractionDigits:2}) + "%";

function donorRows(rows:FigureRow[], study:string) {
  const groups = new Map<string,Donor>();
  for (const row of rows) {
    if ((study && row.studySlug !== study) || !row.donor || !row.method) continue;
    const key = row.studySlug + "::" + row.donor;
    const group = groups.get(key) ?? {id:key,name:donorName(row.donor),study:row.studySlug};
    group[row.method] = row;
    groups.set(key,group);
  }
  return [...groups.values()];
}

function difference(row?:FigureRow):number|null {
  if (!row?.plotted || row.highPct == null || row.lowPct == null || row.differencePP == null) return null;
  return row.differencePP;
}
function pairedDirection(d:Donor):Direction {
  const u = difference(d.UCell), b = difference(d.Beyondcell);
  if (u == null || b == null) return "incomplete";
  if (u === 0 || b === 0) return "zero";
  return Math.sign(u) === Math.sign(b) ? "same" : "opposite";
}
function zeroEvents(row?:FigureRow) {
  return difference(row) != null && (row?.highEvents === 0 || row?.lowEvents === 0);
}
function passes(d:Donor, method:Comparison, filter:string) {
  if (filter === "all") return true;
  if (method === "paired") return pairedDirection(d) === filter;
  const row = d[method];
  const diff = difference(row);
  switch (filter) {
    case "incomplete": return diff == null;
    case "noEvents": return zeroEvents(row);
    case "higher": return diff != null && diff > 0;
    case "lower": return diff != null && diff < 0;
    case "equal": return diff === 0;
    default: return true;
  }
}
function jointLowView(rows:FigureRow[], study:string, params:URLSearchParams) {
  const requestedPoint = Number(params.get("point"));
  const selected = rows.find(r => r.sourceRow === requestedPoint && (!study || r.studySlug === study));
  const rawMethod = params.get("method");
  const method:Comparison = rawMethod === "paired" || rawMethod === "Beyondcell" || rawMethod === "UCell"
    ? rawMethod : selected?.method ?? "UCell";
  const filters:Record<string,string> = method === "paired" ? pairedFilters : studyFilters;
  const requestedFilter = params.get("jointFilter") || "all";
  const filter = Object.hasOwn(filters, requestedFilter) ? requestedFilter : "all";
  const visible = donorRows(rows, study).filter(d => passes(d, method, filter));
  const selectedMethod = selected?.method;
  const donor = selectedMethod && (method === "paired" || method === selectedMethod)
    ? visible.find(d => d[selectedMethod] === selected) : undefined;
  const selection = selected && donor ? {row:selected, byMethod:{UCell:donor.UCell, Beyondcell:donor.Beyondcell}} : undefined;
  return {method, filters, filter, visible, selection};
}
export function jointLowSelection(rows:FigureRow[], study:string, params:URLSearchParams) {
  return jointLowView(rows, study, params).selection;
}
function measurementStatus(r?:FigureRow) {
  if (!r) return "No record";
  if (difference(r) == null) return "Insufficient common support";
  return r.modelStatus === "HOLD_conditional" ? "Zero events (conditional model held)" : "Estimable";
}
function groupRate(row:FigureRow|undefined, metric:RateMetric) {
  if (!row?.plotted) return null;
  const pct = row[metric];
  const [events,n] = metric === "highPct" ? [row.highEvents,row.highN] : [row.lowEvents,row.lowN];
  return pct == null || events == null || n == null || n <= 0 ? null : {pct, events, n};
}
const chartPoint = (d:Donor, row:FigureRow, label:string) => ({
  sourceRow:row.sourceRow, tip:studyName(d.study) + " · " + d.name + "\n" + label,
});
const tooltip = {
  trigger:"item", renderMode:"richText", confine:true,
  formatter:(p:{data?:{tip?:string}}) => p.data?.tip ?? ""
};
function shortDonor(name:string) {
  return name.replace(/^HCM-(BROD|CSHL)-([0-9]+)-C25$/, "$1-$2");
}
function pairedRateOptions(donors:Donor[], method:Method, selected:number|undefined, activeMetric:string|null, c:ChartPalette):EChartsCoreOption|null {
  const pairs = donors.flatMap(donor => {
    const row = donor[method];
    if (!row) return [];
    const high = groupRate(row,"highPct"), low = groupRate(row,"lowPct");
    return high || low ? [{donor,row,high,low}] : [];
  });
  if (!pairs.length) return null;
  // Two lanes keep both endpoints selectable at identical percentages.
  const lane = 0.22;
  const series = (metric:RateMetric) => {
    const isHigh = metric === "highPct";
    const name = isHigh ? "High group" : "Low group";
    return {
      name, type:"scatter", symbol:isHigh ? "diamond" : "circle", z:3,
      itemStyle:{color:isHigh ? c.accent : c.copper,opacity:1},
      data:pairs.flatMap(({donor,row,high,low}, index) => {
        const rate = isHigh ? high : low;
        if (!rate) return [];
        const active = row.sourceRow === selected && (!activeMetric || activeMetric === metric);
        return [{
          ...chartPoint(donor,row,name+" "+percentage(rate.pct)+" ("+rate.events+" / "+rate.n+")"),
          metric, value:[rate.pct,index+(isHigh ? -lane : lane)],
          symbolSize:active ? 13 : 10, itemStyle:{borderColor:c.ink,borderWidth:active ? 2 : 0}
        }];
      })
    };
  };
  return {
    grid:{left:85,right:25,top:36,bottom:46},tooltip,
    legend:{data:["High group","Low group"],selectedMode:false,top:4,itemWidth:13,itemHeight:10},
    xAxis:{type:"value",min:0,splitNumber:4,name:"Joint-low rate (%)",nameLocation:"middle",nameGap:27,
      axisLabel:{hideOverlap:true},splitLine:{lineStyle:{color:c.grid,type:"dotted"}}},
    yAxis:{type:"value",inverse:true,min:-1,max:pairs.length,interval:1,axisLine:{show:false},
      axisTick:{show:false},splitLine:{show:false},axisLabel:{color:c.muted,fontSize:11,
        formatter:(i:number) => pairs[i] ? shortDonor(pairs[i].donor.name) : ""}},
    series:[{type:"line",silent:true,showSymbol:false,connectNulls:false,lineStyle:{color:c.axis,width:1.5},
      data:pairs.flatMap(({high,low},i) => high && low ? [[high.pct,i-lane],[low.pct,i+lane],null] : [])},
      series("highPct"),series("lowPct")]
  };
}
function chartOptions(donors:Donor[],method:Comparison,point:number,c:ChartPalette): EChartsCoreOption | null {
  if (method === "paired") {
    const points = donors.flatMap(d => {
      const x = difference(d.UCell), y = difference(d.Beyondcell);
      if (x == null || y == null || !d.UCell) return [];
      const active=d.UCell.sourceRow===point || d.Beyondcell?.sourceRow===point;
      return [{...chartPoint(d,d.UCell,"UCell "+signed(x)+" · Beyondcell "+signed(y)+" percentage points\n"+directions[pairedDirection(d)]),
        value:[x,y], symbol:pairedDirection(d)==="opposite"?"diamond":"circle",symbolSize:active?15:10,
        itemStyle:{color:pairedDirection(d)==="opposite"?c.copper:c.accent,borderWidth:active?2:0,borderColor:c.ink}}];
    });
    if (!points.length) return null;
    const vals = points.flatMap(p=>p.value);
    const limitLow = Math.min(-2, Math.floor(Math.min(...vals) / 2) * 2);
    const limitHigh = Math.max(2, Math.ceil(Math.max(...vals) / 2) * 2 + 1);
    const axis = {type:"value", min:limitLow, max:limitHigh,nameLocation:"middle",nameGap:28,
      axisLine:{show:true,onZero:false,lineStyle:{color:c.axis}},splitLine:{lineStyle:{color:c.grid,type:"dotted"}}};
    return {grid:{left:56,right:26,top:18,bottom:49},tooltip,
      xAxis:{...axis,name:"UCell contrast (percentage points)"},yAxis:{...axis,name:"Beyondcell contrast (percentage points)",nameGap:38},
      series:[{type:"scatter",data:points,markLine:{silent:true,symbol:"none",label:{show:false},
        lineStyle:{color:c.axis,type:"dashed",width:1},data:[{xAxis:0},{yAxis:0}]}}]};
  }
  const marks = donors.flatMap(d => {
    const r=d[method], diff = difference(r);
    if (!r || diff==null) return [];
    return [{...chartPoint(d,r,"High group "+percentage(r.highPct!)+" · Low group "+percentage(r.lowPct!)+"\nHigh − low "+signed(diff)+" percentage points"),
      name:studyName(d.study)+" · "+d.name, value:diff,
      itemStyle:{color:diff < 0 ? c.copper : c.accent, borderColor:c.ink, borderWidth:r.sourceRow===point?2:0}}];
  });
  if (!marks.length) return null;
  return {grid:{left:102,right:30,top:14,bottom:46}, tooltip,
    xAxis:{type:"value",name:"High − low (percentage points)",nameLocation:"middle",nameGap:26,axisLabel:{hideOverlap:true},splitLine:{lineStyle:{color:c.grid,type:"dotted"}}},
    yAxis:{type:"category",inverse:true,data:marks.map(d=>d.name),axisTick:{show:false},axisLabel:{interval:0,fontSize:11,color:c.muted,
      formatter:(name:string)=>shortDonor(name.split(" · ")[1] ?? name)}},
    series:[{type:"bar",barMaxWidth:12,data:marks,markLine:{silent:true,symbol:"none",label:{show:false},lineStyle:{type:"solid",width:1,color:c.axis},data:[{xAxis:0}]}}]};
}

function exportResult(donors:Donor[], method:Comparison, release:string, study:string) {
  const selectedMethods = method === "paired" ? methods : [method];
  const fields = ["high_events","high_total","high_pct","low_events","low_total","low_pct","high_minus_low_percentage_points","status","model_status","candidate_high_n","candidate_low_n","source_row"];
  const headers=["release","source_dataset","study","donor",...selectedMethods.flatMap(m=>fields.map(f=>m+"_"+f))];
  if (method === "paired") headers.push("paired_direction");
  const rows=donors.map(d => {
    const row:(string|number|null)[]=[release,"joint-low",d.study,d.name];
    for (const m of selectedMethods) {
      const r=d[m];
      row.push(r?.highEvents??null,r?.highN??null,r?.highPct??null,r?.lowEvents??null,r?.lowN??null,r?.lowPct??null,
        difference(r),measurementStatus(r),r?.modelStatus??null,r?.candidateHighN??null,r?.candidateLowN??null,r?.sourceRow??null);
    }
    if (method === "paired") row.push(directions[pairedDirection(d)]);
    return row;
  });
  downloadCsv("joint-low-"+(study || "all")+"-"+method+".csv",headers,rows);
}

export default function JointLowTool({datasets,study,params,update,select}:ToolProps) {
  const c=useChartPalette();
  const dataset = datasets["2"];
  const {method, filters, filter, visible, selection} = useMemo(() => jointLowView(dataset?.rows ?? [], study, params), [dataset, study, params]);
  const point = selection?.row.sourceRow;
  const paired = method === "paired";
  const rates = !paired && params.get("chart") === "rates";
  const metric = params.get("metric");
  const reportable = visible.filter(d => method==="paired" ? pairedDirection(d)!=="incomplete" : difference(d[method])!=null);
  const tally = (direction:Direction) => reportable.filter(d=>pairedDirection(d)===direction).length;
  const chart = useMemo(() => rates ? pairedRateOptions(visible,method,point,metric,c)
    : chartOptions(visible,method,point ?? 0,c), [visible,method,point,rates,metric,c]);
  const pick = (r:FigureRow|undefined, field?:RateMetric) => { if (r) select("2",r.sourceRow,field); };
  function rateCell(row:FigureRow|undefined, field:RateMetric) {
    const value = groupRate(row,field);
    if (!row || !value) return "—";
    const label = percentage(value.pct)+" ("+value.events+"/"+value.n+")";
    return <button type="button" className="joint-pick" aria-label={donorName(row.donor)+" "+(field==="highPct"?"high":"low")+" group "+label}
      onClick={() => pick(row,field)}>{percentage(value.pct)} <small>({value.events}/{value.n})</small></button>;
  }
  function changeChart(mode:string) {
    update({chart:mode, ...(point ? {point:String(point),metric:metric ?? ""} : {})});
  }
  const donorColumn:ColumnDef<Donor> = {id:"donor",header:"Within-study donor",cell:({row:{original:d}}) =>
    <><strong>{d.name}</strong><small className="joint-study">{studyName(d.study)}</small></>};
  const columns:ColumnDef<Donor>[] = method === "paired" ? [
    donorColumn,...methods.map((m):ColumnDef<Donor> => ({id:m,header:m+" (percentage points)",cell:({row:{original:d}})=>{
      const diff=difference(d[m]); return d[m] ? <button className="joint-pick" onClick={()=>pick(d[m])} aria-label={d.name+" "+m+" source"}>
        {diff==null?"Insufficient common support":signed(diff)}</button> : "—";
    }})),{id:"direction",header:"Direction",cell:({row})=>directions[pairedDirection(row.original)]}
  ] : [
    donorColumn,{id:"high",header:"High group, % (events / evaluable)",cell:({row})=>rateCell(row.original[method],"highPct")},
    {id:"low",header:"Low group, % (events / evaluable)",cell:({row})=>rateCell(row.original[method],"lowPct")},
    {id:"effect",header:"High − low (percentage points)",cell:({row})=>{const v=difference(row.original[method]); return v==null?"—":signed(v);}},
    {id:"status",header:"Status",cell:({row})=>measurementStatus(row.original[method])},
    {id:"source",header:"Record",cell:({row})=>row.original[method] && <button className="joint-pick" onClick={()=>pick(row.original[method])} aria-label={row.original.name+" source"}>Source</button>}
  ];
  const table = useReactTable({data:visible,columns,getCoreRowModel:getCoreRowModel(),getRowId:r=>r.id});
  const fraction = (count:number, total:number) => total ? count + " / " + total : "—";
  const summary = paired ? [
    ["Paired across methods / selected donors", fraction(reportable.length,visible.length)],["Concordant / paired",fraction(tally("same"),reportable.length)],
    ["Discordant / paired",fraction(tally("opposite"),reportable.length)],["Zero contrast / paired",fraction(tally("zero"),reportable.length)]
  ] : [
    ["Estimable / selected donors",fraction(reportable.length,visible.length)],
    ["Higher in high group / estimable",fraction(reportable.filter(d=>difference(d[method])! > 0).length,reportable.length)],
    ["Zero events in either group / estimable",fraction(reportable.filter(d=>zeroEvents(d[method])).length,reportable.length)]
  ];
  return <div className="joint-tool">
    <div className="tool-controls">
      <label>Scoring method<select aria-label="Scoring method" value={method} onChange={e=>update({method:e.target.value,jointFilter:"",point:"",metric:"",
        ...(e.target.value==="paired"?{chart:""}:{})})}>
        <option>UCell</option><option>Beyondcell</option><option value="paired">Compare both methods</option></select></label>
      <label>Donor filter<select aria-label="Donor filter" value={filter} onChange={e=>update({method,jointFilter:e.target.value==="all"?"":e.target.value,point:"",metric:""})}>
        {Object.entries(filters).map(([key,label])=><option key={key} value={key}>{label}</option>)}</select></label>
    </div>
    <p className="joint-definition">The joint-low proportion is the fraction of evaluable cells or nuclei in a group with low scores for all three programs (mesenchymal-like, hypoxia, and apoptosis).</p>
    <dl className="tool-summary">{summary.map(([label,value])=><div key={label}><dt>{label}</dt><dd>{value}</dd></div>)}</dl>
    {(chart || !paired) && <section><header className="tool-section-head"><h2>{paired?"Donor contrasts across scoring methods":rates?"Group rates by donor":"High–low contrasts by donor"}</h2>
      {!paired && <div className="joint-chart-choice" role="group" aria-label="Joint-low chart">
        <button type="button" aria-pressed={!rates} onClick={()=>changeChart("")}>Difference</button>
        <button type="button" aria-pressed={rates} onClick={()=>changeChart("rates")}>Paired rates</button>
      </div>}
      </header>
      {chart ? <ToolChart option={chart} height={paired?330:rates?Math.max(190,visible.length*30+90):Math.max(176,reportable.length*21+60)}
        label={paired?"UCell and Beyondcell high-minus-low contrasts":rates?"Paired high- and low-group joint-low rates by donor":"High-minus-low differences in joint-low proportions by donor"}
        onPick={data=>{const item=data as {sourceRow?:number;metric?:RateMetric}; if (item?.sourceRow) select("2",item.sourceRow,item.metric);}}/>
        : <p className="joint-definition" role="status">No estimable {rates?"rates":"contrasts"} for these donors.</p>}
    </section>}
    <section><header className="tool-section-head"><h2>Donor records <small>{visible.length} donors</small></h2>
      <button type="button" className="tool-download" disabled={!visible.length || !dataset} onClick={()=>dataset && exportResult(visible,method,dataset.releaseId,study)}>
        <Download size={15} aria-hidden="true"/>Export results (CSV)</button></header>
      {visible.length ? <div className="tool-scroll"><table className="tool-table" aria-label="Donor-level records for three-program joint-low events">
        <thead>{table.getHeaderGroups().map(group=><tr key={group.id}>{group.headers.map(col=><th scope="col" key={col.id}>{flexRender(col.column.columnDef.header,col.getContext())}</th>)}</tr>)}</thead>
        <tbody>{table.getRowModel().rows.map(row=><tr key={row.id} className={point && methods.some(m=>row.original[m]?.sourceRow===point)?"joint-current":undefined}>
          {row.getVisibleCells().map(cell=><td key={cell.id}>{flexRender(cell.column.columnDef.cell,cell.getContext())}</td>)}</tr>)}</tbody>
      </table></div> : <p role="status">No donors match these filters.</p>}
    </section>
  </div>;
}

