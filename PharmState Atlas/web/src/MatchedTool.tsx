import {useChartPalette,type ChartPalette} from "./chartTheme";
import {useMemo} from "react";
import {type EChartsOption, type LineSeriesOption} from "echarts";
import {flexRender, getCoreRowModel, getPaginationRowModel, useReactTable, type ColumnDef} from "@tanstack/react-table";
import {ChevronLeft, ChevronRight, Download} from "lucide-react";
import {studyName, type FigureRow} from "./FigureData";
import {compareMatchedSets, referenceRecords, type ComparedSet, type ReferenceScope, type StudyReference} from "./matchedReference";
import {downloadCsv, ToolChart, type ToolProps} from "./toolKit";
import {sourceUrl} from "./toolLinks";
import "./matched-tool.css";

const scopes:Record<ReferenceScope,string> = {
  all:"All records", outside:"Eligible controls outside the interval", reaches:"Controls at or above the observed value", failed:"Controls failing the matching criteria"
};
const format = (n:number | undefined | null) => n == null ? "—" : n.toFixed(4).replace(/^-/, "−");
const nameOf = (row:FigureRow) => row.kind === "real" ? "Observed signature" : row.setId ?? "Matched control";
const unit = "mean log1p(CP10k)";

function distribution(groups:StudyReference[], selected:number,c:ChartPalette):EChartsOption {
  const bands:LineSeriesOption[] = [];
  type Dot = {value:(number|string)[]; row:number; name:string; symbol:string; symbolSize:number; symbolOffset:[number,number];
    itemStyle:{color:string;opacity:number;borderColor:string;borderWidth:number}};
  const dots:Dot[] = [];
  const observedDots:Dot[] = [];
  for (const group of groups) {
    const study = studyName(group.slug);
    if (group.lower !== null && group.upper !== null) {
      bands.push({type:"line",silent:true,showSymbol:false,tooltip:{show:false},lineStyle:{color:c.band,width:16,opacity:.72},
        data:[[group.lower,study],[group.upper,study]],z:1});
    }
    for (const row of [...group.controls,...(group.observed ? [group.observed] : [])]) {
      const real = row.kind === "real";
      const chosen = row.sourceRow === selected;
      const point = {value:[row.value,study],row:row.sourceRow,name:study + " · " + nameOf(row) + "\ncell-cycle RNA contrast  " + format(row.value),
        symbol:real ? "diamond" : "circle",symbolSize:real ? 15 : chosen ? 10 : 6,
        symbolOffset:[0,real || chosen ? 0 : ((row.sourceRow % 7) - 3) * 2] as [number,number],
        itemStyle:{color:real ? c.copper : c.accent,opacity:real || chosen ? 1 : .46,borderColor:chosen ? c.ink : c.sheet,borderWidth:chosen ? 2 : real ? 1 : 0}};
      if (real || chosen) observedDots.push(point); else dots.push(point);
    }
  }
  return {animation:false,grid:{left:92,right:18,top:10,bottom:40},
    tooltip:{trigger:"item",renderMode:"richText",confine:true,formatter:p=>Array.isArray(p) ? "" : p.name},
    xAxis:{type:"value",scale:true,splitNumber:5,axisLabel:{fontSize:11,hideOverlap:true},splitLine:{lineStyle:{color:c.grid,type:"dashed"}}},
    yAxis:{type:"category",inverse:true,data:groups.map(g=>studyName(g.slug)),axisTick:{show:false},axisLabel:{fontSize:11},axisLine:{show:false}},
    series:[...bands,{type:"scatter",data:dots,z:3},{type:"scatter",data:observedDots,z:5}]};
}

function RecordTable({items,onSelect,selected}: {items:ComparedSet[];onSelect:(id:number)=>void;selected:number}) {
  const columns = useMemo<ColumnDef<ComparedSet>[]>(()=>[
    {header:"Study",accessorFn:x=>studyName(x.row.studySlug)},
    {header:"Gene set",id:"set",cell:({row:{original:{row}}})=><button type="button" className="matched-record" aria-pressed={selected===row.sourceRow}
      onClick={()=>onSelect(row.sourceRow)}>{nameOf(row)}</button>},
    {header:"cell-cycle RNA contrast",accessorFn:x=>format(x.row.value)},
    {header:"Difference from observed",accessorFn:x=>format(x.distance)},
    {header:"Matching status",accessorFn:x=>x.row.kind === "real" ? "Observed signature" : x.row.plotted && x.row.matchPass ? "Passed" : "Failed"},
    {header:"Position in reference interval",accessorKey:"position"},
  ],[onSelect,selected]);
  const table = useReactTable({data:items,columns,getRowId:x=>String(x.row.sourceRow),initialState:{pagination:{pageSize:10}},
    getCoreRowModel:getCoreRowModel(),getPaginationRowModel:getPaginationRowModel()});
  if (!items.length) return <p role="status">No records match the selected criteria.</p>;
  return <>
    <div className="tool-scroll" tabIndex={0} role="region" aria-label="Matched gene set records"><table className="tool-table">
      <thead>{table.getHeaderGroups().map(h=><tr key={h.id}>{h.headers.map(c=><th key={c.id} scope="col">{flexRender(c.column.columnDef.header,c.getContext())}</th>)}</tr>)}</thead>
      <tbody>{table.getRowModel().rows.map(r=><tr key={r.id} className={r.original.row.sourceRow===selected?"matched-selected":undefined}>{r.getVisibleCells().map(c=>
        <td key={c.id}>{flexRender(c.column.columnDef.cell,c.getContext())}</td>)}</tr>)}</tbody>
    </table></div>
    {table.getPageCount()>1 && <div className="matched-pages"><button type="button" aria-label="Previous page of matched sets" disabled={!table.getCanPreviousPage()} onClick={()=>table.previousPage()}><ChevronLeft size={16}/></button>
      <span>{table.getState().pagination.pageIndex+1} / {table.getPageCount()}</span>
      <button type="button" aria-label="Next page of matched sets" disabled={!table.getCanNextPage()} onClick={()=>table.nextPage()}><ChevronRight size={16}/></button></div>}
  </>;
}

export default function MatchedTool({datasets,study,params,update,select}:ToolProps) {
  const c=useChartPalette();
  const dataset=datasets["1B"];
  const width=Number(params.get("coverage"));
  const coverage=[50,80,95].includes(width)?width:95;
  const scopeParam=params.get("sets") ?? "all";
  const scope:ReferenceScope=Object.hasOwn(scopes,scopeParam)?scopeParam as ReferenceScope:"all";
  const selected=Number(params.get("point"));
  const groups=useMemo(()=>compareMatchedSets(dataset?.rows??[],study,coverage),[dataset,study,coverage]);
  const items=useMemo(()=>referenceRecords(groups,scope),[groups,scope]);
  const plot=useMemo(()=>distribution(groups,selected,c),[groups,selected,c]);
  const pick=(id:number)=>select("1B",id,"value");
  function exportComparison() {
    if (!dataset) return;
    downloadCsv("matched-sets-comparison-"+(study || "all")+"-"+coverage+"pct.csv",
      ["release","study","candidates","eligible_controls","observed_signature","unit","observed_rank_descending","rank_denominator","controls_above_observed",
        "controls_tied_with_observed","control_median","observed_minus_median","central_interval_percent","lower_quantile","upper_quantile","source_download","observed_source_row"],
      groups.map(g=>[dataset.releaseId,g.slug,g.controls.length+g.rejected.length,g.controls.length,g.observed?.value??null,unit,
        g.observed && g.controls.length ? g.above+1 : null,g.observed && g.controls.length ? g.controls.length+1 : null,
        g.observed ? g.above : null,g.observed ? g.tied : null,g.median,g.observed && g.median!=null ? g.observed.value-g.median : null,
        coverage,g.lower,g.upper,sourceUrl("1B"),g.observed?.sourceRow??null]));
  }
  function exportRecords() {
    if (!dataset) return;
    downloadCsv("matched-gene-sets-"+(study || "all")+"-"+coverage+"pct-"+scope+".csv",
      ["release","study","set_id","kind","match_pass","donors","culture_units","high_n","low_n","cycle_rna_difference","difference_unit",
        "observed_signature_difference","control_minus_observed","eligible_controls","controls_above_observed","controls_tied_with_observed",
        "control_median","central_interval_percent","lower_quantile","upper_quantile","record_scope","source_download","source_row"],
      items.map(({row,group,distance})=>[dataset.releaseId,row.studySlug,row.setId??null,row.kind??null,row.matchPass==null?null:Number(row.matchPass),
        row.donorN??null,row.unitN??null,row.highN,row.lowN,row.value??null,unit,group.observed?.value??null,distance,group.controls.length,
        group.observed ? group.above : null,group.observed ? group.tied : null,group.median,coverage,group.lower,group.upper,scope,sourceUrl("1B"),row.sourceRow]));
  }
  return <div className="matched-tool">
    <div className="tool-controls"><label>Control distribution interval <select value={coverage} onChange={e=>update({coverage:e.target.value})}>
      {[50,80,95].map(p=><option key={p} value={p}>Central {p}%</option>)}</select></label></div>
    {!groups.length ? <p role="status">No matched controls are available for this study.</p> : <>
      <div className="tool-section-head"><h2>Observed signature relative to matched controls</h2>
        <button type="button" className="tool-download" onClick={exportComparison}><Download size={15}/>Export comparison</button></div>
      <div className="tool-scroll" role="region" tabIndex={0} aria-label="Observed signature and matched controls by study"><table className="tool-table matched-summary">
        <thead><tr>{["Study","Eligible / candidate controls","Observed value","Observed signature rank","Above / equal to observed","Control median","Central "+coverage+"% interval"].map(c=><th key={c} scope="col">{c}</th>)}</tr></thead>
        <tbody>{groups.map(g=><tr key={g.slug}><th scope="row">{studyName(g.slug)}</th>
          <td>{g.controls.length} / {g.controls.length+g.rejected.length}</td>
          <td>{g.observed ? <button type="button" className="matched-record" onClick={()=>pick(g.observed!.sourceRow)}>{format(g.observed.value)}</button> : "—"}</td>
          <td>{g.observed && g.controls.length ? (g.above + 1) + " / " + (g.controls.length + 1) : "—"}</td>
          <td>{g.observed ? g.above+" / "+g.tied : "—"}</td><td>{format(g.median)}</td><td>{g.lower==null?"—":format(g.lower)+" to "+format(g.upper)}</td></tr>)}</tbody>
      </table></div>
      <div className="matched-key"><span><i className="matched-diamond"/>Observed signature</span><span><i className="matched-dot"/>Eligible controls</span><span><i className="matched-band"/>Central {coverage}%</span></div>
      <ToolChart option={plot} label="Cell-cycle RNA contrasts for the observed signature and eligible controls in each study" height={groups.length*56+54}
        onPick={value=>{if (value && typeof value==="object" && "row" in value && typeof value.row==="number") pick(value.row);}}/>
      <p className="matched-axis">Donor-weighted cell-cycle RNA contrast (high − low, {unit})</p>
      <details className="matched-note"><summary>How the interval and rank are calculated</summary>The interval uses equal-tailed quantiles of eligible controls with linear interpolation. Ranks include the observed signature, order values from highest to lowest, and assign equal ranks to ties.</details>
      <div className="tool-section-head"><h2>Gene set records</h2>
        <button type="button" className="tool-download" onClick={exportRecords} disabled={!items.length}><Download size={15}/>Export {items.length} rows (CSV)</button></div>
      <div className="tool-controls"><label>Records <select value={scope} onChange={e=>update({sets:e.target.value})}>
        {Object.entries(scopes).map(([id,label])=><option key={id} value={id}>{label}</option>)}
      </select></label></div>
      <RecordTable key={[study,scope,coverage].join("/")} items={items} selected={selected} onSelect={pick}/>
    </>}
  </div>;
}
