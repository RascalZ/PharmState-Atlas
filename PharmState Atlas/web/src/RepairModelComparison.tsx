import {useMemo} from "react";
import type {EChartsOption,LineSeriesOption,ScatterSeriesOption} from "echarts";
import {flexRender,getCoreRowModel,useReactTable,type ColumnDef} from "@tanstack/react-table";
import {useChartPalette,type ChartPalette} from "./chartTheme";
import {ToolChart,downloadCsv} from "./toolKit";
import {EmptySelection,Export,HeaderRow,Metrics} from "./EvidenceWidgets";
import {finite,fmt,sourceUrl,supportReason,type CaseDonor,type Update} from "./evidenceWorkbenchData";
import "./repair-model-comparison.css";

const models=["depth","depth_cycle"] as const;
type Model=typeof models[number];
const names:Record<Model,string>={depth:"Depth only",depth_cycle:"Depth + cell cycle"};
const unitLabel="high minus low mean log1p(CP10k)";
type Pair={
  study:string;geneset:string;donor:string;unit:string;key:string;
  records:Record<Model,CaseDonor[]>;delta:number|null;reason:string;
};

function record(pair:Pair,model:Model) {
  return pair.records[model].length===1?pair.records[model][0]:undefined;
}
function estimable(row?:CaseDonor):row is CaseDonor & {effect:number} {
  return row?.status==="estimated" && finite(row.effect);
}
const validCount=(n:number)=>Number.isSafeInteger(n) && n>0;
function pairRows(rows:CaseDonor[]) {
  const groups=new Map<string,Pair>();
  for (const r of rows) {
    if (r.model!=="depth" && r.model!=="depth_cycle") continue;
    const key=JSON.stringify([r.study,r.geneset,r.donor,r.unit]);
    const pair=groups.get(key) ?? {key,study:r.study,geneset:r.geneset,donor:r.donor,unit:r.unit,
      records:{depth:[],depth_cycle:[]} as Record<Model,CaseDonor[]>,delta:null,reason:""};
    pair.records[r.model].push(r);groups.set(key,pair);
  }
  for (const p of groups.values()) {
    const d=record(p,"depth"), c=record(p,"depth_cycle");
    if (p.records.depth.length>1 || p.records.depth_cycle.length>1) p.reason="Duplicate model records";
    else if (!d || !c) p.reason="One model record missing";
    else if (!estimable(d) || !estimable(c)) p.reason="Estimate unavailable";
    else if (![d.high_n,d.low_n,c.high_n,c.low_n].every(validCount)) p.reason="Invalid group sizes";
    else if (d.high_n!==c.high_n || d.low_n!==c.low_n) p.reason="Different group sizes";
    else if (!validCount(d.n_genes) || !validCount(c.n_genes) || d.n_genes!==c.n_genes) p.reason="Gene counts differ or are unavailable";
    else {p.delta=c.effect-d.effect;p.reason="Paired";}
  }
  return Array.from(groups.values());
}
const signed=(n:number|null)=>n===null?"—":(n>0?"+":"")+fmt(n,5);
const displayUnit=(p:Pair)=>p.unit && p.unit!==p.donor?p.donor+" · "+p.unit:p.donor;
function rowSource(r:CaseDonor) {
  return r.sourceKey && Number.isSafeInteger(r.sourceRow) && r.sourceRow!>0 ? sourceUrl(r.sourceKey)+"#row="+r.sourceRow : null;
}
function sources(pair:Pair,model:Model) {
  return pair.records[model].map(r=><span key={r.sourceKey+"-"+r.sourceRow}>{rowSource(r)
    ? <a href={rowSource(r)!} download>Source row {r.sourceRow}</a> : "Source row unavailable"}</span>);
}

function comparisonChart(pairs:Pair[],selected:string|undefined,c:ChartPalette):EChartsOption {
  const categories=pairs.map(p=>p.key);
  const byKey=new Map(pairs.map(p=>[p.key,displayUnit(p)]));
  const connectors:LineSeriesOption[]=pairs.filter(p=>p.delta!==null).map(p=>({
    type:"line",silent:true,animation:false,showSymbol:false,z:1,lineStyle:{width:1.5,color:c.axis},
    data:models.map(m=>[record(p,m)!.effect!,p.key]),tooltip:{show:false}
  }));
  const dots:ScatterSeriesOption[]=models.map((m,i)=>({
    type:"scatter",name:names[m],symbol:i?"diamond":"circle",z:i?4:3,
    data:pairs.flatMap(p=>{
      const r=record(p,m);
      return estimable(r)?[{value:[r.effect,p.key],key:p.key,symbolSize:p.key===selected?(i?13:17):(i?9:13),
        name:displayUnit(p)+" · "+names[m]+"\nEffect  "+fmt(r.effect,5)+"\nHigh / low  "+r.high_n+" / "+r.low_n,
        itemStyle:{color:i?c.copper:c.accent,borderColor:p.key===selected?c.ink:c.sheet,borderWidth:p.key===selected?2:1}}]:[];
    }),
    ...(!i?{markLine:{silent:true,symbol:"none",label:{show:false},lineStyle:{type:"dashed",width:1,color:c.axis},data:[{xAxis:0}]}}:{})
  }));
  return {animation:false,grid:{left:5,right:24,top:14,bottom:12,containLabel:true},
    tooltip:{trigger:"item",confine:true,renderMode:"richText",formatter:p=>Array.isArray(p)?"":p.name},
    yAxis:{type:"category",data:categories,inverse:true,axisTick:{show:false},axisLabel:{interval:0,formatter:(key:string)=>byKey.get(key)??""}},
    xAxis:{type:"value",min:v=>Math.min(0,v.min),max:v=>Math.max(0,v.max),splitNumber:5,axisLabel:{hideOverlap:true},splitLine:{lineStyle:{color:c.grid,type:"dashed"}}},
    series:[...connectors,...dots]};
}

function exportComparison(pairs:Pair[],version:string,study:string,geneset:string,donor:string) {
  const fields=["effect","high_n","low_n","measured_genes","status","reason","source_key","source_row","source_url"];
  const headers=["release","drug","signature","pathway","study","gene_set","donor","culture_unit","unit","scope",
    ...models.flatMap(m=>fields.map(f=>m+"_"+f)),"depth_cycle_minus_depth","comparison_status"];
  downloadCsv("dna-repair-model-comparison-"+study+"-"+geneset+(donor?"-"+donor:"")+".csv",headers,pairs.map(p=>{
    const values:(string|number|null)[]=[version,"irinotecan","sig-20898","HALLMARK_DNA_REPAIR",p.study,p.geneset,p.donor,p.unit,unitLabel,donor?"donor_subset":"complete_series"];
    for(const m of models){
      const r=record(p,m),sourceRecords=p.records[m];
      values.push(r?.effect??null,r?.high_n??null,r?.low_n??null,r?.n_genes??null,r?.status??null,r?.reason??null,
        sourceRecords.map(x=>x.sourceKey??"").join("|")||null,sourceRecords.length===1?(r?.sourceRow??null):sourceRecords.map(x=>x.sourceRow??"").join("|")||null,
        sourceRecords.map(x=>rowSource(x)??"").join("|")||null);
    }
    return [...values,p.delta,p.reason];
  }));
}
export default function RepairModelComparison({rows,version,study,geneset,donor,selectedDonor,selectedUnit,update,clear}:{
  rows:CaseDonor[];version:string;study:string;geneset:string;donor:string;selectedDonor:string|null;selectedUnit:string|null;update:Update;clear:()=>void;
}) {
  const c=useChartPalette();
  const pairs=useMemo(()=>pairRows(rows),[rows]);
  const eligible=pairs.filter(p=>p.delta!==null);
  const plotted=pairs.filter(p=>models.some(m=>estimable(record(p,m))));
  const matches=pairs.filter(p=>p.donor===selectedDonor && (!selectedUnit || p.unit===selectedUnit));
  const selected=matches.length===1?matches[0]:undefined;
  const pick=(p:Pair)=>update({selectedDonor:p.donor,selectedUnit:p.unit});
  const chart=comparisonChart(plotted,selected?.key,c);
  const cols:ColumnDef<Pair>[]=[
    {header:"Donor",id:"pick",cell:({row:{original:p}})=><button type="button" className="eb-action" aria-pressed={selected?.key===p.key}
      aria-label={"Inspect "+p.donor+" · "+p.unit} onClick={()=>pick(p)}>{p.donor}</button>},
    {header:"Culture unit",accessorKey:"unit"},...models.map((m):ColumnDef<Pair>=>({header:names[m],id:m,cell:({row})=>fmt(record(row.original,m)?.effect,5)})),
    {header:"Signed change",id:"change",cell:({row})=>signed(row.original.delta)},{header:"Comparison",accessorKey:"reason"}
  ];
  const table=useReactTable({data:pairs,columns:cols,getRowId:p=>p.key,getCoreRowModel:getCoreRowModel()});
  if (!pairs.length) return <EmptySelection message="No model records match this study, gene set, and donor." reset={clear}/>;
  return <section className="repair-compare">
    <header className="tool-section-head"><h3>Irinotecan · DNA repair expression</h3><Export count={pairs.length} onClick={()=>exportComparison(pairs,version,study,geneset,donor)}/></header>
    <Metrics list={[["Paired / selected culture units",eligible.length+" / "+pairs.length],["Higher after adjustment",eligible.filter(p=>p.delta!>0).length],
      ["Lower after adjustment",eligible.filter(p=>p.delta!<0).length],["Unchanged",eligible.filter(p=>p.delta===0).length]]}/>
    {plotted.length>0 && <><div className="repair-legend"><span><i/>Depth only</span><span><i/>Depth + cell cycle</span></div>
      <ToolChart label="Paired depth-only and cell-cycle-adjusted DNA repair expression contrasts by culture unit" option={chart} height={Math.max(138,plotted.length*26+45)}
        onPick={pt=>{const key=(pt as {key?:string})?.key;const p=pairs.find(r=>r.key===key);if(p)pick(p);}}/>
      <p className="eb-caption">GDSC sig-20898 · HALLMARK_DNA_REPAIR · {unitLabel}</p></>}
    <p className="eb-note">Signed change = (depth + cell cycle) − (depth only). Pairs require matching high- and low-group sizes and measured gene counts in the same culture.</p>
    {selected && <section className="eb-detail repair-selected" aria-live="polite" aria-label="Selected culture comparison">
      <strong>{selected.donor} · {selected.unit}</strong> · Signed change {signed(selected.delta)}
      <div className="tool-scroll"><table className="tool-table"><HeaderRow columns={["Model","Effect","High / low","Genes","Record status","Source"]}/>
        <tbody>{models.map(m=>{const r=record(selected,m);return <tr key={m}><th scope="row">{names[m]}</th><td>{fmt(r?.effect,5)}</td>
          <td>{r?r.high_n+" / "+r.low_n:"—"}</td><td>{r?.n_genes??"—"}</td><td>{r?(supportReason(r.reason)||r.status):selected.records[m].length?"Duplicate records":"No record"}</td>
          <td>{selected.records[m].length?sources(selected,m):"—"}</td></tr>;})}</tbody></table></div></section>}
    <div className="tool-scroll" tabIndex={0} role="region" aria-label="Model comparisons by culture unit"><table className="tool-table">
      <thead>{table.getHeaderGroups().map(group=><tr key={group.id}>{group.headers.map(h=><th scope="col" key={h.id}>{flexRender(h.column.columnDef.header,h.getContext())}</th>)}</tr>)}</thead>
      <tbody>{table.getRowModel().rows.map(row=><tr key={row.id} className={selected?.key===row.id?"eb-active":undefined}>{row.getVisibleCells().map(cell=><td key={cell.id}>
        {flexRender(cell.column.columnDef.cell,cell.getContext())}</td>)}</tr>)}</tbody></table></div>
  </section>;
}
