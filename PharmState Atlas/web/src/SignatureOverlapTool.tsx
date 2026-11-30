import {useEffect,useMemo,useState} from "react";
import {Link,useLocation,useSearchParams} from "react-router-dom";
import {Download,ChevronLeft,ChevronRight} from "lucide-react";
import {flexRender,getCoreRowModel,getPaginationRowModel,useReactTable,type ColumnDef} from "@tanstack/react-table";
import type {EChartsCoreOption} from "echarts/core";
import {ToolNavigation} from "./ToolNavigation";
import {ToolChart,downloadCsv} from "./toolKit";
import {useChartPalette,type ChartPalette} from "./chartTheme";
import {setPageTitle,releaseLabel} from "./brand";
import {toolCatalog} from "./toolLinks";
import {useSignatureOverlap,compareSignatures,signatureMembers,SIGNATURE_SOURCE_URL,type OverlapSignature} from "./signatureOverlap";
import "./signature-overlap.css";

type Member=ReturnType<typeof signatureMembers>[number];
type Pair={a:OverlapSignature;b:OverlapSignature;stats:ReturnType<typeof compareSignatures>};
type Metric="jaccard"|"shared";
const scopes={shared:"Shared genes",union:"All genes in the union",same:"Same direction",opposite:"Opposite directions",ambiguous:"Ambiguous direction","left-only":"Only in A","right-only":"Only in B"};
type Scope=keyof typeof scopes;
const directions={up:"Up",down:"Down",both:"Up and down"};
const relations={same:"Same direction",opposite:"Opposite directions",ambiguous:"Ambiguous","left-only":"Only in A","right-only":"Only in B"};
const signatureName=(s:OverlapSignature)=>(s.drug==="5-fu"?"5-Fluorouracil":s.drug.charAt(0).toUpperCase()+s.drug.slice(1))+" · "+s.source;
const pct=(ratio:number|null,digits=2)=>ratio===null?"—":(ratio*100).toFixed(digits)+"%";
function defaultPartner(s:OverlapSignature,signatures:OverlapSignature[]) {
  return signatures.find(x=>x.drug===s.drug && x.id!==s.id) ?? signatures.find(x=>x.id!==s.id) ?? s;
}

function matrixOption(signatures:OverlapSignature[],pairs:Pair[],metric:Metric,a:string,b:string,c:ChartPalette) {
  const maximum=Math.max(0,...pairs.filter(p=>p.a.id!==p.b.id).map(p=>metric==="shared"?p.stats.shared:(p.stats.jaccard??0)*100));
  const labels=signatures.map(signatureName);
  const index=new Map(signatures.map((s,i)=>[s.id,i]));
  const low=[1,3,5].map(i=>parseInt(c.heatLow.slice(i,i+2),16));
  const high=[1,3,5].map(i=>parseInt(c.heatHigh.slice(i,i+2),16));
  const data=pairs.map(p=>{
    const value=metric==="shared"?p.stats.shared:p.stats.jaccard===null?null:p.stats.jaccard*100;
    const diagonal=p.a.id===p.b.id, selected=p.a.id===a && p.b.id===b;
    const strength=maximum && value!==null?Math.min(value/maximum,1):0;
    const rgb=low.map((n,i)=>Math.round(n+(high[i]-n)*strength));
    const linear=rgb.map(n=>n<=10?n/3294.6:((n/255+.055)/1.055)**2.4);
    const lum=.2126*linear[0]+.7152*linear[1]+.0722*linear[2];
    return {a:p.a.id,b:p.b.id,value:[index.get(p.b.id),index.get(p.a.id),value??0],
      display:value===null?"—":metric==="shared"?String(value):value.toFixed(value===0 || value===100?0:1)+"%",
      tip:[signatureName(p.a)+" ("+p.a.id+")",signatureName(p.b)+" ("+p.b.id+")",
        p.stats.shared+" shared / "+p.stats.union+" union",pct(p.stats.jaccard)+" Jaccard"].join("\n"),
      itemStyle:{color:diagonal||value===null?c.paper:"rgb("+rgb.join(",")+")",borderColor:selected?c.ink:c.sheet,borderWidth:selected?3:1},
      label:{color:diagonal||value===null?c.muted:lum<.179?"#fff":"#181114",fontWeight:selected?700:400}};
  });
  const option:EChartsCoreOption={
    animation:false,grid:{top:8,right:12,bottom:9,left:8,containLabel:true},
    tooltip:{trigger:"item",confine:true,renderMode:"richText",formatter:(p:{data:{tip:string}})=>p.data.tip},
    visualMap:{show:false,dimension:2,min:0,max:maximum||1,inRange:{color:[c.heatLow,c.heatHigh]}},
    xAxis:{type:"category",data:labels,axisTick:{show:false},axisLine:{show:false},axisLabel:{interval:0,rotate:46,fontSize:11}},
    yAxis:{type:"category",data:labels,inverse:true,axisTick:{show:false},axisLine:{show:false},axisLabel:{interval:0,fontSize:11}},
    series:[{type:"heatmap",data,label:{show:true,fontFamily:c.mono,fontSize:10,formatter:(p:{data:{display:string}})=>p.data.display},
      emphasis:{itemStyle:{borderColor:c.ink,borderWidth:2}}}]
  };
  return {option,maximum};
}

function Members({a,b,scope,query,onScope,onQuery,release}:{a:OverlapSignature;b:OverlapSignature;scope:Scope;query:string;onScope:(s:Scope)=>void;onQuery:(q:string)=>void;release:string}) {
  const union=useMemo(()=>signatureMembers(a,b),[a,b]);
  const rows=useMemo(()=>{
    const search=query.trim().toUpperCase();
    return union.filter(g=>g.symbol.toUpperCase().includes(search) && (scope==="union" ||
      (scope==="shared"?g.left!==null && g.right!==null:g.relation===scope)));
  },[union,scope,query]);
  const columns=useMemo<ColumnDef<Member>[]>(()=>[
    {header:"Gene symbol",accessorKey:"symbol"},
    {header:"A · "+a.id,id:"a",cell:({row})=>row.original.left?directions[row.original.left]:"—"},
    {header:"B · "+b.id,id:"b",cell:({row})=>row.original.right?directions[row.original.right]:"—"},
    {header:"Membership",id:"relation",cell:({row})=>relations[row.original.relation]}
  ],[a,b]);
  const table=useReactTable({data:rows,columns,getRowId:r=>r.symbol,getCoreRowModel:getCoreRowModel(),
    getPaginationRowModel:getPaginationRowModel(),initialState:{pagination:{pageSize:12}}});
  function exportMembers(){
    downloadCsv("signature-members-"+a.id+"-"+b.id+"-"+scope+".csv",
      ["release","signature_a","drug_a","source_a","signature_b","drug_b","source_b","gene_symbol","direction_a","direction_b","membership","scope","gene_filter","source_file","source_index_a","source_index_b"],
      rows.map(g=>[release,a.id,a.drug,a.source,b.id,b.drug,b.source,g.symbol,g.left,g.right,g.relation,scope,query,SIGNATURE_SOURCE_URL,a.sourceIndex,b.sourceIndex]));
  }
  return <section className="overlap-members">
    <header className="tool-section-head"><h3>Gene membership</h3><button className="tool-download" disabled={!rows.length} onClick={exportMembers}><Download size={14}/>Export {rows.length.toLocaleString()} {rows.length===1?"gene":"genes"}</button></header>
    <div className="tool-controls"><label>Show<select aria-label="Gene membership filter" value={scope} onChange={e=>onScope(e.target.value as Scope)}>
      {Object.entries(scopes).map(([key,title])=><option key={key} value={key}>{title}</option>)}</select></label>
      <label>Gene symbol<input type="search" aria-label="Filter gene symbols" maxLength={80} value={query} onChange={e=>onQuery(e.target.value)}/></label></div>
    {rows.length?<><div className="tool-scroll" tabIndex={0} role="region" aria-label="Signature gene members"><table className="tool-table">
      <thead>{table.getHeaderGroups().map(group=><tr key={group.id}>{group.headers.map(h=><th key={h.id} scope="col">{flexRender(h.column.columnDef.header,h.getContext())}</th>)}</tr>)}</thead>
      <tbody>{table.getRowModel().rows.map(r=><tr key={r.id}>{r.getVisibleCells().map(cell=><td key={cell.id}>{flexRender(cell.column.columnDef.cell,cell.getContext())}</td>)}</tr>)}</tbody>
    </table></div>{table.getPageCount()>1 && <nav className="overlap-pages" aria-label="Gene list pages"><button aria-label="Previous gene page" disabled={!table.getCanPreviousPage()} onClick={()=>table.previousPage()}><ChevronLeft size={15}/></button>
      <span>{table.getState().pagination.pageIndex+1} / {table.getPageCount()}</span><button aria-label="Next gene page" disabled={!table.getCanNextPage()} onClick={()=>table.nextPage()}><ChevronRight size={15}/></button></nav>}</>
      : <p role="status">No genes match these filters.</p>}
  </section>;
}

function OverlapExplorer({signatures,release}:{signatures:OverlapSignature[];release:string}) {
  const [params,setParams]=useSearchParams();
  const loc=useLocation();
  const palette=useChartPalette();
  const ordered=useMemo(()=>[...signatures].sort((a,b)=>signatureName(a).localeCompare(signatureName(b)) || a.id.localeCompare(b.id)),[signatures]);
  const pairs=useMemo(()=>ordered.flatMap(a=>ordered.map(b=>({a,b,stats:compareSignatures(a,b)}))),[ordered]);
  const defaultA=ordered.find(s=>s.id==="sig-20902")??ordered[0];
  const aId=params.get("a") || defaultA.id;
  const a=ordered.find(s=>s.id===aId);
  const partner=a && ((!params.has("a") && ordered.find(s=>s.id==="sig-21081")) || defaultPartner(a,ordered));
  const bId=params.get("b") || partner?.id || "";
  const b=ordered.find(s=>s.id===bId);
  const current=pairs.find(p=>p.a.id===aId && p.b.id===bId)?.stats;
  const metric:Metric=params.get("metric")==="shared"?"shared":"jaccard";
  const scopeParam=params.get("scope")??"shared";
  const scope:Scope=Object.hasOwn(scopes,scopeParam)?scopeParam as Scope:"shared";
  const query=params.get("gene")??"";
  const {option,maximum}=useMemo(()=>matrixOption(ordered,pairs,metric,aId,bId,palette),[ordered,pairs,metric,aId,bId,palette]);
  function update(fields:Record<string,string>) {
    const next=new URLSearchParams(params);
    for(const [key,value] of Object.entries(fields)) {if(value)next.set(key,value);else next.delete(key);}
    setParams(next,{replace:true,preventScrollReset:true,state:loc.state});
  }
  function exportMatrix() {
    downloadCsv("signature-overlap-matrix.csv",["release","signature_a","drug_a","source_a","signature_b","drug_b","source_b",
      "shared_genes","union_genes","jaccard_fraction","same_direction","opposite_directions","ambiguous_direction","only_a","only_b"],
      pairs.map(({a,b,stats:s})=>[release,a.id,a.drug,a.source,b.id,b.drug,b.source,s.shared,s.union,s.jaccard,s.same,s.opposite,s.ambiguous,s.leftOnly,s.rightOnly]));
  }
  function choose(left:string,right:string) {update({a:left,b:right});}
  function select(label:"A"|"B",id:string) {
    return <label>Signature {label}<select aria-label={"Signature "+label} value={id} onChange={e=>{const s=ordered.find(x=>x.id===e.target.value)!;
      if(label==="A") choose(s.id,(params.get("b") && b?.id) || defaultPartner(s,ordered).id);
      else choose(a?.id??defaultPartner(s,ordered).id,s.id);}}>
      {!ordered.some(s=>s.id===id)&&<option value={id}>{id||"Unavailable"} · unavailable</option>}
      {ordered.map(s=><option key={s.id} value={s.id}>{signatureName(s)} · {s.id}</option>)}</select></label>;
  }
  return <>
    <div className="overlap-layout">
      <section className="overlap-matrix"><header className="tool-section-head"><h3>Pairwise overlap</h3>
        <div className="overlap-matrix-actions"><label>Metric<select aria-label="Overlap metric" value={metric} onChange={e=>update({metric:e.target.value==="shared"?"shared":""})}><option value="jaccard">Jaccard (%)</option><option value="shared">Shared genes</option></select></label><button className="tool-download" onClick={exportMatrix}><Download size={14}/>Matrix CSV</button></div></header>
        <div className="overlap-plot-scroll" tabIndex={0} role="region" aria-label="Scrollable signature overlap matrix">
          <ToolChart label="Signature overlap matrix. Rows are A, columns are B. Choose either signature using the selectors." option={option} height={400}
            onPick={data=>{const cell=data as {a?:string;b?:string};if(cell?.a&&cell?.b)choose(cell.a,cell.b);}}/>
        </div>
        <p className="overlap-key"><span>Rows A · columns B · self on diagonal</span><span>Distinct pairs <b>0</b><i aria-hidden="true"/><b>{metric==="shared"?maximum:maximum.toFixed(1)+"%"}</b></span></p>
      </section>
      <section className="overlap-pair"><header className="tool-section-head"><h3>Selected pair</h3></header>
        <div className="overlap-selects">{select("A",aId)}{select("B",bId)}</div>
        {current && a && b?<><dl className="overlap-result" aria-live="polite"><div><dt>Jaccard similarity</dt><dd>{pct(current.jaccard)}</dd></div>
          <div><dt>Shared / union genes</dt><dd>{current.shared} / {current.union}</dd></div></dl>
          <h4>Direction of shared genes</h4>
          <dl className="overlap-counts"><div><dt>Same</dt><dd>{current.same}</dd></div><div><dt>Opposite</dt><dd>{current.opposite}</dd></div><div><dt>Ambiguous</dt><dd>{current.ambiguous}</dd></div></dl>
          <p className="overlap-unique">Only in A <b>{current.leftOnly}</b> · Only in B <b>{current.rightOnly}</b></p></>
          : <p role="status">The selected signature is unavailable in this release. Choose a listed signature.</p>}
      </section>
    </div>
    {a && b && <><Members key={a.id+"|"+b.id} a={a} b={b} release={release} scope={scope} query={query}
        onQuery={gene=>update({gene})} onScope={s=>update({scope:s==="shared"?"":s})}/>
      <details className="overlap-source"><summary>Definitions and source</summary>
        <p>Jaccard similarity is the shared gene count divided by the union of distinct gene symbols. An ambiguous direction means a shared gene has both up and down entries in at least one signature.</p>
        <dl>{[a,b].map((s,i)=><div key={i}><dt>{i===0?"A":"B"}</dt><dd><Link to={"/signatures/"+s.id}>{s.id}</Link> · {s.library} · source ID {s.originalId} · JSON index {s.sourceIndex} (zero-based)
          <br/>{s.members.size} distinct genes · {s.up} up · {s.down} down</dd></div>)}</dl>
        <a href={SIGNATURE_SOURCE_URL} download>Download signature definitions (JSON)</a> <span>· Release {releaseLabel(release)}</span>
      </details></>}
  </>;
}

export default function SignatureOverlapTool() {
  const {data,error,retry}=useSignatureOverlap();
  useEffect(()=>{setPageTitle("Signature overlap · Tools");},[]);
  return <article className="shell tools-page overlap-page"><ToolNavigation tool="signature-overlap"/>
    <div className="tool-heading"><div><h2>{toolCatalog["signature-overlap"].question}</h2></div></div>
    {error?<div className="tool-load" role="status">Signature definitions could not be loaded. <button className="outline" onClick={retry}>Retry</button></div>
      : !data?<p className="tool-load" role="status">Loading signature definitions…</p>
      : data.signatures.length?<OverlapExplorer signatures={data.signatures} release={data.releaseId}/>:<p role="status">No signature definitions are available in this release.</p>}
  </article>;
}
