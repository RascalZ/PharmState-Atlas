import {useChartPalette,type ChartPalette} from "./chartTheme";
import {lazy,Suspense,useEffect,useMemo,useState} from "react";
import {Link,useSearchParams} from "react-router-dom";
import type {EChartsCoreOption} from "echarts/core";
import {ChartNoAxesCombined,Table2} from "lucide-react";
import {useAtlas,donorSearch,type AtlasData} from "./atlasData";
import {setPageTitle,releaseLabel} from "./brand";
import "./atlas-directory.css";
import "./statistics.css";

const AtlasChart=lazy(()=>import("./AtlasChart"));
const search=(params:Record<string,string>)=>"/search?"+new URLSearchParams(params);
const browse=(params:Record<string,string>)=>"/browse?"+new URLSearchParams(params);
interface Plot {config:EChartsCoreOption; height:number; minWidth?:number; columns:string[]; rows:{labels:string[]; count:number; href:string}[]}

function ChartSection({title,choices,value,choose,plot}:{title:string;choices:Record<string,string>;value:string;choose:(value:string)=>void;plot:Plot}) {
  const [asTable,setTable]=useState(false);
  const [page,setPage]=useState(0);
  const pageCount=Math.ceil(plot.rows.length/25),current=Math.min(page,Math.max(0,pageCount-1));
  return <section className="atlas-plot-section">
    <header><h2>{title}{title!==plot.columns.at(-1) && <small>{plot.columns.at(-1)}</small>}</h2><div className="atlas-plot-tools">
      <select aria-label={title+" dimension"} value={value} onChange={e=>{setPage(0);choose(e.target.value);}}>{Object.entries(choices).map(([id,label])=>
        <option key={id} value={id}>{label}</option>)}</select>
      <button aria-label={(asTable?"Show chart for ":"Show data table for ")+title} onClick={()=>setTable(!asTable)}>{asTable?<ChartNoAxesCombined size={17}/>:<Table2 size={17}/>}
        {asTable?"Chart":"Table"}</button>
    </div></header>
    {asTable ? <><div className="atlas-plot-data atlas-table-wrap"><table className="atlas-entity-table"><thead><tr>
      {plot.columns.map(label=><th scope="col" key={label}>{label}</th>)}</tr></thead><tbody>
      {plot.rows.slice(current*25,current*25+25).map((row,i)=><tr key={i}>{row.labels.map((label,j)=><td key={j}>{label}</td>)}
        <td><Link to={row.href}>{row.count}</Link></td></tr>)}</tbody></table></div>
      {pageCount>1 && <nav aria-label={title+" table pagination"} className="study-pagination">
        <button onClick={()=>setPage(current-1)} disabled={!current}>Previous</button><span>{current+1} / {pageCount}</span>
        <button onClick={()=>setPage(current+1)} disabled={current+1>=pageCount}>Next</button>
      </nav>}</> :
      <Suspense fallback={<p role="status">Loading chart…</p>}><AtlasChart label={title+" · "+choices[value]} config={plot.config} height={plot.height} minWidth={plot.minWidth}/></Suspense>}
  </section>;
}
const categoryAxis={axisTick:{show:false},axisLabel:{fontSize:11,interval:0}};
function rgb(hex:string) {
  return [1,3,5].map(i=>parseInt(hex.slice(i,i+2),16));
}
type Datum={name:string;value:number|number[];href:string};
function tip({data}: {data:Datum}) {
  return data.name+"  "+(Array.isArray(data.value)?data.value[data.value.length-1]:data.value);
}
const tooltip={trigger:"item",renderMode:"richText",formatter:tip};

function matrix(data:AtlasData,mode:string,c:ChartPalette):Plot {
  const isDisease=mode==="disease",isDrug=mode==="drug";
  const y=isDisease?[...new Set(data.studies.map(s=>s.disease))]:data.studies.map(s=>s.name);
  const x=isDisease?[...new Set(data.studies.map(s=>s.model))]:isDrug?data.drugs.map(d=>d.label):data.signatures.map(s=>s.id);
  const rows:Plot["rows"]=[];
  const low=rgb(c.heatLow), high=rgb(c.heatHigh);
  const cells=y.flatMap((a,iy)=>x.map((b,ix)=>{
    const s=data.studies[iy];
    const count=isDisease ? data.studies.filter(st=>st.disease===a && st.model===b).length :
      isDrug ? s.drugs[data.drugs[ix].id] ?? 0 : s.signatures[b] ?? 0;
    const href=isDisease ? browse({view:"studies",cancer:a,model:b}):search({study:s.slug,[isDrug?"drug":"signature"]:isDrug?data.drugs[ix].id:b});
    rows.push({labels:[a,b],count,href});
    // A logarithmic colour scale keeps low nonzero counts visible; labels and links retain exact counts.
    const strength=count?Math.min(1,(Math.log10(count+1)/Math.log10(data.totals.records+1))):0;
    const color=low.map((channel,i)=>Math.round(channel+(high[i]-channel)*strength));
    const hue=count===0?c.paper:`rgb(${color.join(",")})`;
    const light=color.map(c=>c<=10?c/3294.6:((c/255+.055)/1.055)**2.4);
    const luminance=.2126*light[0]+.7152*light[1]+.0722*light[2];
    return {name:a+" · "+b,value:[ix,iy,count],href,itemStyle:{color:hue,borderWidth:2,borderColor:c.sheet},
      label:{color:count===0?c.muted:luminance<.179?"#fff":"#181114"}};
  }));
  const rotate=mode==="signature" || isDisease;
  return {rows,columns:[isDisease?"Disease":"Study",isDisease?"Model":isDrug?"Drug":"Signature",isDisease?"Registered studies":"Evidence records"],
    height:y.length*28+(rotate?110:66),minWidth:mode==="signature"?780:isDisease?610:590,config:{
      tooltip,grid:{left:8,right:16,top:12,bottom:16,containLabel:true},
      xAxis:{type:"category",data:x,...categoryAxis,axisLabel:{...categoryAxis.axisLabel,rotate:rotate?30:0}},
      yAxis:{type:"category",data:y,inverse:true,...categoryAxis},
      visualMap:{show:false,min:0,max:Math.max(1,...rows.map(r=>r.count)),dimension:2},
      series:[{type:"heatmap",data:cells,label:{show:true,fontSize:11,formatter:(p:{value:number[]})=>String(p.value[2])},emphasis:{itemStyle:{borderColor:c.accent}}}]
    }};
}

function donorPlot(data:AtlasData,mode:string,c:ChartPalette):Plot {
  if (mode==="scatter") {
    const studies=data.studies.filter(s=>s.donors);
    const rows=data.donors.map(d=>({labels:[studies.find(s=>s.slug===d.study)!.name,d.id],count:d.records,href:donorSearch(d)}));
    const scatter:Datum[]=[];
    studies.forEach((study,i)=>{
      const members=data.donors.filter(d=>d.study===study.slug);
      members.forEach((d,j)=>{
        const offset=(j-(members.length-1)/2)*.7/Math.max(members.length,1);
        scatter.push({name:study.name+" · "+d.id,value:[i+offset,d.records],href:donorSearch(d)});
      });
    });
    return {rows,columns:["Study","Donor","Individual evidence records"],height:285,minWidth:600,config:{tooltip,grid:{left:44,right:32,bottom:48,top:25},
      xAxis:{type:"value",min:-1,max:studies.length,interval:1,splitLine:{show:false},axisLabel:{formatter:(n:number)=>studies[n]?.name ?? "",fontSize:10}},
      yAxis:{type:"value",minInterval:1},series:[{type:"scatter",symbolSize:8,itemStyle:{color:c.accent},data:scatter}]}};
  }
  const byStudy=mode==="study";
  const names=byStudy?data.studies.map(s=>s.name):[...new Set(data.studies.map(s=>s.disease))];
  const rows=names.map((name,i)=>({labels:[name],count:byStudy?data.studies[i].donors:data.studies.filter(s=>s.disease===name).reduce((n,s)=>n+s.donors,0),
    href:byStudy?browse({view:"donors",study:data.studies[i].slug}):browse({view:"donors",cancer:name})}));
  return {rows,columns:[byStudy?"Study":"Disease","Donors with individual records"],height:Math.max(200,names.length*24+32),minWidth:330,
    config:{tooltip,grid:{left:112,right:32,top:8,bottom:20},xAxis:{type:"value",show:false},yAxis:{type:"category",data:names,inverse:true,...categoryAxis},
      series:[{type:"bar",barMaxWidth:13,itemStyle:{color:c.accent,borderRadius:[0,2,2,0]},label:{show:true,position:"right",color:c.ink},
        data:rows.map(r=>({name:r.labels[0],value:r.count,href:r.href}))}]}};
}
function evidencePlot(data:AtlasData,mode:string,c:ChartPalette):Plot {
  const rows=data.types.map(t=>({labels:[t.label],count:t.records,href:search({type:t.id})}));
  if (mode==="type") return {rows,columns:["Type","Evidence records"],height:280,config:{tooltip,color:c.series,
    legend:{type:"scroll",bottom:0,textStyle:{fontSize:11}},series:[{type:"pie",center:["50%","42%"],radius:["33%","65%"],
      minShowLabelAngle:12,label:{formatter:"{b}\n{c}",color:c.ink,fontSize:11},data:rows.map(r=>({name:r.labels[0],value:r.count,href:r.href}))}]}};
  const byStatus=Object.entries(data.statuses),statusRows:Plot["rows"]=[];
  const series=byStatus.map(([status,label])=>({type:"bar",stack:"records",name:label,barMaxWidth:16,
    data:data.types.map(t=>{
      const count=t.statuses[status]??0,href=search({type:t.id,status});
      if (count) statusRows.push({labels:[t.label,label],count,href});
      return {name:t.label+" · "+label,value:count,href};
    })}));
  return {rows:statusRows,columns:["Type","Record status","Evidence records"],height:305,minWidth:445,config:{tooltip,color:c.series,
    legend:{type:"scroll",bottom:0,textStyle:{fontSize:11}},grid:{left:135,right:26,top:12,bottom:60},
    xAxis:{type:"value",minInterval:1},yAxis:{type:"category",data:data.types.map(t=>t.label),inverse:true,...categoryAxis},series}};
}

export default function Statistics() {
  const {data,error,retry}=useAtlas();
  const c=useChartPalette();
  const [params,setParams]=useSearchParams();
  const [donor,setDonor]=useState("study"),[evidence,setEvidence]=useState("type");
  const dimension=["drug","signature","disease"].includes(params.get("matrix")??"")?params.get("matrix")!:"drug";
  const coverage=useMemo(()=>data && matrix(data,dimension,c),[data,dimension,c]);
  const donorData=useMemo(()=>data && donorPlot(data,donor,c),[data,donor,c]);
  const evidenceData=useMemo(()=>data && evidencePlot(data,evidence,c),[data,evidence,c]);
  useEffect(()=>{setPageTitle("Statistics");},[]);
  return <article className="shell atlas-statistics"><h1>Statistics</h1>
    {!data || !coverage || !donorData || !evidenceData ? <p role="status">{error ? <>The data could not be loaded. <button onClick={retry}>Retry</button></> : "Loading statistics…"}</p> :
      <>
        <ChartSection title="Coverage matrix" choices={{drug:"Study × drug",signature:"Study × signature",disease:"Disease × model"}} value={dimension}
          choose={v=>setParams({matrix:v})} plot={coverage}/>
        <div className="atlas-plots-two"><ChartSection title="Donors with individual records" choices={{study:"By study",disease:"By disease",scatter:"Donor × evidence count"}}
          value={donor} choose={setDonor} plot={donorData}/>
          <ChartSection title="Evidence distribution" choices={{type:"Evidence type",status:"Record status"}} value={evidence} choose={setEvidence} plot={evidenceData}/></div>
        <section className="atlas-plot-section"><header><h2>Scoring method coverage</h2><span>Study-specific donors with reportable readouts</span></header>
          <div className="atlas-table-wrap"><table className="atlas-entity-table"><thead><tr><th>Study</th><th>UCell</th><th>Beyondcell</th><th>Concordant grouping</th></tr></thead>
          <tbody>{data.studies.filter(s=>s.ucell || s.beyondcell).map(s=><tr key={s.slug}><td><Link to={"/studies/"+s.slug}>{s.name}</Link></td>
            <td>{s.ucell}</td><td>{s.beyondcell}</td><td>{s.joint}</td></tr>)}</tbody></table></div></section>
        <section className="atlas-plot-section"><header><h2>Directional agreement in oxaliplatin joint-low fractions</h2><span>Within-donor high-minus-low differences from UCell and Beyondcell</span></header>
          <div className="atlas-table-wrap"><table className="atlas-entity-table"><thead><tr><th>Study</th><th>Eligible under both methods</th><th>Same direction</th><th>Opposite directions</th><th>Includes a zero difference</th></tr></thead>
          <tbody>{data.studies.filter(s=>s.jointLowAgreement.paired).map(s=><tr key={s.slug}><td>
            <Link state={{from:"/statistics"}} to={"/tools/joint-low?"+new URLSearchParams({method:"paired",study:s.slug})}>{s.name}</Link></td>
            <td>{s.jointLowAgreement.paired}</td><td>{s.jointLowAgreement.same}</td><td>{s.jointLowAgreement.opposite}</td><td>{s.jointLowAgreement.zero}</td>
          </tr>)}</tbody></table></div></section>
        <section className="atlas-version"><h2>Data release</h2><div><time>{data.checkedOn}</time> <Link to="/download">{releaseLabel(data.releaseId)}</Link>
          <span>{data.totals.studies} studies · {data.totals.records} evidence records</span></div></section>
      </>}
  </article>;
}
