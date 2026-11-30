import {chartTheme,useChartPalette,type ChartPalette} from "./chartTheme";
import { useEffect, useRef } from "react";
import { init, use, type ECharts } from "echarts/core";
import { ScatterChart, LineChart } from "echarts/charts";
import { GridComponent, MarkLineComponent, TooltipComponent } from "echarts/components";
import { CanvasRenderer } from "echarts/renderers";
import type { EChartsOption, ScatterSeriesOption, LineSeriesOption } from "echarts";
import { donorName, pretty, rowName, studyName, type FigureRow, type Metric, type Panel, type Selection } from "./FigureData";
use([ScatterChart,LineChart,GridComponent,MarkLineComponent,TooltipComponent,CanvasRenderer]);


type Props={panel:Panel;rows:FigureRow[];metric:Metric;selection:Selection|null;onSelect:(s:Selection)=>void};
type Mark={value:[number,string]; row:number; metric:Metric; title:string; symbol:string; symbolSize:number; symbolOffset:[number,number]; itemStyle:{color:string;borderColor:string;borderWidth:number;opacity:number}};
const range:Record<Metric,[number,number,number]>={
  value:[-.05,.25,.05],rna:[-.05,.20,.05],atac:[-.1,.6,.1],highPct:[0,25,5],lowPct:[0,25,5]
};
function rowLabel(r:FigureRow,panel:Panel){
  if(panel==="1A"||panel==="1B")return studyName(r.studySlug);
  if(panel==="1C")return donorName(r.donor);
  const short=donorName(r.donor).replace(/^HCM-[A-Z]+-(\d+)-C25$/,"$1");
  const cohort=r.studySlug==="krieger"?"Krieger":"HCMI";
  const flag=!r.plotted?" · Insufficient support":r.modelStatus==="HOLD_conditional"?" · Zero events":"";
  return cohort+" · "+short+flag;
}
function getOption({panel,rows,metric,selection}:Props,width:number,c:ChartPalette):EChartsOption{
  const labels=[...new Set(rows.map(r=>rowLabel(r,panel)))];
  const compact=width<480, left=panel==="2"?(compact?128:158):(compact?80:98);
  const [min,max,interval] = panel==="1B"?[-.1,.2,.05]:range[metric];
  const scatter:Mark[]=[];
  const connectors:LineSeriesOption[]=[];
  const lanes=new Map<string,{x:number;dy:number}[]>();
  const groupPlot=panel==="1A"||panel==="1B";
  function offset(category:string, x:number, size:number,id:number){
    if(!groupPlot)return 0;
    const used=lanes.get(category) || [];
    const px=(x-min)/(max-min)*Math.max(1,width-left-30);
    const steps=panel==="1B"?12:3;
    const offsets=[0,...Array.from({length:steps},(_,i)=>[(i+1)*size,-(i+1)*size]).flat()];
    const dy=offsets.find(d=>used.every(p=>Math.hypot(px-p.x,d-p.dy)>=size)) ?? offsets[id%offsets.length];
    used.push({x:px,dy});lanes.set(category,used);return dy;
  }
  function mark(r:FigureRow,m:Metric,x:number,shape:string,color:string,size:number,label:string){
    const selected=r.sourceRow===selection?.row && (!selection.metric || m===selection.metric);
    const category=rowLabel(r,panel);
    scatter.push({value:[x,category],row:r.sourceRow,metric:m,title:studyName(r.studySlug)+" · "+rowName(panel,r)+"\n"+label+" "+pretty(x,m.endsWith("Pct")?3:5)+(m.endsWith("Pct")?"%":""),
      symbol:shape,symbolSize:selected?size+3:size,symbolOffset:[0,offset(category,x,panel==="1B"?4.1:7.2,r.sourceRow)],
      itemStyle:{color,borderColor:selected?c.ink:c.sheet,borderWidth:selected?1.8:.6,opacity:(panel==="1B" && r.kind==="control" && !selected) ? .73 : 1}});
  }
  for(const r of rows){
    if(!r.plotted)continue;
    if(panel==="2"){
      if(r.highPct!=null && r.lowPct!=null){
        const y=rowLabel(r,panel);
        connectors.push({type:"line",silent:true,animation:false,showSymbol:false,lineStyle:{color:c.axis,width:1.4},data:[[r.lowPct,y],[r.highPct,y]],z:1,tooltip:{show:false}});
        mark(r,"lowPct",r.lowPct,"triangle",c.copper,9,"Low group");
        mark(r,"highPct",r.highPct,"circle",c.accent,9,"High group");
      }
    }else if(r[metric]!=null){
      const real=panel==="1B" && r.kind==="real";
      const shape=real?"diamond":"circle";
      const color=real?c.copper:c.accent;
      const size=real?15:panel==="1B"?5.8:9;
      const name=metric==="rna"?"Cell-cycle RNA difference":metric==="atac"?"Motif accessibility difference":"Cell-cycle RNA difference";
      mark(r,metric,r[metric] as number,shape,color,size,name);
    }
  }
  // Draw the reference signature and selected point above the dense control cloud.
  scatter.sort((a,b)=>(Number(a.symbol==="diamond") + 2*Number(a.row===selection?.row))-(Number(b.symbol==="diamond") + 2*Number(b.row===selection?.row)));
  const series:ScatterSeriesOption={
    name:"Point estimates",type:"scatter",data:scatter,z:4,emphasis:{scale:1.28},animation:false,
    ...(panel==="2"?{}:{markLine:{symbol:"none",silent:true,lineStyle:{color:c.axis,type:"dashed",width:1.2},label:{show:false},data:[{xAxis:0}]}})
  };
  return {animation:false,grid:{top:12,bottom:35,left,right:compact?19:30},
    tooltip:{trigger:"item",confine:true,renderMode:"richText",formatter:p=>(Array.isArray(p)?"":(p.data as Mark)?.title)||""},
    xAxis:{type:"value",position:"bottom",min,max,interval,axisLabel:{fontSize:11,color:c.muted,hideOverlap:true,formatter:(v:number)=>metric.endsWith("Pct")?v+"%":v.toFixed(2).replace(/^-/,"−")},splitLine:{lineStyle:{color:c.grid,type:"dotted"}}},
    yAxis:{type:"category",inverse:true,data:labels,axisLine:{show:false},axisTick:{show:false},axisLabel:{interval:0,color:c.muted,fontSize:compact?10:12}},
    series:[...connectors,series]};
}
export default function FigureChart(props:Props){
  const {panel,metric,rows}=props;
  const c=useChartPalette();
  const node=useRef<HTMLDivElement>(null);
  const chart=useRef<ECharts|null>(null);
  const latest=useRef(props);latest.current=props;
  const labels=new Set(rows.map(r=>rowLabel(r,panel)));
  const height= Math.max(panel==="1B"?179:155,labels.size*(panel==="1B"?112:panel==="1A"?56:panel==="1C"?31:26)+49);
  useEffect(()=>{
    if(!node.current)return;
    const el=node.current, instance=init(el,chartTheme(c),{renderer:"canvas"});
    chart.current=instance;
    instance.on("click",p=>{
      const d=p.data as Mark|undefined;
      if(d?.row)latest.current.onSelect({row:d.row,metric:d.metric});
    });
    const observer=new ResizeObserver(()=>{instance.resize();instance.setOption(getOption(latest.current,el.clientWidth,c),true);});
    observer.observe(el);
    return ()=>{observer.disconnect();instance.dispose();chart.current=null;};
  },[c]);
  useEffect(()=>{
    if(chart.current && node.current)chart.current.setOption(getOption(props,node.current.clientWidth,c),true);
  },[panel,rows,metric,props.selection?.row,props.selection?.metric,c]);
  const chartName = panel === "1C" ? (metric === "rna" ? "Cell-cycle RNA difference by donor" : "E2F-like motif accessibility difference in the same donor") :
    panel === "1B" ? "Donor means for observed signatures and matched gene sets by study" : panel === "2" ? "Observed joint-low fractions in high and low groups by donor" : "Donor-level cell-cycle RNA differences by study";
  return <div className="fig-echart" style={{height}} ref={node} role="img" aria-label={chartName+". Switch to the data table to inspect individual records."} />;
}

