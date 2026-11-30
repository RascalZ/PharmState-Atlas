import {chartTheme,useChartPalette} from "./chartTheme";
import {useEffect, useRef} from "react";
import {init, use, type EChartsCoreOption} from "echarts/core";
import {BarChart, ScatterChart, LineChart, BoxplotChart, HeatmapChart} from "echarts/charts";
import {GridComponent, TooltipComponent, LegendComponent, MarkLineComponent, MarkAreaComponent, DatasetComponent, VisualMapComponent} from "echarts/components";
import {CanvasRenderer} from "echarts/renderers";
import type {FigureResponse, Metric, Panel} from "./FigureData";

use([GridComponent, TooltipComponent, LegendComponent, MarkLineComponent, MarkAreaComponent, DatasetComponent,
  BarChart, ScatterChart, LineChart, BoxplotChart, HeatmapChart, VisualMapComponent, CanvasRenderer]);

export interface ToolProps {
  datasets:Partial<Record<Panel,FigureResponse>>;
  study:string;
  params:URLSearchParams;
  update:(fields:Record<string,string>)=>void;
  select:(panel:Panel,row:number,metric?:Metric)=>void;
}
export function ToolChart({option,height=310,label,onPick}:{
  option:EChartsCoreOption; height?:number; label:string; onPick?:(data:unknown)=>void;
}) {
  const c=useChartPalette();
  const mount=useRef<HTMLDivElement>(null);
  const chart=useRef<ReturnType<typeof init> | undefined>(undefined);
  const handler=useRef(onPick);
  useEffect(()=>{handler.current=onPick;},[onPick]);
  useEffect(()=>{
    const node=mount.current;
    if (!node) return;
    const instance=init(node,chartTheme(c),{renderer:"canvas"});
    chart.current=instance;
    instance.on("click", event=>handler.current?.(event.data));
    const observer=new ResizeObserver(()=>instance.resize());
    observer.observe(node);
    return ()=>{observer.disconnect(); instance.dispose(); chart.current=undefined;};
  },[c]);
  useEffect(()=>{chart.current?.setOption({animation:false,...option},true);},[option,c]);
  return <div ref={mount} role="img" aria-label={label} className="tool-chart" style={{height}}/>;
}

export function downloadCsv(filename:string, headers:string[], rows:(string|number|null)[][]) {
  function cell(value:string|number|null) {
    if (value == null) return "";
    if (typeof value === "number") return Number.isFinite(value) ? String(value) : "";
    const safe=/^\s*[+=@-]|^[\t\r\n]/.test(value) ? "'" + value : value;
    return '"' + safe.replaceAll('"','""') + '"';
  }
  const content=[headers,...rows].map(row=>row.map(cell).join(",")).join("\r\n");
  const url=URL.createObjectURL(new Blob(["\uFEFF",content,"\r\n"],{type:"text/csv;charset=utf-8"}));
  const a=document.createElement("a");
  a.href=url; a.download=filename; document.body.appendChild(a); a.click(); a.remove();
  window.setTimeout(()=>URL.revokeObjectURL(url),1000);
}

