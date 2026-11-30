import {chartTheme,useChartPalette} from "./chartTheme";
import {useEffect,useRef} from "react";
import {useNavigate} from "react-router-dom";
import {init,use,type EChartsCoreOption} from "echarts/core";
import {BarChart,HeatmapChart,ScatterChart,PieChart} from "echarts/charts";
import {GridComponent,TooltipComponent,VisualMapComponent,LegendComponent} from "echarts/components";
import {CanvasRenderer} from "echarts/renderers";

use([GridComponent,TooltipComponent,VisualMapComponent,LegendComponent,CanvasRenderer,BarChart,HeatmapChart,ScatterChart,PieChart]);
export default function AtlasChart({config,height,minWidth=0,label}:{config:EChartsCoreOption;height:number;minWidth?:number;label:string}) {
  const c=useChartPalette();
  const el=useRef<HTMLDivElement>(null);
  const navigate=useNavigate();
  useEffect(() => {
    const node=el.current;
    if (!node) return;
    const chart=init(node,chartTheme(c),{renderer:"canvas"});
    chart.setOption({animation:false,...config});
    chart.on("click",event=>{
      const point=event.data as {href?:string}|undefined;
      if (point?.href) navigate(point.href);
    });
    const observer=new ResizeObserver(()=>chart.resize());
    observer.observe(node);
    return ()=>{observer.disconnect();chart.dispose();};
  },[config,navigate,c]);
  return <div className="atlas-chart-wrap"><div ref={el} role="img" aria-label={label} style={{height,minWidth}}/></div>;
}
