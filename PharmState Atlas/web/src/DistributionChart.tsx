import {chartTheme,useChartPalette} from "./chartTheme";
import { useEffect, useMemo, useRef } from "react";
import { Link, useNavigate } from "react-router-dom";
import { init, use } from "echarts/core";
import { BarChart } from "echarts/charts";
import { GridComponent, TooltipComponent } from "echarts/components";
import { CanvasRenderer } from "echarts/renderers";
import { groupCounts, type Study } from "./catalog";

use([BarChart, GridComponent, TooltipComponent, CanvasRenderer]);

function categoryLabel(name: string) {
  return name === "Registered subset" ? "Registered subset (unspecified)" : name;
}

export default function DistributionChart({studies, field}: {studies: Study[]; field: "cancer" | "model"}) {
  const c=useChartPalette();
  const el = useRef<HTMLDivElement>(null);
  const navigate = useNavigate();
  const groups = useMemo(() => groupCounts(studies, field), [studies, field]);
  useEffect(() => {
    if (!el.current || !groups.length) return;
    const node = el.current;
    const chart = init(node, chartTheme(c), {renderer: "canvas"});
    chart.setOption({
      animation: false,
      grid: {left: 6, right: 38, top: 8, bottom: 8, containLabel: true},
      tooltip: {trigger: "item", renderMode: "richText", formatter: "{b} · {c} studies"},
      xAxis: {type: "value", min: 0, show: false},
      yAxis: {
        type: "category", inverse: true, data: groups.map(([name]) => name),
        axisTick: {show: false}, axisLine: {show: false},
        axisLabel: {fontSize: 12, color: c.muted, margin: 10, interval: 0, formatter: (name:string)=>name === "Registered subset" ? "Registered subset\n(unspecified)" : name}
      },
      series: [{
        type: "bar", name: "Studies", data: groups.map(([, count]) => count), barMaxWidth: 11,
        itemStyle: {color: c.accent, borderRadius: [0, 2, 2, 0]},
        emphasis: {itemStyle: {color: c.accent}},
        label: {show: true, position: "right", color: c.ink, fontSize: 12}
      }]
    });
    chart.on("click", point => {
      if (typeof point.name === "string") navigate("/browse?" + new URLSearchParams({[field]: point.name}));
    });
    const observer = new ResizeObserver(() => chart.resize());
    observer.observe(node);
    return () => { observer.disconnect(); chart.dispose(); };
  }, [groups, navigate, c]);
  return <>
    <div ref={el} role="img" aria-label={groups.map(([name, count]) => categoryLabel(name) + " " + count + " studies").join(", ")}
      style={{height: groups.length * 31 + 16}}/>
    <details className="chart-data">
      <summary>Explore studies by category</summary>
      <ul>{groups.map(([name, count]) => <li key={name}>
        <Link to={"/browse?" + new URLSearchParams({[field]: name})}>{categoryLabel(name)}<span>{count} studies</span></Link>
      </li>)}</ul>
    </details>
  </>;
}
