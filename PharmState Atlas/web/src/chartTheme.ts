import {useMemo,useSyncExternalStore} from "react";
import "./chart-theme.css";

function observeTheme(callback:()=>void) {
  const observer=new MutationObserver(callback);
  observer.observe(document.documentElement,{attributes:true,attributeFilter:["data-theme"]});
  return ()=>observer.disconnect();
}
function currentTheme() {
  return document.documentElement.dataset.theme ?? "light";
}
function readPalette() {
  const css=getComputedStyle(document.documentElement);
  const token=(name:string)=>css.getPropertyValue("--"+name).trim();
  return {
    accent:token("accent"),ink:token("ink"),muted:token("muted"),paper:token("paper"),sheet:token("sheet"),
    grid:token("plot-grid"),axis:token("plot-axis"),band:token("plot-band"),copper:token("plot-copper"),
    heatLow:token("plot-heat-low"),heatHigh:token("plot-heat-high"),sans:token("sans"),mono:token("mono"),
    series:["accent","plot-sage","plot-blue","plot-copper","plot-violet","plot-gold","plot-rose"].map(token)
  };
}
export type ChartPalette=ReturnType<typeof readPalette>;
export function useChartPalette() {
  const theme=useSyncExternalStore(observeTheme,currentTheme);
  return useMemo(readPalette,[theme]);
}

export function chartTheme(c:ChartPalette) {
  const axis={
    nameTextStyle:{color:c.muted,fontFamily:c.sans},
    axisLabel:{color:c.muted,fontSize:11},
    axisLine:{lineStyle:{color:c.axis}},
    axisTick:{lineStyle:{color:c.axis}},
    splitLine:{lineStyle:{color:c.grid}}
  };
  return {
    color:c.series,backgroundColor:"transparent",
    textStyle:{color:c.ink,fontFamily:c.sans},
    categoryAxis:axis,valueAxis:axis,
    legend:{textStyle:{color:c.muted},pageTextStyle:{color:c.muted},pageIconColor:c.ink,pageIconInactiveColor:c.grid},
    tooltip:{backgroundColor:c.sheet,borderColor:c.axis,textStyle:{color:c.ink,fontFamily:c.sans}},
    axisPointer:{lineStyle:{color:c.axis},label:{backgroundColor:c.ink,color:c.paper}}
  };
}
