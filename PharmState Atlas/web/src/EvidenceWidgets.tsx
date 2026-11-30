import {Download} from "lucide-react";
import type {ReactNode} from "react";
import {sourceUrl} from "./evidenceWorkbenchData";

export function Choice({label,value,options,onChange,format}:{label:string;value:string;options:string[];onChange:(value:string)=>void;format?:(value:string)=>string}) {
  const items=options.includes(value)?options:[value,...options];
  return <label>{label}<select aria-label={label} value={value} onChange={event=>onChange(event.target.value)}>
    {items.map(item=><option key={item} value={item}>{format?format(item):item}</option>)}
  </select></label>;
}
export function Export({count,onClick}:{count:number;onClick:()=>void}) {
  return <button type="button" className="tool-download" disabled={!count} onClick={onClick}><Download size={15}/>Export {count} rows as CSV</button>;
}
export function Metrics({list}:{list:[string,ReactNode][]}) {
  return <dl className="tool-summary">{list.map(([key,value])=><div key={key}><dt>{key}</dt><dd>{value}</dd></div>)}</dl>;
}
export function EmptySelection({message,reset}:{message:string;reset?:()=>void}) {
  return <div className="tool-load" role="status">{message} {reset && <button type="button" className="outline" onClick={reset}>Reset selection</button>}</div>;
}
export function Source({id,children}:{id?:string;children:ReactNode}) {
  return id?<a href={sourceUrl(id)}>{children}</a>:<>{children}</>;
}
export function HeaderRow({columns}:{columns:string[]}) {
  return <thead><tr>{columns.map(label=><th scope="col" key={label}>{label}</th>)}</tr></thead>;
}

