import {useState, type ReactNode} from "react";
import {Link, useLocation} from "react-router-dom";
import {ArrowRight, ChevronRight, ExternalLink} from "lucide-react";
import {useCatalog} from "./App";
import {EvidenceSort, EvidenceTable} from "./EvidenceTable";
import {useEvidencePage} from "./searchEvidence";
import {evidenceText} from "./evidenceText";
import {evidenceStudies,toolCatalog,type EvidenceToolKey} from "./toolLinks";
import "./entity-detail.css";

export function External({href,children}: {href:string;children:ReactNode}) {
  return <a className="entity-external" href={href} target="_blank" rel="noopener noreferrer">{children}<ExternalLink size={13} aria-hidden="true"/></a>;
}

export function Breadcrumb({category,current}: {category:"Studies"|"Drugs"|"Signatures"|"Donors";current:string}) {
  return <nav className="study-breadcrumb" aria-label="Breadcrumbs">
    <Link to="/browse">Browse</Link><ChevronRight size={13} aria-hidden="true"/>
    <Link to={"/browse?view=" + category.toLowerCase()}>{category}</Link><ChevronRight size={13} aria-hidden="true"/>
    <span aria-current="page">{current}</span>
  </nav>;
}

export function EvidenceToolLinks({scope}:{scope:Record<string,string>}) {
  const location=useLocation();
  const keys=(Object.keys(evidenceStudies) as EvidenceToolKey[]).filter(key=>!scope.study || evidenceStudies[key].includes(scope.study));
  if (!keys.length) return null;
  return <nav aria-label="Related analysis tools" className="entity-source-line">{keys.map(key=><Link key={key}
    to={"/tools/"+key+"?"+new URLSearchParams(scope)} state={{from:location.pathname+location.search}}>{toolCatalog[key].name}</Link>)}</nav>;
}

export function DataState({error,retry}: {error?:unknown;retry:()=>void}) {
  return <p className="entity-state" role={error ? "alert" : "status"}>{error ? <>Data are temporarily unavailable. <button className="outline" onClick={retry}>Retry</button></> : "Loading data…"}</p>;
}

export function Stats({values}: {values:{label:string;value:number;url:string}[]}) {
  return <div className="entity-stats">{values.map(({label,value,url}) => {
    const content = <><strong>{value.toLocaleString()}</strong><span>{label}</span></>;
    return url.startsWith("#") ? <a href={url} key={label}>{content}</a> : <Link to={url} key={label}>{content}</Link>;
  })}</div>;
}

export function StudyLinks({counts}: {counts:Map<string,number>}) {
  const {studies} = useCatalog();
  return <section className="entity-section" id="related-studies"><h2>Linked studies</h2>
    <ul className="entity-links">{studies.filter(s => counts.has(s.slug)).map(s => <li key={s.slug}>
      <Link to={"/studies/" + encodeURIComponent(s.slug)}><strong>{s.name}</strong><span>{s.cancer} · {s.model}</span><small>{counts.get(s.slug)} records</small></Link>
    </li>)}</ul>
  </section>;
}

export function EvidencePreview({field,value}: {field:"study"|"drug"|"donor";value:string}) {
  const [type,setType] = useState("");
  const [sort,setSort] = useState({field:"",order:"asc"});
  const loc = useLocation();
  const params = new URLSearchParams({[field]:value});
  if (type) params.set("type",type);
  if (sort.field) {params.set("sort",sort.field); params.set("order",sort.order);}
  const all = "/search?" + params;
  params.set("pageSize","10");
  const {data,lastPage,error,retry} = useEvidencePage(params.toString());
  const types = (data ?? lastPage)?.facets.type ?? [];
  return <section className="entity-section entity-evidence" id="evidence">
    <div className="entity-section-head"><h2>Linked evidence{data && <small> {data.total} records</small>}</h2>
      {data && data.total > 0 && <Link to={all}>View all <ArrowRight size={15}/></Link>}
    </div>
    {(types.length > 0 || type) && <div className="entity-tools"><label>Evidence type <select value={type} onChange={e => setType(e.target.value)}>
      <option value="">All</option>{types.map(t => <option key={t.value} value={t.value}>{evidenceText(t.label)} ({t.count})</option>)}</select></label>
      <EvidenceSort sort={sort.field} order={sort.order} onChange={(field,order) => setSort({field,order})}/>
    </div>}
    {!data ? <DataState error={error} retry={retry}/> : data.items.length > 0 ?
      <EvidenceTable key={params.toString()} page={data} from={loc.pathname + loc.search}/> :
      <p className="entity-state">No matching records</p>}
  </section>;
}
