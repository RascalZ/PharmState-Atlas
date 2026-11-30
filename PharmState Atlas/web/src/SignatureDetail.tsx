import {useEffect, useMemo, useState} from "react";
import {Link,useParams} from "react-router-dom";
import {ChevronLeft,ChevronRight,Download,Search} from "lucide-react";
import {siteUrl} from "./siteUrl";
import {NotFound} from "./App";
import {useAtlas} from "./atlasData";
import {setPageTitle} from "./brand";
import {overlapUrl} from "./toolLinks";
import {Breadcrumb,DataState,External,EvidenceToolLinks,Stats,StudyLinks} from "./EntityEvidence";

interface Gene {symbol:string; direction:"up"|"down"}
interface Definition {id:string; source:string; drug:string; genes:Gene[]; library:string; originalId:string; sourceFile:string; releaseId:string}

function exportGenes(def:Definition) {
  const rows = [["signature","source","gene","direction"],...def.genes.map(g => [def.id,def.source,g.symbol,g.direction])];
  const cell = (s:string) => '"' + (/^\s*[=+@-]/.test(s) ? "'" + s : s).replaceAll('"','""') + '"';
  return "data:text/csv;charset=utf-8," + encodeURIComponent("\uFEFF" + rows.map(row => row.map(cell).join(",")).join("\r\n") + "\r\n");
}

function GeneGroup({genes,direction,signature}: {genes:Gene[];direction:"up"|"down";signature:string}) {
  const [page,setPage] = useState(1);
  const label = direction === "up" ? "Upregulated" : "Downregulated";
  const pages = Math.ceil(genes.length / 20);
  return <div className={"gene-group gene-group-" + direction}><div className="gene-head"><h3>{label} members <small>{genes.length}</small></h3>
    {pages > 1 && <div className="gene-pager"><button type="button" disabled={page === 1} onClick={() => setPage(page-1)} aria-label={"Previous " + label.toLowerCase() + " member page"}><ChevronLeft size={15}/></button>
      <span>{page}/{pages}</span><button type="button" disabled={page >= pages} onClick={() => setPage(page+1)} aria-label={"Next " + label.toLowerCase() + " member page"}><ChevronRight size={15}/></button></div>}
    </div><ul>{genes.slice((page-1)*20,page*20).map(g => <li key={g.symbol}><Link to={"/search?" + new URLSearchParams({signature,gene:g.symbol})}>{g.symbol}</Link></li>)}</ul>
  </div>;
}

function Members({def}: {def:Definition}) {
  const [query,setQuery] = useState("");
  const term = query.trim().toUpperCase();
  const matching = def.genes.filter(g => g.symbol.toUpperCase().includes(term));
  const exact = term && matching.some(g => g.symbol.toUpperCase() === term);
  const csv = useMemo(() => exportGenes(def), [def]);
  return <section className="entity-section" id="signature-genes"><div className="entity-section-head"><h2>Signature members</h2>
    <div className="signature-member-actions">
      <Link to={overlapUrl(def.id)} state={{from:"/signatures/"+def.id}}>Compare signatures</Link>
      <a href={csv} download={def.id + "-genes.csv"}><Download size={15}/>Export all members</a>
    </div></div>
    <div className="gene-query"><Search size={16} aria-hidden="true"/><input type="search" spellCheck={false} aria-label="Search signature member genes" placeholder="Gene symbol" value={query} onChange={e => setQuery(e.target.value)}/>
      {term && <span role="status">{matching.length} matches</span>}</div>
    {matching.length > 0 && <div className="gene-columns">{(["up","down"] as const).map(direction => <GeneGroup key={direction + term} signature={def.id} direction={direction} genes={matching.filter(g => g.direction === direction)}/>)}</div>}
    <div className="entity-source-line"><span>{def.library} · {def.source} · {def.originalId}</span>
      <a href={siteUrl("/api/evidence-sources/signature-definitions.json")} download><Download size={13}/>Source JSON</a>
      {exact && <><External href={"https://reactome.org/content/query?" + new URLSearchParams({q:term,species:"Homo sapiens"})}>Reactome · {term}</External>
        <External href={"https://www.kegg.jp/entry/hsa:" + encodeURIComponent(term)}>KEGG · {term}</External></>}
    </div>
  </section>;
}

function SignatureGenes({id}: {id:string}) {
  const [def,setDef] = useState<Definition>();
  const [error,setError] = useState(false);
  const [attempt,setAttempt] = useState(0);
  useEffect(() => {
    const abort = new AbortController();
    setError(false);
    fetch(siteUrl("/api/signatures/" + encodeURIComponent(id)), {signal:abort.signal}).then(async res => {
      if (!res.ok) throw new Error("Signature unavailable");
      const found:Definition = await res.json();
      if (found.id !== id || !Array.isArray(found.genes)) throw new Error("Invalid signature");
      if (!abort.signal.aborted) setDef(found);
    }).catch(() => { if (!abort.signal.aborted) setError(true); });
    return () => abort.abort();
  }, [id,attempt]);
  return def ? <Members def={def}/> : <DataState error={error} retry={() => setAttempt(n => n+1)}/>;
}

export default function SignatureDetail() {
  const id = useParams().signatureId?.toLowerCase();
  const {data,error,retry} = useAtlas();
  const sig = data?.signatures.find(s => s.id === id);
  useEffect(() => {setPageTitle((id ?? "Signature") + " · Signatures");},[id]);
  if (!data) return <section className="shell entity-page"><DataState error={error} retry={retry}/></section>;
  if (!sig) return <NotFound/>;
  const drug = data.drugs.find(d => d.id === sig.drug);
  const counts = new Map(data.studies.filter(s => s.signatures[sig.id]).map(s => [s.slug,s.signatures[sig.id]]));
  const search = "/search?" + new URLSearchParams({signature:sig.id});
  return <article className="shell entity-page">
    <Breadcrumb category="Signatures" current={sig.id}/>
    <header className="entity-title"><h1>{sig.id}</h1><p>{sig.source}{drug && <> · <Link to={"/drugs/" + drug.id}>{drug.label}</Link></>}</p></header>
    <Stats values={[{label:"Evidence records",value:sig.records,url:search},
      ...(drug ? [{label:"Associated drug",value:1,url:"/drugs/" + drug.id}] : []),
      {label:"Linked studies",value:sig.studies,url:"#related-studies"},{label:"Member genes",value:sig.genes,url:"#signature-genes"}]}/>
    <SignatureGenes key={sig.id} id={sig.id}/>
    <StudyLinks counts={counts}/>
    {counts.has("krieger") && <EvidenceToolLinks scope={{drug:sig.drug,signature:sig.id,study:"krieger"}}/>}
    <Link className="outline" to={search}>View all {sig.records} evidence records <ChevronRight size={15}/></Link>
  </article>;
}
