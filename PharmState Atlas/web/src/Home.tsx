import {useEffect, useLayoutEffect, useRef, useState} from "react";
import {Link, useNavigate} from "react-router-dom";
import {ArrowRight, ArrowUpRight, Blend, ChartScatter, Dna, FlaskConical, GitCompareArrows, Layers3, Search} from "lucide-react";
import {useCatalog} from "./App";
import {useAtlas, type AtlasDrug} from "./atlasData";
import {brandName, atlasSubtitle, setPageTitle} from "./brand";
import {toolCatalog} from "./toolLinks";
import {ToolDrugScope} from "./ToolDrugScope";
import {TissueExplorer} from "./TissueExplorer";
import {siteUrl} from "./siteUrl";
import "./home.css";

const examples = [
  {label:"Irinotecan", to:"/drugs/irinotecan"}, {label:"HMGCR", to:"/search?gene=HMGCR"},
  {label:"p003", to:"/search?q=p003"}, {label:"GSE294559", to:"/studies/gse294559"}
];

const analyses = [
  {icon:ChartScatter, key:"cycle-rna", action:"Compare donor-level RNA differences at a chosen threshold."},
  {icon:Layers3, key:"matched-sets", action:"Rank a drug signature against matched control gene sets."},
  {icon:GitCompareArrows, key:"joint-low", action:"Compare two scoring methods within the same donor."},
  {icon:Dna, key:"pathways", action:"Compare DNA repair models or explore Hallmark enrichment."},
  {icon:FlaskConical, key:"paired-response", action:"Explore drug responses by culture line and molecular readout."},
  {icon:Blend, key:"signature-overlap", action:"Find shared genes and compare their directions across signatures."}
] as const;

const playedCounts = new Set<string>();
const countFormat = new Intl.NumberFormat("en");

function useCountEntrance(key:string, ready:boolean) {
  const target = useRef<HTMLDivElement>(null);
  const [progress,setProgress] = useState(1);
  useLayoutEffect(() => {
    const node = target.current;
    if (!ready || !node || playedCounts.has(key)) { setProgress(1); return; }
    const motion = window.matchMedia("(prefers-reduced-motion: reduce)");
    if (motion.matches || typeof IntersectionObserver !== "function") {
      playedCounts.add(key);
      setProgress(1);
      return;
    }
    let frame = 0;
    let active = true;
    setProgress(0);
    const observer = new IntersectionObserver(entries => {
      if (!active || !entries.some(entry => entry.isIntersecting)) return;
      observer.disconnect();
      playedCounts.add(key);
      const start = performance.now();
      function advance(now:number) {
        if (!active) return;
        const t = Math.min(1,Math.max(0,(now - start)/500));
        setProgress(1 - (1-t)**2);
        if (t < 1) frame = requestAnimationFrame(advance);
      }
      frame = requestAnimationFrame(advance);
    });
    observer.observe(node);
    function stop() {
      active = false;
      observer.disconnect();
      cancelAnimationFrame(frame);
      motion.removeEventListener("change",onMotionChange);
    }
    function onMotionChange() {
      if (!motion.matches) return;
      stop();
      playedCounts.add(key);
      setProgress(1);
    }
    motion.addEventListener("change",onMotionChange);
    return stop;
  }, [key,ready]);
  return {target,progress};
}

type Metric = {label:string; value:number|undefined; to:string};
function CoverageMetrics({metrics,releaseId,ready}:{metrics:Metric[];releaseId:string;ready:boolean}) {
  const {target,progress} = useCountEntrance("coverage:"+releaseId,ready);
  return <div className="home-totals" ref={target}>{metrics.map(({label,value,to}) =>
    <Link key={label} to={to} aria-label={value === undefined ? label : countFormat.format(value)+" "+label}>
      <strong aria-hidden="true">{value === undefined ? "—" : countFormat.format(Math.round(value*progress))}</strong>
      <span>{label}</span>
    </Link>)}</div>;
}

function DrugOverview({drugs,releaseId}: {drugs:AtlasDrug[];releaseId:string}) {
  const [selectedId, setSelectedId] = useState<string>();
  const {target,progress} = useCountEntrance("drugs:"+releaseId,drugs.length > 0);
  const ranked = [...drugs].sort((a,b) => b.records-a.records || a.name.localeCompare(b.name, "en"));
  const selected = ranked.find(drug => drug.id === selectedId) ?? ranked[0];
  if (!selected) return null;
  const maximum = ranked[0].records;
  return <section className="home-drug-plate" aria-label="Drug coverage explorer">
    <figure className="home-specimen">
      <img src={siteUrl("/organoid.webp")} width="1000" height="667" alt="Illustration of an organoid cross-section"/>
      <figcaption>Organoid cross-section</figcaption>
    </figure>
    <div className="home-drug-profile" aria-live="polite">
      <p className="home-field-label">Drug profile</p>
      <h2><Link to={"/drugs/"+selected.id}>{selected.label} <ArrowUpRight size={17} aria-hidden="true"/></Link></h2>
      <dl>{[
        ["Studies",selected.studies], ["Study-specific donors",selected.donors], ["Signatures",selected.signatures]
      ].map(([label, count]) => <div key={label}><dt>{label}</dt><dd>{count}</dd></div>)}</dl>
      <Link className="home-text-action" to={"/search?"+new URLSearchParams({drug:selected.id})}>Explore {selected.records.toLocaleString("en")} records <ArrowRight size={14} aria-hidden="true"/></Link>
    </div>
    <div className="home-drug-distribution">
      <h2 className="home-field-label">Evidence records by drug</h2>
      <div ref={target} className="home-drug-bars" role="group" aria-label="Select a drug profile">
        {ranked.map(drug => <button type="button" key={drug.id} aria-pressed={drug.id === selected.id}
          aria-label={drug.label+", "+drug.records+" records"} onClick={() => setSelectedId(drug.id)}>
          <span>{drug.label}</span>
          <span className="home-bar-track" aria-hidden="true"><i style={{width:(maximum ? drug.records/maximum*100 : 0)+"%",transform:"scaleX("+progress+")"}}/></span>
          <span className="home-bar-count" aria-hidden="true">{countFormat.format(Math.round(drug.records*progress))}</span>
        </button>)}
      </div>
    </div>
  </section>;
}

export default function Home() {
  const {studies, releaseId, checkedOn} = useCatalog();
  const {data, error, retry} = useAtlas();
  const [query, setQuery] = useState("");
  const navigate = useNavigate();
  useEffect(() => { setPageTitle("Home"); }, []);
  const counts = data?.totals;
  const metrics = [
    {label:"Registered studies", value:counts || error ? studies.length : undefined, to:"/browse?view=studies"},
    {label:"Drugs", value:counts?.drugs, to:"/browse?view=drugs"},
    {label:"Drug-response signatures", value:counts?.signatures, to:"/browse?view=signatures"},
    {label:"Signature member genes", value:counts?.genes, to:"/browse?view=signatures"},
    {label:"Study-specific donors", value:counts?.donors, to:"/browse?view=donors"},
    {label:"Evidence records", value:counts?.records, to:"/search"}
  ];
  return <div className="atlas-home">
    <div className="home-grid-field">
      <div className="shell home-lead">
        <header className="home-masthead">
          <h1 id="atlas-title">{brandName}</h1>
          <p>{atlasSubtitle}.</p>
        </header>
        <div className="home-query">
          <form role="search" onSubmit={event => {
            event.preventDefault();
            const q = query.trim();
            navigate(q ? "/search?"+new URLSearchParams({q}) : "/search");
          }}>
            <Search size={21} aria-hidden="true"/>
            <input aria-label="Search by drug, signature, donor, study or gene" type="search" placeholder="Drug, signature, donor, study or gene" value={query}
              maxLength={240} onChange={e => setQuery(e.target.value)}/>
            <button type="submit">Search <ArrowRight size={16} aria-hidden="true"/></button>
          </form>
          <div className="home-examples"><span>Try</span>{examples.map(ex => <Link key={ex.label} to={ex.to}>{ex.label}</Link>)}
            <Link className="home-advanced" to="/search">Advanced search <ArrowUpRight size={13} aria-hidden="true"/></Link></div>
        </div>
        {data ? <TissueExplorer tissues={data.tissues}/> : <div className="home-drug-loading" role="status">{error ? <>Tissue coverage could not be loaded. <button onClick={retry}>Retry</button></> : "Loading tissue coverage…"} </div>}
      </div>
    </div>
    <div className="shell home-lower">
      <section aria-labelledby="home-tools-title" className="home-tools">
        <header className="home-section-head"><h2 id="home-tools-title">Analysis tools</h2></header>
        <div className="home-tool-list">{analyses.map(({icon:Icon,key,action}) => <Link key={key} to={"/tools/"+key} state={{from:"/"}}>
          <Icon size={19} strokeWidth={1.55} aria-hidden="true"/>
          <div><div className="home-tool-title"><h3>{toolCatalog[key].name}</h3><ToolDrugScope tool={key}/></div><p>{action}</p></div><ArrowUpRight size={15} aria-hidden="true"/>
        </Link>)}</div>
      </section>
      <section aria-labelledby="home-coverage-title" className="home-coverage">
        <header className="home-section-head"><h2 id="home-coverage-title">Database coverage</h2><Link to="/statistics">View statistics <ArrowRight size={14} aria-hidden="true"/></Link></header>
        <CoverageMetrics metrics={metrics} releaseId={releaseId} ready={Boolean(counts)}/>
      </section>
      {data && <DrugOverview drugs={data.drugs} releaseId={data.releaseId}/>}
    </div>
    <script type="application/ld+json">{JSON.stringify({"@context":"https://schema.org","@type":"Dataset",name:brandName,
      alternateName:atlasSubtitle,description:"Drug-response signatures, cell states and in vitro measurements from patient-derived organoids and explants.",
      version:releaseId,dateModified:checkedOn,inLanguage:"en"})}</script>
  </div>;
}
