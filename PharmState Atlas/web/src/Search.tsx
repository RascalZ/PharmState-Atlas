import { useEffect, useRef, useState } from "react";
import { Link, useLocation, useSearchParams } from "react-router-dom";
import { Download, Search as SearchIcon, SlidersHorizontal } from "lucide-react";
import { useCatalog } from "./App";
import { setPageTitle } from "./brand";
import { matchesSearch, studyLink, type Study } from "./catalog";
import { analysisDrugs } from "./useAnalysisIndex";
import { evidenceQuery, facetKeys, facetLabels, useEvidencePage, type FacetKey, type FacetOption } from "./searchEvidence";
import {EvidenceSort, EvidenceTable} from "./EvidenceTable";
import {evidenceText} from "./evidenceText";
import {siteUrl} from "./siteUrl";
import "./search-evidence.css";

const primaryFilters: FacetKey[] = ["type", "drug", "study", "tissue"];
const extraFilters = facetKeys.filter(field => !primaryFilters.includes(field));

function Facet({field, value, options, choose}: {
  field: FacetKey; value: string; options: FacetOption[]; choose: (field: FacetKey, value: string) => void;
}) {
  return <label className="evidence-field">
    <span>{facetLabels[field]}</span>
    <select name={field} aria-label={facetLabels[field]} value={value} onChange={event => choose(field, event.currentTarget.value)}>
      <option value="">All</option>
      {value && !options.some(option => option.value === value) && <option value={value}>{evidenceText(value)}</option>}
      {options.map(option => <option key={option.value} value={option.value}>
        {evidenceText(option.label)} ({option.count.toLocaleString()})
      </option>)}
    </select>
  </label>;
}

function CatalogHits({query, tissue, studies, from, expand}: {query: string; tissue: string; studies: Study[]; from: string; expand: boolean}) {
  const terms = query.normalize("NFKC").toLowerCase().split(/[\s，,、]+/u).filter(Boolean);
  const scoped = tissue ? studies.filter(study => study.tissue.id === tissue) : studies;
  const hits = scoped.filter(study => terms.every(term =>
    matchesSearch(study, term) || analysisDrugs.some(drug => drug.english.toLowerCase() === term && matchesSearch(study, drug.name))
  ));
  if (!hits.length) return null;
  return <details className="evidence-catalog" open={expand}>
    <summary>{tissue ? "Registered studies · " + hits[0].tissue.label : "Study catalog matches"} ({hits.length})</summary>
    <ul>{hits.map(study => <li key={study.slug}><Link to={studyLink(study)} state={{from}}>{study.name}</Link>
      <span>{study.cancer} · {study.model}</span></li>)}</ul>
  </details>;
}

export default function Search() {
  const {studies} = useCatalog();
  const {pathname, search} = useLocation();
  const [params, setParams] = useSearchParams();
  const from = pathname + search;
  const q = params.get("q")?.trim() || "";
  const gene = params.get("gene")?.trim() || "";
  const tissue = params.get("tissue")?.trim() || "";
  const apiQuery = evidenceQuery(params);
  const exportQuery = new URLSearchParams(apiQuery);
  exportQuery.delete("page");
  exportQuery.delete("pageSize");
  const exportUrl = siteUrl("/api/search.csv" + (exportQuery.size ? "?" + exportQuery : ""));
  const {data, lastPage, error, retry} = useEvidencePage(apiQuery);
  const known = data ?? lastPage;
  const form = useRef<HTMLFormElement>(null);
  const [showExtra, setShowExtra] = useState<boolean | null>(null);
  const extraCount = Number(Boolean(gene)) + extraFilters.filter(field => params.get(field)).length;
  const extraOpen = showExtra ?? extraCount > 0;
  const facetActive = Boolean(gene || facetKeys.some(field => params.get(field)));
  const active = Boolean(q || facetActive);
  const showCatalog = Boolean(q || tissue) && !gene && !facetKeys.some(field => field !== "tissue" && params.get(field));

  useEffect(() => { setPageTitle("Search"); }, []);

  function update(values: Record<string, string>, resetPage = true) {
    const next = new URLSearchParams(params);
    if (resetPage) next.delete("page");
    for (const [key, value] of Object.entries(values)) {
      if (value) next.set(key, value); else next.delete(key);
    }
    setParams(next);
  }
  function apply(field?: FacetKey, value?: string) {
    if (!form.current) return;
    const fields = new FormData(form.current);
    const next: Record<string, string> = {q: String(fields.get("q") || "").trim(), gene: String(fields.get("gene") || "").trim().toUpperCase()};
    if (field) next[field] = value || "";
    update(next);
  }
  function clear() {
    form.current?.reset();
    setParams({});
    setShowExtra(null);
  }
  function filter(field: FacetKey) {
    return <Facet key={field} field={field} value={params.get(field) || ""} options={known?.facets[field] ?? []} choose={apply}/>;
  }

  return <section className="shell evidence-search-page">
    <header className="evidence-header"><h1>Search</h1></header>
    <form ref={form} className="evidence-form" role="search" aria-label="Advanced search" onSubmit={e => {e.preventDefault(); apply();}}>
      <div className="evidence-keyword"><SearchIcon size={19} aria-hidden="true"/>
        <input key={q} name="q" type="search" defaultValue={q} maxLength={240} aria-label="Keywords" placeholder="Drug, signature, study, donor, gene or cell state"/>
        <button type="submit">Search</button>
      </div>
      <div className="evidence-primary">{primaryFilters.map(filter)}
        <button className="extra-toggle" type="button" aria-expanded={extraOpen} aria-controls="search-extra" onClick={() => setShowExtra(!extraOpen)}>
          <SlidersHorizontal size={15} aria-hidden="true"/>Advanced filters{extraCount > 0 && " (" + extraCount + ")"}
        </button>
        {active && <button type="button" className="evidence-clear" onClick={clear}>Clear filters</button>}
      </div>
      <div className="evidence-extra" hidden={!extraOpen} id="search-extra">
        {extraFilters.map(filter)}
        <label className="evidence-field"><span>Signature member gene (exact symbol)</span><input key={gene} name="gene" type="search" defaultValue={gene}
          placeholder="Enter a gene symbol and press Enter" maxLength={64} autoCapitalize="characters" spellCheck={false}/></label>
      </div>
    </form>
    {showCatalog && tissue && <CatalogHits key={q+tissue} query={q} tissue={tissue} studies={studies} from={from} expand={data?.total === 0}/>}
    <section className="evidence-results" aria-labelledby="evidence-heading">
      <div className="evidence-results-head"><h2 id="evidence-heading">Evidence records{data && <span> {data.total.toLocaleString()} records</span>}</h2>
        <EvidenceSort sort={params.get("sort") || ""} order={params.get("order") || "asc"} onChange={(sort,order) => update({sort, order:sort && order === "desc" ? order : ""})}/>
        {data && data.total > 0 && <a className="evidence-export" href={exportUrl} download aria-label={"Download all " + data.total + " matching records (CSV)"}>
          <Download size={15} aria-hidden="true"/>Download results (CSV)</a>}
      </div>
      {error ? <div className="evidence-state" role="alert"><p>{error}</p><button type="button" onClick={retry}>Retry</button></div> :
       !data ? <div className="evidence-state" role="status">Searching evidence records…</div> :
       data.items.length > 0 ? <EvidenceTable key={apiQuery} page={data} from={from} navigatePage={n => update({page: n > 1 ? String(n) : ""}, false)}
         resizePage={n => update({pageSize: String(n)})}/> :
       <div className="evidence-state" role="status"><strong>No matching evidence records</strong>
         {active && <button type="button" onClick={clear}>View all records</button>}</div>}
    </section>
    {showCatalog && !tissue && <CatalogHits key={q} query={q} tissue="" studies={studies} from={from} expand={data?.total === 0}/>}
  </section>;
}
