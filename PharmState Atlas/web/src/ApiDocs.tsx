import {useEffect, useState} from "react";
import {Download} from "lucide-react";
import {siteUrl} from "./siteUrl";
import {setPageTitle} from "./brand";
import "./resources.css";

type ApiParameter = {name:string; description:string; schema:{enum?:string[]}};
type ApiRoute = {get:{summary:string; deprecated?:boolean; "x-example-path":string; parameters:ApiParameter[]}};
type ApiDescription = {paths:Record<string,ApiRoute>};
const languages = ["curl", "Python", "R"] as const;

export default function ApiDocs() {
  const [spec, setSpec] = useState<ApiDescription>();
  const [failed, setFailed] = useState(false);
  const [attempt, setAttempt] = useState(0);
  const [language, setLanguage] = useState<typeof languages[number]>("curl");
  const url = window.location.origin + siteUrl("/api/search?study=krieger&drug=gemcitabine&pageSize=2");
  const code = {curl:`curl "${url}"`, Python:`import json\nfrom urllib.request import urlopen\n\nwith urlopen("${url}") as response:\n    result = json.load(response)\nprint(result["total"], result["items"][0]["sourceRow"])`,
    R:`result <- jsonlite::fromJSON("${url}")\nresult$total\nresult$items[, c("id", "sourceRow")]`}[language];
  useEffect(() => {setPageTitle("API Documentation");}, []);
  useEffect(() => {
    const abort = new AbortController();
    setFailed(false);
    fetch(siteUrl("/openapi.json"), {signal:abort.signal}).then(async res => {
      if (!res.ok) throw new Error("Schema unavailable");
      const doc = await res.json();
      if (!doc.paths?.["/api/search"]) throw new Error("Invalid schema");
      if (!abort.signal.aborted) setSpec(doc);
    }).catch(() => {if (!abort.signal.aborted) setFailed(true);});
    return () => abort.abort();
  }, [attempt]);
  return <article className="shell resource-page reference-page">
    <header className="resource-page-head"><h1>API</h1><p>Local read-only API · GET / HEAD · No API key required</p></header>
    <section><div className="reference-controls"><h2>Endpoints</h2><a className="resource-download" href={siteUrl("/openapi.json")} download><Download size={15} aria-hidden="true"/>OpenAPI JSON</a></div>
      {spec ? <div className="reference-scroll"><table className="reference-table"><thead><tr><th scope="col">Path</th><th scope="col">Resource</th></tr></thead><tbody>
        {Object.entries(spec.paths).filter(([, {get}]) => !get.deprecated).map(([path, {get}]) => <tr key={path}><th scope="row"><a href={siteUrl(get["x-example-path"])}><code>{path}</code></a></th><td>{get.summary}</td></tr>)}
      </tbody></table></div> : failed ? <button type="button" className="outline" onClick={() => setAttempt(n => n + 1)}>Reload API documentation</button> : <p role="status">Loading endpoints…</p>}
    </section>
    <section><h2>Query examples</h2><div className="reference-controls"><div role="group" aria-label="Example language">{languages.map(l =>
      <button type="button" key={l} aria-pressed={l === language} onClick={() => setLanguage(l)}>{l}</button>)}</div>
      <a href={url}>View JSON response</a></div><pre className="reference-code">{code}</pre></section>
    <div className="resource-help resource-notes">
      <details><summary>Search parameters</summary><div><p>Use <code>facets</code> to retrieve filter keys and result counts. Filters are combined by intersection. CSV exports contain every matching row.</p>
        <dl className="reference-facts">{spec?.paths["/api/search"].get.parameters.map(p => <div key={p.name}><dt><code>{p.name}</code></dt><dd>{p.description}{p.schema.enum && " · " + p.schema.enum.join(", ")}</dd></div>)}</dl></div></details>
      <details><summary>Responses and status codes</summary><div><p>In the search response, <code>total</code> is the total number of matches and <code>items</code> contains the current page. The OpenAPI document lists the field types for each endpoint.</p>
        <dl className="reference-facts"><div><dt>304</dt><dd>The ETag is unchanged. The cached response can be reused.</dd></div><div><dt>400 / 404</dt><dd>Invalid query parameters / resource unavailable.</dd></div>
          <div><dt>405 / 503</dt><dd>Unsupported request method / service temporarily unavailable.</dd></div></dl></div></details>
    </div>
  </article>;
}
