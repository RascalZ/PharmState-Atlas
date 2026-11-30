import { useEffect, useMemo, useRef, useState } from "react";
import { Link, useLocation, useSearchParams } from "react-router-dom";
import { ArrowLeft, ArrowRight, ChartNoAxesColumn, Download, Table2 } from "lucide-react";
import {siteUrl} from "./siteUrl";
import FigureChart from "./FigureChart";
import { PointDetails, PointTable } from "./FigureDetails";
import { setPageTitle } from "./brand";
import { panelDrug } from "./useAnalysisIndex";
import { panelMeta, studyName, type FigureResponse, type FigureRow, type Panel, type Selection, type Metric } from "./FigureData";
import "./Figures.css";

const irinotecanPanels: Panel[] = ["1A", "1B", "1C"];
const chartMetrics: Record<Panel, Metric[]> = {
  "1A": ["value"], "1B": ["value"], "1C": ["rna", "atac"], "2": ["highPct"]
};
const axisLabels: Record<Metric, string> = {
  value: "High-minus-low cell-cycle RNA difference · mean log1p(CP10k)",
  rna: "High-minus-low cell-cycle RNA difference · mean log1p(CP10k)",
  atac: "E2F1-like motif accessibility difference · chromVAR Z",
  highPct: "Within-group three-program joint-low fraction (%)", lowPct: "Within-group three-program joint-low fraction (%)"
};

function FigureLegend({panel}: {panel: Panel}) {
  const items = panel === "1B" ? [["circle", "Matched gene sets"], ["diamond", "Observed signature"]]
    : panel === "2" ? [["circle", "High-score group"], ["triangle", "Low-score group"]]
    : [["circle", "Donor"]];
  return <div className="fig-legend" aria-label="Legend">
    {items.map(([shape, label]) => <span key={shape}><i className={"fig-symbol " + shape}/>{label}</span>)}
  </div>;
}

function finding(panel: Panel, rows: FigureRow[]) {
  const plotted = rows.filter(row => row.plotted);
  if (!plotted.length) return "No records can be plotted for this selection.";
  if (panel === "1A") {
    const positive = plotted.filter(row => row.value != null && row.value > 0).length;
    return `${positive} / ${plotted.length} eligible donor positions had a positive cell-cycle RNA difference.`;
  }
  if (panel === "1B") {
    const studies = [...new Set(rows.map(row => row.studySlug))];
    const counts = studies.map(study => {
      const real = plotted.find(row => row.studySlug === study && row.kind === "real")?.value;
      const controls = plotted.filter(row => row.studySlug === study && row.kind === "control");
      if (real == null || !controls.length) return studyName(study) + " No comparable matched gene sets";
      const reached = controls.filter(row => row.value != null && row.value >= real).length;
      return `${studyName(study)} ${reached} / ${controls.length}`;
    });
    return counts.join("，") + " eligible matched gene sets reached or exceeded the observed signature mean.";
  }
  if (panel === "1C") {
    const positive = plotted.filter(row => row.rna != null && row.atac != null && row.rna > 0 && row.atac > 0).length;
    return `${positive} / ${plotted.length} donors had positive differences in both cell-cycle RNA and motif accessibility.`;
  }
  return `${plotted.length} / ${rows.length} donor positions have reportable group fractions. Zero-event groups retain their observed fraction. Values are blank when common support is insufficient.`;
}

export default function Figures({drug}: {drug?: "irinotecan" | "oxaliplatin"}) {
  const location = useLocation();
  const {pathname} = location;
  const [params, setParams] = useSearchParams();
  const oxa = (drug || pathname.split("/").pop()) === "oxaliplatin";
  const requested = params.get("panel") as Panel;
  const panel = oxa ? "2" : irinotecanPanels.includes(requested) ? requested : "1A";
  const signature = panelDrug(panel);
  const study = params.get("study") || "";
  const method = params.get("method") === "Beyondcell" ? "Beyondcell" : "UCell";
  const tableView = params.get("view") === "table";
  const [retry, setRetry] = useState(0);
  const [result, setResult] = useState<{key: string; data?: FigureResponse; error?: boolean}>();
  const focusSource = useRef<HTMLElement | null>(null);
  const key = panel + "|" + study;

  useEffect(() => {
    const abort = new AbortController();
    const query = study ? "?" + new URLSearchParams({study}) : "";
    fetch(siteUrl("/api/figures/" + panel + query), {signal: abort.signal}).then(async response => {
      if (!response.ok) throw new Error("Figure unavailable");
      const data: FigureResponse = await response.json();
      if (data.panel !== panel || !Array.isArray(data.rows) || !Array.isArray(data.studies) || !data.source?.path) {
        throw new Error("Invalid figure data");
      }
      if (!abort.signal.aborted) setResult({key, data});
    }).catch(() => { if (!abort.signal.aborted) setResult({key, error: true}); });
    return () => abort.abort();
  }, [panel, study, key, retry]);

  const data = result?.key === key ? result.data : undefined;
  const rows = useMemo(() => !data ? [] : oxa ? data.rows.filter(row => row.method === method) : data.rows, [oxa, data, method]);
  const selected = rows.find(row => row.sourceRow === Number(params.get("point")));
  const rawMetric = params.get("metric") as Metric;
  const metric = (panel === "2" ? ["highPct", "lowPct"] : chartMetrics[panel]).includes(rawMetric) ? rawMetric : undefined;
  const selection = selected ? {row: selected.sourceRow, metric} : null;
  const title = oxa ? "Oxaliplatin signature and the three-program joint-low state" : "Irinotecan signature and cell-cycle state";
  const previous = location.state?.from;
  const from = typeof previous === "string" && (previous === "/" || /^\/(?:search|browse|(?:drugs|signatures)\/[\w-]+|studies\/[\w-]+(?:\/donors\/[\w.-]+)?)\/?(?:\?|$)/.test(previous)) ? previous : "/search";
  const fromStudy = from.startsWith("/studies/");
  const returnLabel = from === "/" ? "Back to home" : from.includes("/donors/") ? "Back to donor" : fromStudy ? "Back to study"
    : from.startsWith("/drugs/") ? "Back to drug" : from.startsWith("/signatures/") ? "Back to signature" : from.startsWith("/browse") ? "Back to browse" : "Back to search";
  useEffect(() => { setPageTitle(title + " · " + panelMeta[panel].label); }, [title, panel]);

  function change(fields: Record<string, string>, replace = false) {
    const next = new URLSearchParams(params);
    if (!("view" in fields)) {
      next.delete("point");
      next.delete("metric");
    }
    for (const [field, value] of Object.entries(fields)) {
      if (value) next.set(field, value);
      else next.delete(field);
    }
    setParams(next, {replace, preventScrollReset: true, state: location.state});
  }

  function selectPoint(point: Selection) {
    const origin = document.activeElement;
    focusSource.current = origin instanceof HTMLElement && origin.closest(".fig-point-link") ? origin : null;
    change({point: String(point.row), metric: point.metric || ""}, true);
    requestAnimationFrame(() => {
      const detail = document.getElementById("figure-point-detail");
      detail?.focus({preventScroll: true});
      if (window.matchMedia("(max-width: 920px)").matches) detail?.scrollIntoView({block: "start"});
    });
  }

  function closePoint() {
    change({}, true);
    requestAnimationFrame(() => {
      (focusSource.current || document.querySelector<HTMLElement>(".fig-mode button[aria-pressed=true]"))?.focus();
    });
  }
  const studies = data?.studies || [];

  return <div className="shell figures-page">
    <Link className="fig-back" to={from} state={fromStudy ? {from: location.state?.listFrom} : undefined}>
      <ArrowLeft size={14} aria-hidden="true"/>{returnLabel}
    </Link>
    <header className="fig-page-head">
      <h1>{title}</h1>
      <Link className="fig-other" to={oxa ? "/search/irinotecan" : "/search/oxaliplatin"} state={location.state}>{oxa ? "Explore irinotecan" : "Explore oxaliplatin"}<ArrowRight size={15} aria-hidden="true"/></Link>
    </header>
    {!oxa && <nav className="fig-tabs" aria-label="Irinotecan analysis metrics">{irinotecanPanels.map(item => {
      const next = new URLSearchParams({panel: item});
      if (study) next.set("study", study);
      if (tableView) next.set("view", "table");
      return <Link key={item} to={{pathname: "/search/irinotecan", search: "?" + next}} state={location.state} aria-current={panel === item ? "page" : undefined}>
        {panelMeta[item].label}
      </Link>;
    })}</nav>}

    <section className="fig-workbench" aria-label={panelMeta[panel].label + "Analysis results"}>
      <div className="fig-toolbar">
        <div className="fig-filters">
          <label>Study<select aria-label="Filter plotted points by study" value={study} onChange={e => change({study: e.target.value})}>
            <option value="">All studies</option>
            {study && !studies.includes(study) && <option value={study}>{studyName(study)}</option>}
            {studies.map(slug => <option key={slug} value={slug}>{studyName(slug)}</option>)}
          </select></label>
          {oxa && <label>Scoring method<select value={method} onChange={e => change({method: e.target.value})}>
            <option>UCell</option><option>Beyondcell</option>
          </select></label>}
        </div>
        <div className="fig-mode" role="group" aria-label="Result view">
          <button type="button" aria-pressed={!tableView} onClick={() => { if (tableView) change({view: ""}); }}><ChartNoAxesColumn size={15}/>Chart</button>
          <button type="button" aria-pressed={tableView} onClick={() => { if (!tableView) change({view: "table"}); }}><Table2 size={15}/>Data table</button>
        </div>
      </div>

      {!data ? <div className="fig-state" role="status">{result?.key === key && result.error ? <>
        <p>Analysis data are temporarily unavailable.</p><button type="button" className="outline" onClick={() => { setResult(undefined); setRetry(n => n + 1); }}>Reload</button>
      </> : "Loading analysis data…"}</div> : !rows.length ? <div className="fig-state" role="status"><p>This study has no records for this analysis.</p>
        <button type="button" className="outline" onClick={() => change({study: ""})}>View all studies</button>
      </div> : <>
        <div className={"fig-layout" + (selected ? " fig-with-detail" : "")}>
          {tableView ? <PointTable key={key + method} panel={panel} rows={rows} selected={selected?.sourceRow ?? null} onPick={selectPoint}/> :
            <div className="fig-plot-card">
              <div className="fig-plot-head"><h2>{panelMeta[panel].title}</h2><FigureLegend panel={panel}/></div>
              <div className={panel === "1C" ? "fig-paired" : "fig-single"}>
                {chartMetrics[panel].map(m => <figure className="fig-axis" key={m}>
                  {panel === "1C" && <h3>{m === "rna" ? "Cell-cycle RNA" : "Chromatin accessibility"}</h3>}
                  <FigureChart panel={panel} rows={rows} metric={m} selection={selection} onSelect={selectPoint}/>
                  <figcaption>{panel === "1B" ? "Equally weighted donor mean cell-cycle RNA difference · mean log1p(CP10k)" : axisLabels[m]}</figcaption>
                </figure>)}
              </div>
              <div className="fig-plot-foot"><span>Plottable records {rows.filter(row => row.plotted).length} / {rows.length}</span><span>Select a point to view details</span></div>
            </div>}
          {selected && <PointDetails panel={panel} row={selected} source={data.source} metric={metric}
            reference={panel === "1B" && selected.kind === "control" ? rows.find(row => row.kind === "real" && row.studySlug === selected.studySlug) : undefined}
            onPick={selectPoint} onClose={closePoint}/>}
        </div>
        <div className="fig-notes">
          <details key={panel}><summary>Methods and sources</summary><p>{panelMeta[panel].description}</p><p>{finding(panel, rows)}</p>
            <p>{signature.source} {signature.signature} · Manuscript figure {panel}</p>
          </details>
          <a href={siteUrl("/api/figures/" + panel + "/english.csv")} download title={"Download all " + panelMeta[panel].label + " records"}><Download size={15}/>Full dataset (CSV)</a>
        </div>
      </>}
    </section>
  </div>;
}
