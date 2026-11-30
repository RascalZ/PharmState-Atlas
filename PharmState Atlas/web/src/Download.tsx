import { useEffect, useMemo, useState } from "react";
import { Link } from "react-router-dom";
import { Download as DownloadIcon } from "lucide-react";
import { flexRender, getCoreRowModel, useReactTable, type ColumnDef } from "@tanstack/react-table";
import {siteUrl} from "./siteUrl";
import { useCatalog } from "./App";
import { setPageTitle, releaseLabel } from "./brand";
import { eligibilityLabel, type Study } from "./catalog";
import type { Panel } from "./FigureData";
import { panelDrug, useAnalysisIndex } from "./useAnalysisIndex";
import { analysisUrl, sourceTitle, sourceUrl } from "./toolLinks";
import DataDictionary from "./DataDictionary";
import {useAtlas} from "./atlasData";
import "./resources.css";

type FileFormat = "CSV" | "JSON";
type ExportRow = { title: string; unit: string; records?: number; url: string; filename?: string; browseUrl: string; format?:FileFormat };
type SourceFile = {key: string; title: string; unit: string; rowCount: number; browseUrl: string; format:FileFormat};

const units: Record<Panel, string> = {
  "1A": "One row per donor within a study",
  "1B": "One row per observed signature or matched gene set",
  "1C": "One pair of readouts per donor",
  "2": "One row per donor and scoring method with high- and low-group values",
};

function csvCell(value: string | number | null | undefined) {
  if (typeof value === "number") return String(value);
  const text = value ?? "";
  const safeText = /^\s*[=+@-]/.test(text) || /^[\t\r\n]/.test(text) ? "'" + text : text;
  return '"' + safeText.replaceAll('"', '""') + '"';
}

function catalogUrl(studies: Study[], release: string) {
  const header = ["release", "study", "accession", "title", "title_en", "disease", "model", "platform", "registered_donors",
    "registered_culture_units", "scope", "comparison", "eligibility", "source", "source_url", "reference", "source_line", "registered_tumor_site"];
  const rows = studies.map(s => [release, s.name, s.accession, s.title, s.titleEn, s.cancer, s.model, s.platform, s.donors,
    s.units, s.scope, s.comparison, eligibilityLabel(s.eligibility), s.sourceName, s.sourceUrl, s.reference, s.sourceLine, s.tissue.label]);
  const csv = [header, ...rows].map(row => row.map(csvCell).join(",")).join("\r\n") + "\r\n";
  return "data:text/csv;charset=utf-8," + encodeURIComponent("\uFEFF" + csv);
}

const columns: ColumnDef<ExportRow>[] = [
  { accessorKey: "title", header: "Dataset", cell: ({row: {original: file}}) =>
    <><Link className="resource-file-title" to={file.browseUrl}>{file.title}</Link><small>{file.unit}</small></> },
  { accessorKey: "records", header: "Records", cell: ({row}) => row.original.records?.toLocaleString("en") ?? "—" },
  { id: "download", header: "Download", cell: ({row: {original: file}}) =>
    <a className="resource-download" href={siteUrl(file.url)} download={file.filename ?? true} aria-label={"Download " + file.title + " " + (file.format ?? "CSV")}>
      <DownloadIcon size={15} aria-hidden="true"/>{file.format ?? "CSV"}
    </a> },
];

export default function Download() {
  const {studies, releaseId, checkedOn} = useCatalog();
  const {data:atlas} = useAtlas();
  const {panels, failed, retry} = useAnalysisIndex();
  const [sources, setSources] = useState<SourceFile[]>();
  const [sourceError, setSourceError] = useState(false);
  const [attempt, setAttempt] = useState(0);
  useEffect(() => {
    const abort = new AbortController();
    setSourceError(false);
    fetch(siteUrl("/api/evidence-sources"), {signal:abort.signal})
      .then(async response => {
        if (!response.ok) throw new Error("Source list unavailable");
        const list: SourceFile[] = await response.json();
        if (!Array.isArray(list)) throw new Error("Invalid source list");
        if (!abort.signal.aborted) setSources(list);
      }).catch(() => { if (!abort.signal.aborted) setSourceError(true); });
    return () => abort.abort();
  }, [attempt]);
  useEffect(() => { setPageTitle("Download"); }, []);
  const rows = useMemo<ExportRow[]>(() => [
    {title:"All evidence records", unit:"One row per measurement or comparison, with units in the numeric column headers", records:atlas?.totals.records, browseUrl:"/search", url:"/api/search.csv"},
    {title: "Study catalog", unit: "One row per registered study", records: studies.length, browseUrl: "/browse",
      url: catalogUrl(studies, releaseId), filename: "study_catalog_" + releaseLabel(releaseId) + ".csv"},
    ...(sources ?? []).map(file => ({
      title:file.title, unit:file.key === "utrecht-response" ? "One row per viability measurement" : file.unit,
      records:file.rowCount, browseUrl:file.browseUrl, format:file.format,
      url:"/api/evidence-sources/" + file.key + "." + file.format.toLowerCase()
    })),
    ...(panels ?? []).map(({id, rowCount}) => ({
      title:panelDrug(id).name + " · " + sourceTitle(id), unit:units[id], records:rowCount,
      url:sourceUrl(id), browseUrl:analysisUrl(id),
    })),
  ], [studies, releaseId, panels, sources, atlas]);
  const table = useReactTable({data: rows, columns, getCoreRowModel: getCoreRowModel(), getRowId: row => row.title});
  return <section className="shell resource-page">
    <header className="resource-page-head"><h1>Download</h1>
      <p>{releaseLabel(releaseId)} · <time dateTime={checkedOn}>{checkedOn}</time></p>
    </header>
    <div className="resource-table-wrap"><table className="resource-table" aria-label="Available datasets">
      <thead>{table.getHeaderGroups().map(group => <tr key={group.id}>{group.headers.map(header =>
        <th key={header.id} scope="col">{flexRender(header.column.columnDef.header, header.getContext())}</th>)}</tr>)}</thead>
      <tbody>{table.getRowModel().rows.map(row => <tr key={row.id}>{row.getVisibleCells().map(cell =>
        <td key={cell.id}>{flexRender(cell.column.columnDef.cell, cell.getContext())}</td>)}</tr>)}</tbody>
    </table></div>
    {!sources && <div className="resource-status" role="status">{sourceError
      ? <>The signature and assay file list is temporarily unavailable.<button type="button" className="outline" onClick={() => setAttempt(n => n + 1)}>Retry</button></>
      : "Loading signature and assay files…"}</div>}
    {!panels && <div className="resource-status" role="status">{failed
      ? <>The drug data file list is temporarily unavailable.<button type="button" className="outline" onClick={retry}>Retry</button></>
      : "Loading drug data files…"}</div>}
    
    <div className="resource-help resource-notes">
      <DataDictionary/>
      <details><summary>File formats and missing values</summary><div>CSV files use UTF-8, comma separators and a header row. Evidence exports include a byte order mark. Missing numeric values are blank. Signature JSON retains the original arrays of up- and downregulated members.</div></details>
      <details><summary>Release and license</summary><div><p><time dateTime={checkedOn}>{checkedOn}</time> · {releaseLabel(releaseId)} · Local preview</p>
        <Link to="/help#terms">Data-use terms</Link> · <Link to="/help#citation">Cite the database</Link></div></details>
    </div>
  </section>;
}
