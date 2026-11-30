import {Fragment, useMemo, useState} from "react";
import {Link} from "react-router-dom";
import {flexRender, getCoreRowModel, useReactTable, type ColumnDef} from "@tanstack/react-table";
import {ArrowUpRight, ChevronDown, ChevronLeft, ChevronRight, Download} from "lucide-react";
import {pageSizes, sortLabels, type Evidence, type EvidencePage} from "./searchEvidence";
import {knownSource, readerPointUrl, sourceTitle, sourceUrl} from "./toolLinks";
import {evidenceText} from "./evidenceText";
import {siteUrl} from "./siteUrl";
import "./search-evidence.css";

export function EvidenceSort({sort, order, onChange}: {sort:string; order:string; onChange:(sort:string,order:string)=>void}) {
  return <div className="evidence-order">
    <label>Sort by <select aria-label="Sort by" value={sort} onChange={e => onChange(e.target.value,"asc")}>
      <option value="">Default</option>{Object.entries(sortLabels).map(([key,label]) => <option key={key} value={key}>{label}</option>)}
    </select></label>
    {sort && <button type="button" onClick={() => onChange(sort, order === "desc" ? "asc" : "desc")}
      aria-label={order === "desc" ? "Sorted descending. Switch to ascending" : "Sorted ascending. Switch to descending"}>{order === "desc" ? "↓ Descending" : "↑ Ascending"}</button>}
  </div>;
}

function membership(row: Evidence) {
  const match = row.matchedGene;
  if (!match) return null;
  const directions = {up: "Upregulated members", down: "Downregulated members", "up/down": "Up- and downregulated members"};
  return match.symbol + " · " + directions[match.direction];
}

function RecordDetails({row, from}: {row: Evidence; from: string}) {
  const panel = knownSource(row.sourceFile);
  const paired = row.studySlug === "krieger" && row.donor && ["signature-score", "drug-response"].includes(row.type)
    ? "/search?" + new URLSearchParams({study: row.studySlug, donor: row.studySlug + "::" + row.donor, drug: row.drug})
    : null;
  const facts = [
    {label: "Drug", value: row.drugLabel}, {label: "Signature", value: row.signature},
    {label: "Donor (within study)", value: row.donor},
    {label: "Signature members", value: membership(row)}, {label: "Method", value: row.method},
    {label: "Disease", value: row.disease}, {label: "Registered tumor site", value: row.tissue.label}, {label: "Culture model", value: row.model},
    {label: "Denominator or comparison scope", value: row.denominator}, ...(row.details || [])
  ].filter(fact => fact.value);
  return <div className="record-sheet" id={"record-" + row.id}>
    <dl>{facts.map(({label, value}, index) => <div key={index}><dt>{evidenceText(label)}</dt><dd>{value && evidenceText(value)}</dd></div>)}</dl>
    <div className="record-origin"><span>Source</span><a href={panel ? sourceUrl(panel) : siteUrl(row.sourceUrl)} download>
      <Download size={14} aria-hidden="true"/>{panel ? sourceTitle(panel) : evidenceText(row.sourceFile)}</a><span>row {row.sourceRow} (header included)</span>
      {row.type === "signature-score" && <a href={siteUrl("/api/evidence-sources/signature-definitions.json")} download title="Download the signature definition for this release">
        <Download size={13} aria-hidden="true"/>Signature definition (JSON)</a>}
      {paired && <Link to={paired}>Scores and assays for the same model and drug <ChevronRight size={13} aria-hidden="true"/></Link>}
    </div>
  </div>;
}

export function EvidenceTable({page, from, navigatePage, resizePage}: {
  page: EvidencePage; from: string; navigatePage?: (n: number) => void; resizePage?: (n: number) => void;
}) {
  const [open, setOpen] = useState<string | null>(null);
  const columns = useMemo<ColumnDef<Evidence>[]>(() => [
    {id: "evidence", header: "Evidence type / drug", cell: ({row: {original: item}}) =>
      <div className="evidence-cell">
        <strong>{evidenceText(item.typeLabel)}</strong>
        <small>
          {item.drug && <Link to={`/drugs/${encodeURIComponent(item.drug)}`} className="evidence-link">{item.drugLabel}</Link>}
          {item.signatureSource && <> · {item.signatureSource}</>}
          {item.signature && <> · <Link to={`/signatures/${encodeURIComponent(item.signature)}`} className="evidence-link">{item.signature}</Link></>}
        </small>
        {item.matchedGene && <span className="evidence-gene">{membership(item)}</span>}
      </div>},
    {id: "subject", header: "Study / entity", cell: ({row: {original: item}}) =>
      <div className="evidence-cell">
        {item.studySlug ? <Link to={"/studies/" + encodeURIComponent(item.studySlug)} state={{from}}>{item.studyName}</Link> : <strong>{item.studyName}</strong>}
        <small>{item.donor && item.studySlug ? <Link to={"/studies/" + encodeURIComponent(item.studySlug) + "/donors/" + encodeURIComponent(item.donor)}
          title={"Donor " + item.donor}>{evidenceText(item.subject || item.donor)}</Link> : evidenceText(item.subject || "—")}</small>
      </div>},
    {accessorKey: "result", header: "Result", cell: ({row: {original: item}}) => <span className="record-value">{item.result || "—"}</span>},
    {accessorKey: "statusLabel", header: "Status"},
    {id: "open", header: "Record", cell: ({row: {original: item}}) => <div className="evidence-actions">
      <button type="button" className="record-toggle" aria-expanded={open === item.id}
        aria-controls={open === item.id ? "record-" + item.id : undefined} onClick={() => setOpen(old => old === item.id ? null : item.id)}>
        Details <ChevronDown size={13} aria-hidden="true"/></button>
      {item.pointUrl && <Link to={readerPointUrl(item.pointUrl)} state={{from}}>Analyze <ArrowUpRight size={12} aria-hidden="true"/></Link>}
    </div>}
  ], [open, from]);
  const table = useReactTable({columns, data: page.items, getCoreRowModel: getCoreRowModel(), getRowId: row => row.id});
  const pageCount = Math.max(1, Math.ceil(page.total / page.pageSize));
  const sizes = pageSizes.includes(page.pageSize) ? pageSizes : [...pageSizes, page.pageSize].sort((a, b) => a - b);
  const start = (page.page - 1) * page.pageSize + 1;
  return <>
    <div className="evidence-scroll" tabIndex={0} role="region" aria-label="Horizontally scrollable evidence table">
      <table className="evidence-table" aria-label="Drug-response signature and cell-state evidence">
        <thead>{table.getHeaderGroups().map(group => <tr key={group.id}>{group.headers.map(header =>
          <th key={header.id} scope="col">{flexRender(header.column.columnDef.header, header.getContext())}</th>
        )}</tr>)}</thead>
        <tbody>{table.getRowModel().rows.map(row => <Fragment key={row.id}><tr className={open === row.id ? "is-open" : undefined}>
          {row.getVisibleCells().map(cell => <td key={cell.id}>{flexRender(cell.column.columnDef.cell, cell.getContext())}</td>)}
        </tr>{open === row.id && <tr><td colSpan={columns.length} className="record-sheet-cell"><RecordDetails row={row.original} from={from}/></td></tr>}</Fragment>)}</tbody>
      </table>
    </div>
    {navigatePage && resizePage && <div className="evidence-pagination">
      <span>{start}–{start + page.items.length - 1} / {page.total.toLocaleString()}</span>
      <label>Per page <select aria-label="Records per page" value={page.pageSize} onChange={e => resizePage(Number(e.target.value))}>{sizes.map(size =>
        <option key={size} value={size}>{size}</option>)}</select></label>
      <div><button type="button" aria-label="Previous" disabled={page.page <= 1} onClick={() => navigatePage(page.page - 1)}><ChevronLeft size={16}/></button>
        <span>{page.page} / {pageCount}</span>
        <button type="button" aria-label="Next" disabled={page.page >= pageCount} onClick={() => navigatePage(page.page + 1)}><ChevronRight size={16}/></button></div>
    </div>}
  </>;
}

