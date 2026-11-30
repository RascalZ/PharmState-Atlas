import {datasetUrl,sourceUrl,sourceTitle} from "./toolLinks";
import {siteUrl} from "./siteUrl";
import { useMemo, useState } from "react";
import { flexRender, getCoreRowModel, getPaginationRowModel, useReactTable, type ColumnDef } from "@tanstack/react-table";
import { ChevronLeft, ChevronRight, Search, X } from "lucide-react";
import { Link, useLocation } from "react-router-dom";
import { donorName, integer, pretty, reasonLabel, rowName, statusLabel, studyName, valueLabel, type Panel, type FigureRow, type FigureResponse, type Selection } from "./FigureData";

function Pair({name, value, active}: {name: string; value: React.ReactNode; active?: boolean}) {
  return <><dt>{name}</dt><dd className={active ? "fig-active-value" : undefined}>{value}</dd></>;
}

type DetailsProps = {
  panel: Panel; row: FigureRow; source: FigureResponse["source"]; metric?: Selection["metric"];
  reference?: FigureRow; onPick: (point: Selection) => void; onClose: () => void;
};

export function PointDetails({panel, row, source, metric, reference, onPick, onClose}: DetailsProps) {
  const location = useLocation();
  const unit = panel === "1C" || row.measurement?.includes("nucle") ? "nuclei" : "cells";
  const reason = row.reason || row.modelReason;
  return <aside className="fig-detail" id="figure-point-detail" tabIndex={-1} aria-label="Record details">
    <header className="fig-detail-head">
      <div><p>{panel === "1B" ? "Gene set" : "Donor"}</p><h2>{rowName(panel, row)}</h2></div>
      <button type="button" className="fig-close" aria-label="Close record details" onClick={onClose}><X size={18}/></button>
    </header>
    <Link className="fig-study-link" to={"/studies/" + row.studySlug}
      state={{from: location.pathname + location.search, listFrom: location.state?.listFrom ?? location.state?.from}}>
      {studyName(row.studySlug)}<ChevronRight size={13} aria-hidden="true"/>
    </Link>
    <dl className="fig-facts">
      {panel === "1A" && <>
        <Pair name="Cell-cycle RNA difference" active={metric === "value"} value={pretty(row.value, 6)}/>
        <Pair name="Unit" value="164-gene mean log1p(CP10k)"/>
        <Pair name="Eligible / registered culture units" value={integer(row.fitUnits) + " / " + integer(row.registeredUnits)}/>
      </>}
      {panel === "1B" && <>
        <Pair name="Equally weighted donor mean" active={metric === "value"} value={pretty(row.value, 6)}/>
        <Pair name="Unit" value="164-gene mean log1p(CP10k)"/>
        <Pair name="Donors / culture units covered" value={integer(row.donorN) + " / " + integer(row.unitN)}/>
        <Pair name="Donors covered" value={row.donors?.map(donorName).join(", ") || "—"}/>
      </>}
      {panel === "1C" && <>
        <Pair name="Cell-cycle RNA difference" active={metric === "rna"} value={pretty(row.rna, 6) + " · mean log1p(CP10k)"}/>
        <Pair name="Motif accessibility difference" active={metric === "atac"} value={pretty(row.atac, 6) + " · chromVAR Z"}/>
      </>}
      {panel === "2" && <>
        <Pair name="Scoring method" value={row.method}/>
        <Pair name="High-group events / total" value={integer(row.highEvents) + " / " + integer(row.highN)}/>
        <Pair name="High-group joint-low fraction" active={metric === "highPct"} value={row.highPct == null ? "—" : pretty(row.highPct, 3) + "%"}/>
        <Pair name="Low-group events / total" value={integer(row.lowEvents) + " / " + integer(row.lowN)}/>
        <Pair name="Low-group joint-low fraction" active={metric === "lowPct"} value={row.lowPct == null ? "—" : pretty(row.lowPct, 3) + "%"}/>
        <Pair name="Difference (percentage points)" value={pretty(row.differencePP, 4)}/>
        {!row.plotted && <Pair name="Candidate high / low counts" value={integer(row.candidateHighN) + " / " + integer(row.candidateLowN)}/>}
      </>}
      {panel !== "2" && <Pair name={(panel === "1B" ? "Gene set high / low counts" : "High / low counts") + " (" + unit + ")"} value={integer(row.highN) + " / " + integer(row.lowN)}/>}
      {panel === "1B" && row.kind === "control" && <>
        <Pair name={"Observed-signature high / low counts (" + unit + ")"} value={integer(row.realHighN) + " / " + integer(row.realLowN)}/>
        {reference && <Pair name="Observed signature in this study" value={<button type="button" className="fig-point-link"
          onClick={() => onPick({row: reference.sourceRow, metric: "value"})}>{pretty(reference.value, 6)} ↗</button>}/>}
      </>}
      {(!row.plotted || row.modelStatus === "HOLD_conditional") && <Pair name="Comparison status" value={statusLabel(panel, row)}/>}
      {reason && <Pair name={panel === "1A" && row.plotted ? "Why some units are on hold" : "Reason"} value={reasonLabel(reason)}/>}
    </dl>
    <div className="fig-source">
      <a href={sourceUrl(panel)} download>{sourceTitle(panel)} CSV</a> · row {row.sourceRow}
      <details key={panel + row.sourceRow}>
      <summary>Source details</summary>
      <p>CSV row numbers include the header.</p>
      {panel === "1B" && row.kind === "real" && <p>Gene set ID <code>{row.setId}</code></p>}
      {row.upstreamLine != null && <p>Upstream record · row {row.upstreamLine}</p>}
      <p><a href={siteUrl(datasetUrl(panel)+"/source.csv")} download>Frozen source CSV</a> · SHA-256 <code>{source.sha256}</code></p>
      {row.unitIds?.length > 0 && <p>Culture unit <code>{row.unitIds.join(", ")}</code></p>}
      </details>
    </div>
  </aside>;
}

type TableProps = {panel: Panel; rows: FigureRow[]; selected: number | null; onPick: (point: Selection) => void};
const pageSize = 8;

export function PointTable({panel, rows, selected, onPick}: TableProps) {
  const [search, setSearch] = useState("");
  const [pagination, setPagination] = useState({pageIndex: 0, pageSize});
  const filtered = useMemo(() => {
    const query = search.trim().toLowerCase();
    if (!query) return rows;
    return rows.filter(row => [studyName(row.studySlug), rowName(panel, row), row.setId, row.sourceRow, statusLabel(panel, row), row.method]
      .join(" ").toLowerCase().includes(query));
  }, [search, rows, panel]);

  const columns = useMemo<ColumnDef<FigureRow>[]>(() => [
    {id: "point", header: panel === "1B" ? "Gene set" : "Donor", cell: ({row}) =>
      <button type="button" className="fig-point-link" aria-pressed={selected === row.original.sourceRow}
        onClick={() => onPick({row: row.original.sourceRow})}>{rowName(panel, row.original)}</button>},
    {id: "study", header: "Study", cell: ({row}) => studyName(row.original.studySlug)},
    {id: "value", header: () => panel === "2" ? "High / low joint-low fractions" : <>
      {panel === "1C" ? "RNA / ATAC differences" : panel === "1B" ? "Equally weighted donor mean" : "Cell-cycle RNA difference"}
      <small className="fig-header-unit">{panel === "1C" ? "Mean log1p(CP10k) / chromVAR Z" : "Mean log1p(CP10k)"}</small></>,
      cell: ({row}) => valueLabel(panel, row.original)},
    {id: "count", header: "High / low group counts", cell: ({row}) => {
      const {highN, lowN, measurement} = row.original;
      if (highN == null && lowN == null) return "—";
      return integer(highN) + " / " + integer(lowN) + (measurement === "nucleus" ? " nuclei" : " cells");
    }},
    {id: "status", header: "Status", cell: ({row}) => statusLabel(panel, row.original)}
  ], [panel, onPick, selected]);
  const table = useReactTable({
    data: filtered, columns, getRowId: row => String(row.sourceRow),
    getCoreRowModel: getCoreRowModel(), getPaginationRowModel: getPaginationRowModel(),
    state: {pagination}, onPaginationChange: setPagination, autoResetPageIndex: false
  });
  return <section className="fig-table-block" aria-label="Point data table">
    <div className="fig-table-heading">
      <h2>Point data <small>{filtered.length} records</small></h2>
      <label className="fig-table-search"><Search size={15}/><input type="search" aria-label="Filter point data"
        placeholder={panel === "1B" ? "Search by gene set or row number" : "Search by donor or row number"} value={search}
        onChange={e => { setSearch(e.target.value); setPagination({pageIndex: 0, pageSize}); }}/></label>
    </div>
    <div className="fig-table-scroll" tabIndex={0} role="region" aria-label="Horizontally scrollable point data table">
      <table><thead>{table.getHeaderGroups().map(group => <tr key={group.id}>
        {group.headers.map(column => <th key={column.id} scope="col">{flexRender(column.column.columnDef.header, column.getContext())}</th>)}
      </tr>)}</thead><tbody>{table.getRowModel().rows.map(row => <tr key={row.id} data-selected={selected === row.original.sourceRow}>
        {row.getVisibleCells().map(cell => <td key={cell.id}>{flexRender(cell.column.columnDef.cell, cell.getContext())}</td>)}
      </tr>)}</tbody></table>
    </div>
    {!filtered.length && <p className="fig-empty">No matching records</p>}
    {table.getPageCount() > 1 && <div className="fig-pager">
      <span>{pagination.pageIndex * pageSize + 1}–{Math.min(filtered.length, (pagination.pageIndex + 1) * pageSize)} / {filtered.length}</span>
      <button type="button" aria-label="Previous table page" disabled={!table.getCanPreviousPage()} onClick={() => table.previousPage()}><ChevronLeft size={17}/></button>
      <button type="button" aria-label="Next table page" disabled={!table.getCanNextPage()} onClick={() => table.nextPage()}><ChevronRight size={17}/></button>
    </div>}
  </section>;
}
