import { useMemo } from "react";
import { Link, useLocation, useSearchParams } from "react-router-dom";
import {
  flexRender, getCoreRowModel, getPaginationRowModel, getSortedRowModel,
  useReactTable, type ColumnDef, type SortingState,
} from "@tanstack/react-table";
import { ArrowDown, ArrowUp, ChevronLeft, ChevronRight, ChevronsUpDown, Search } from "lucide-react";
import { useCatalog } from "./App";
import { eligibilityLabel, groupCounts, matchesSearch, studyLink, type Study } from "./catalog";
import "./catalog-ui.css";

export function Status({ value }: { value: string }) {
  return <span className={value === "hold" ? "study-status hold" : "study-status"}>{eligibilityLabel(value)}</span>;
}

const pageSize = 8;
const sortKeys = ["name", "cancer", "model", "donors", "eligibility"];

export default function Directory() {
  const { studies } = useCatalog();
  const [params, setParams] = useSearchParams();
  const location = useLocation();
  const q = params.get("q") ?? "";
  const cancer = params.get("cancer") ?? "";
  const model = params.get("model") ?? "";
  const platform = params.get("platform") ?? "";
  const eligibility = params.get("status") ?? "";
  const selectedPage = Number(params.get("page") || 1);
  const sortKey = params.get("sort") ?? "";
  const sorting: SortingState = sortKeys.includes(sortKey) ? [{ id: sortKey, desc: params.get("dir") === "desc" }] : [];

  const filtered = useMemo(() => studies.filter(row =>
    (!cancer || row.cancer === cancer) && (!model || row.model === model) &&
    (!platform || row.platform === platform) && (!eligibility || row.eligibility === eligibility) && matchesSearch(row, q)),
    [studies, cancer, model, platform, eligibility, q]);
  const pageCount = Math.max(1, Math.ceil(filtered.length / pageSize));
  const page = Number.isSafeInteger(selectedPage) ? Math.min(pageCount, Math.max(1, selectedPage)) : 1;
  const active = Boolean(q || model || cancer || platform || eligibility);

  function update(fields: Record<string, string>, replace = false) {
    const next = new URLSearchParams(params);
    for (const [key, value] of Object.entries(fields)) {
      if (value) next.set(key, value);
      else next.delete(key);
    }
    if (!("page" in fields)) next.delete("page");
    setParams(next, { replace, preventScrollReset: true });
  }

  function clearFilters() {
    update({ q: "", cancer: "", model: "", platform:"", status: "" });
  }

  const columns = useMemo<ColumnDef<Study>[]>(() => [
    { accessorKey: "name", header: "Study", cell: ({ row: { original } }) =>
      <Link className="study-link" to={studyLink(original)} state={{ from: location.pathname + location.search }}
        title={original.title}>{original.name}</Link> },
    { accessorKey: "cancer", header: "Disease" },
    { accessorKey: "model", header: "Culture model" },
    { accessorKey: "donors", header: "Registered donors", cell: ({ row }) => row.original.donors ?? "Unspecified" },
    { accessorKey: "eligibility", header: "Comparison status", cell: ({ row }) => <Status value={row.original.eligibility}/> },
  ], [location.pathname, location.search]);

  const table = useReactTable({
    data: filtered, columns, state: { sorting, pagination: { pageIndex: page - 1, pageSize } },
    getCoreRowModel: getCoreRowModel(), getSortedRowModel: getSortedRowModel(), getPaginationRowModel: getPaginationRowModel(),
    autoResetPageIndex: false,
    onSortingChange: updater => {
      const next = typeof updater === "function" ? updater(sorting) : updater;
      update({ sort: next[0]?.id || "", dir: next[0]?.desc ? "desc" : "" });
    },
  });

  return <section className="browse-directory" aria-label="Study catalog">
    <div className="study-filters" role="search" aria-label="Find and filter studies">
      <label className="study-search"><Search size={17} aria-hidden="true"/>
        <input type="search" aria-label="Find studies" placeholder="Search by study ID or keyword" value={q}
          onChange={e => update({ q: e.target.value }, true)}/>
      </label>
      <select aria-label="Filter by disease" value={cancer} onChange={e => update({ cancer: e.target.value })}>
        <option value="">All diseases</option>{groupCounts(studies, "cancer").map(([name]) => <option key={name}>{name}</option>)}
      </select>
      <select aria-label="Filter by culture model" value={model} onChange={e => update({ model: e.target.value })}>
        <option value="">All models</option>{groupCounts(studies, "model").map(([name]) => <option key={name}>{name}</option>)}
      </select>
      <select aria-label="Filter by comparison status" value={eligibility} onChange={e => update({ status: e.target.value })}>
        <option value="">All statuses</option><option value="scoped">Eligible by comparison</option><option value="hold">Scoring on hold</option>
      </select>
      <select aria-label="Filter by measurement platform" value={platform} onChange={e => update({platform:e.target.value})}>
        <option value="">All platforms</option>{[...new Set(studies.map(s => s.platform))].map(name => <option key={name}>{name}</option>)}
      </select>
      {active && <button className="study-reset" onClick={clearFilters}>Clear filters</button>}
      <span className="browse-count" role="status">{filtered.length} studies</span>
    </div>
    <div className="study-results" role="region" aria-label="Study results" tabIndex={0}>
      <table className="studies-table" aria-label="Registered studies"><thead>
        {table.getHeaderGroups().map(group => <tr key={group.id}>{group.headers.map(header => {
          const order = header.column.getIsSorted();
          const Icon = order === "asc" ? ArrowUp : order === "desc" ? ArrowDown : ChevronsUpDown;
          return <th key={header.id} scope="col" aria-sort={order === "asc" ? "ascending" : order === "desc" ? "descending" : "none"}>
            <button onClick={header.column.getToggleSortingHandler()} title={`Sort by ${header.column.columnDef.header}`}>
              {flexRender(header.column.columnDef.header, header.getContext())}<Icon size={13} aria-hidden="true"/>
            </button>
          </th>;
        })}</tr>)}
      </thead><tbody>
        {table.getRowModel().rows.map(row => <tr key={row.original.slug}>{row.getVisibleCells().map(cell =>
          <td key={cell.id}>{flexRender(cell.column.columnDef.cell, cell.getContext())}</td>)}</tr>)}
      </tbody></table>
    </div>
    {!filtered.length && <p className="study-empty">No studies matched.{active && <button className="study-reset" onClick={clearFilters}>Show all studies</button>}</p>}
    {pageCount > 1 && <nav className="study-pagination" aria-label="Study list pagination">
      <span>{(page - 1) * pageSize + 1}–{Math.min(page * pageSize, filtered.length)} / {filtered.length}</span>
      <button aria-label="Previous" disabled={page <= 1} onClick={() => update({ page: page === 2 ? "" : String(page - 1) })}><ChevronLeft size={16}/></button>
      <span>Page {page} / {pageCount}</span>
      <button aria-label="Next" disabled={page >= pageCount} onClick={() => update({ page: String(page + 1) })}><ChevronRight size={16}/></button>
    </nav>}
  </section>;
}
