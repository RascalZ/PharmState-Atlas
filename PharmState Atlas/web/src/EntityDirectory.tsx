import {Link, useSearchParams} from "react-router-dom";
import {flexRender, getCoreRowModel, getSortedRowModel, getPaginationRowModel, useReactTable, type ColumnDef} from "@tanstack/react-table";
import {ArrowDown, ArrowUp, ChevronsUpDown, Search} from "lucide-react";
import {useAtlas, donorSearch, type AtlasDonor, type AtlasDrug, type AtlasSignature} from "./atlasData";

function EntityTable<T>({rows, columns, name}:{rows:T[]; columns:ColumnDef<T>[]; name:string}) {
  const table = useReactTable({data:rows, columns, initialState:{pagination:{pageSize:15}},
    getCoreRowModel:getCoreRowModel(), getSortedRowModel:getSortedRowModel(), getPaginationRowModel:getPaginationRowModel()});
  const page=table.getState().pagination.pageIndex;
  return <>
    <div className="atlas-table-wrap" role="region" tabIndex={0} aria-label={name}>
      <table className="atlas-entity-table"><thead>
        {table.getHeaderGroups().map(group => <tr key={group.id}>{group.headers.map(h => {
          const sort=h.column.getIsSorted(), Icon=sort==="asc"?ArrowUp:sort==="desc"?ArrowDown:ChevronsUpDown;
          return <th key={h.id} scope="col" aria-sort={sort==="asc"?"ascending":sort==="desc"?"descending":"none"}>
            <button onClick={h.column.getToggleSortingHandler()}>{flexRender(h.column.columnDef.header,h.getContext())}<Icon size={12}/></button></th>;
        })}</tr>)}</thead>
        <tbody>{table.getRowModel().rows.map(row => <tr key={row.id}>{row.getVisibleCells().map(cell =>
          <td key={cell.id}>{flexRender(cell.column.columnDef.cell,cell.getContext())}</td>)}</tr>)}</tbody></table></div>
    {!rows.length && <p role="status" className="atlas-no-data">No matching records</p>}
    {table.getPageCount()>1 && <nav className="study-pagination" aria-label={name+" pagination"}>
      <button onClick={() => table.previousPage()} disabled={!table.getCanPreviousPage()}>Previous</button>
      <span>{page+1} / {table.getPageCount()}</span>
      <button onClick={() => table.nextPage()} disabled={!table.getCanNextPage()}>Next</button>
    </nav>}
  </>;
}

const drugColumns:ColumnDef<AtlasDrug>[] = [
  {accessorKey:"label",header:"Drug",cell:({row:{original:r}}) => <Link to={"/drugs/"+r.id}>{r.label}{r.label.toLowerCase()!==r.name.toLowerCase() && <small>{r.name}</small>}</Link>},
  {accessorKey:"studies",header:"Study"}, {accessorKey:"signatures",header:"Signature"},
  {accessorKey:"donors",header:"Donors with records"},
  {accessorKey:"records",header:"Evidence records",cell:({row:{original:r}}) => <Link to={"/search?drug="+r.id}>{r.records}</Link>}
];
export type DirectoryView="drugs"|"signatures"|"donors";
export default function EntityDirectory({view}:{view:DirectoryView}) {
  const {data,error,retry}=useAtlas();
  const [params,setParams]=useSearchParams();
  const query=params.get("q") ?? "", match=query.trim().toLowerCase();
  const study=params.get("study") || "", disease=params.get("cancer") || "", drug=params.get("drug") || "", source=params.get("source") || "";
  const evaluable=params.get("evaluable")==="1";
  function update(key:string,value:string) {
    const next=new URLSearchParams(params);
    if (value) next.set(key,value); else next.delete(key);
    setParams(next,{replace:key==="q"});
  }
  if (!data) return <p role="status">{error ? <>The catalog could not be loaded. <button onClick={retry}>Retry</button></> : "Loading catalog…"} </p>;
  const studyMap=new Map(data.studies.map(s => [s.slug,s]));
  const drugMap=new Map(data.drugs.map(d => [d.id,d.label]));
  const drugs=data.drugs.filter(d => [d.id,d.name,d.label].some(s => s.toLowerCase().includes(match)));
  const signatures=data.signatures.filter(s => (!source || s.source===source) && (!drug || s.drug===drug) &&
    [s.id,s.source,s.drug,drugMap.get(s.drug) ?? ""].some(label => label.toLowerCase().includes(match)));
  const donors=data.donors.filter(d => (!study || d.study===study) && (!disease || studyMap.get(d.study)?.disease===disease) &&
    (!evaluable || d.evaluable) && (!drug || (evaluable?d.evaluatedDrugs:d.drugIds).includes(drug)) &&
    [d.id,d.study].some(label => label.toLowerCase().includes(match)));
  const signatureColumns:ColumnDef<AtlasSignature>[]=[
    {accessorKey:"id",header:"Signature",cell:({row:{original:s}}) => <Link to={"/signatures/"+s.id}>{s.id}</Link>},
    {accessorKey:"source",header:"Source"}, {accessorKey:"drug",header:"Drug",cell:({row:{original:s}}) => <Link to={"/drugs/"+s.drug}>{drugMap.get(s.drug)}</Link>},
    {accessorKey:"up",header:"Upregulated genes"}, {accessorKey:"down",header:"Downregulated genes"},
    {accessorKey:"records",header:"Evidence records",cell:({row:{original:s}}) => <Link to={"/search?signature="+s.id}>{s.records}</Link>}
  ];
  const donorColumns:ColumnDef<AtlasDonor>[]=[
    {accessorKey:"id",header:"Study-specific donors",cell:({row:{original:d}}) => <Link to={"/studies/"+d.study+"/donors/"+encodeURIComponent(d.id)}>{d.id}</Link>},
    {accessorKey:"study",header:"Study",cell:({row:{original:d}}) => <Link to={"/studies/"+d.study}>{studyMap.get(d.study)?.name}</Link>},
    {accessorFn:d=>studyMap.get(d.study)?.disease,header:"Disease"},
    {accessorKey:"drugs",header:"Drug"},
    {id:"evaluable",accessorFn:d=>drug?d.evaluatedDrugs.includes(drug):d.evaluable,header:"Reportable readout",cell:({getValue})=>getValue() ? "Yes" : "No"},
    {accessorKey:"records",header:"Individual records",cell:({row:{original:d}}) => <Link to={donorSearch(d)}>{d.records}</Link>}
  ];
  const names={drugs:"drugs",signatures:"signatures",donors:"study-specific donors"};
  return <>
    <div className="atlas-filter-row">
      <label className="atlas-filter-text"><Search size={16}/><input type="search" aria-label="Catalog keywords"
        placeholder={{drugs:"Drug name or identifier",signatures:"Signature ID or drug",donors:"Donor ID or study"}[view]} value={query} onChange={e=>update("q",e.target.value)}/></label>
      {view==="signatures" && <>
        <select aria-label="Signature source" value={source} onChange={e=>update("source",e.target.value)}><option value="">All sources</option>
          {[...new Set(data.signatures.map(s=>s.source))].sort().map(v=><option key={v}>{v}</option>)}</select>
        <select aria-label="Associated drug" value={drug} onChange={e=>update("drug",e.target.value)}><option value="">All drugs</option>
          {data.drugs.map(d=><option key={d.id} value={d.id}>{d.label}</option>)}</select>
      </>}
      {view==="donors" && <>
        <select aria-label="Donor study" value={study} onChange={e=>update("study",e.target.value)}><option value="">All studies</option>
          {data.studies.map(s=><option key={s.slug} value={s.slug}>{s.name}</option>)}</select>
        <select aria-label="Donor disease" value={disease} onChange={e=>update("cancer",e.target.value)}><option value="">All diseases</option>
          {[...new Set(data.studies.map(s=>s.disease))].map(d=><option key={d}>{d}</option>)}</select>
        <select aria-label="Drug associated with donor" value={drug} onChange={e=>update("drug",e.target.value)}><option value="">All drugs</option>
          {data.drugs.map(d=><option key={d.id} value={d.id}>{d.label}</option>)}</select>
        <label className="atlas-donor-check"><input type="checkbox" checked={evaluable} onChange={e=>update("evaluable",e.target.checked?"1":"")}/>Reportable readout</label>
      </>}
      <span role="status">{({drugs,signatures,donors})[view].length} {names[view]}</span>
    </div>
    {view==="drugs" ? <EntityTable key={view+params} rows={drugs} columns={drugColumns} name="Drug directory"/> :
      view==="signatures" ? <EntityTable key={view+params} rows={signatures} columns={signatureColumns} name="Signature directory"/> :
      <EntityTable key={view+params} rows={donors} columns={donorColumns} name="Donor directory"/>}
  </>;
}
