import {Fragment, useEffect, useMemo, useRef, type CSSProperties, type KeyboardEvent} from "react";
import {studyName} from "./FigureData";
import {Choice, EmptySelection, Export, Source} from "./EvidenceWidgets";
import {drugName, finite, sourceUrl, unique, type PairedData, type PairPoint, type PairSeries, type Update} from "./evidenceWorkbenchData";
import {downloadCsv} from "./toolKit";
import "./culture-response-matrix.css";

type Culture = {line:string; donor:string; measurements:Map<string,PairPoint>};
const predictors:Record<string,string> = {krieger:"ucell_signed",gse64392:"signature_rank"};
const collator = new Intl.Collator("en",{numeric:true});
const labelValue = (value:number, digits:number) => value.toLocaleString("en-US",{maximumSignificantDigits:digits,useGrouping:false});

function matrixData(series:PairSeries[]) {
  const lines = new Map<string,Culture>();
  const ranges = new Map<string,{min:number;max:number}>();
  for (const group of series) {
    const observed = group.points.filter(p=>finite(p.y) && !p.censored).map(p=>p.y!);
    if (observed.length) ranges.set(group.drug,{min:Math.min(...observed),max:Math.max(...observed)});
    for (const point of group.points) {
      const line = lines.get(point.line) ?? {line:point.line,donor:point.donor,measurements:new Map<string,PairPoint>()};
      if (line.donor!==point.donor || line.measurements.has(group.drug)) return null;
      line.measurements.set(group.drug,point);
      lines.set(point.line,line);
    }
  }
  return {lines:[...lines.values()].sort((a,b)=>collator.compare(a.line,b.line)),ranges};
}
function moveCell(event:KeyboardEvent<HTMLTableElement>) {
  const moves:Record<string,[number,number]> = {ArrowLeft:[0,-1],ArrowRight:[0,1],ArrowUp:[-1,0],ArrowDown:[1,0]};
  const target = event.target;
  const step = moves[event.key];
  if (!step || !(target instanceof HTMLButtonElement) || target.dataset.row===undefined) return;
  let row = Number(target.dataset.row), col = Number(target.dataset.col);
  const {rows} = event.currentTarget;
  const width = rows[0].cells.length-1;
  const height = event.currentTarget.querySelectorAll("tbody th[scope=row]").length;
  event.preventDefault();
  while (true) {
    row+=step[0]; col+=step[1];
    if (row<0 || col<0 || row>=height || col>=width) return;
    const button = event.currentTarget.querySelector<HTMLButtonElement>(`button[data-row="${row}"][data-col="${col}"]`);
    if (button) { button.focus(); return; }
  }
}

export default function CultureResponseMatrix({data,params,update}:{data:PairedData; params:URLSearchParams; update:Update}) {
  const primary = useMemo(()=>data.series.filter(s=>s.primary && s.predictor===predictors[s.study]),[data]);
  const study = params.get("matrixStudy") || params.get("study") || "krieger";
  const studied = primary.filter(s=>s.study===study);
  const endpoint = params.get("matrixEndpoint") || (!params.has("matrixStudy") && params.get("endpoint")) ||
    studied.find(s=>s.endpoint==="proliferation_inhibition_AUC")?.endpoint || studied[0]?.endpoint || "";
  const series = useMemo(()=>primary.filter(s=>s.study===study && s.endpoint===endpoint),[primary,study,endpoint]);
  const matrix = useMemo(()=>matrixData(series),[series]);
  const meta = series[0];
  const allDrugs = unique(series.map(s=>s.drug)).sort((a,b)=>collator.compare(drugName(a),drugName(b)));
  const chosenDrug = params.get("matrixDrug") || "";
  const donorParam = params.get("matrixDonor") ?? (!params.has("matrixStudy") ? params.get("donor") : null);
  const donor = donorParam==="all" ? "" : donorParam || "";
  const drugs = chosenDrug ? allDrugs.filter(drug=>drug===chosenDrug) : allDrugs;
  const lines = matrix?.lines.filter(line=>!donor || line.donor===donor) ?? [];
  const pickedLine = params.get("matrixLine"), pickedDrug = params.get("matrixSelectedDrug") || "";
  const pickedSeries = series.find(s=>s.drug===pickedDrug);
  const trigger = useRef<HTMLButtonElement|null>(null);
  const selectedCell = useRef<HTMLButtonElement|null>(null);
  useEffect(()=>{selectedCell.current?.focus({preventScroll:true});},[]);
  const set = (fields:Record<string,string|null>) => update({matrixLine:null,matrixSelectedDrug:null,...fields});
  const close = () => { set({}); trigger.current?.focus({preventScroll:true}); };
  function exportCells() {
    if (!meta) return;
    const rows = lines.flatMap(line=>drugs.map(drug=>{
      const p=line.measurements.get(drug);
      return [data.version, study, endpoint, meta.unit, meta.exposure,line.line,line.donor,drug,p?.y ?? null,
        !finite(p?.y) ? "missing" : p?.censored ? "right-censored" : "observed",
        p?.source ?? null,p?.sourceKey ? sourceUrl(p.sourceKey) : null,p?.sourceRow ?? null,p?.authorRows ?? null,
        study==="gse64392" && p ? sourceUrl("utrecht-response") : null];
    }));
    downloadCsv("culture-response-"+study+"-"+endpoint+".csv",
      ["version","study","endpoint","unit","exposure","culture_line","study_donor","drug","value_or_lower_bound","measurement_status","source_file","source_url","source_csv_row","author_records","replicate_source_url"],rows);
  }
  return <div className="culture-matrix">
    <div className="tool-controls">
      <Choice label="Study" options={unique(primary.map(s=>s.study))} value={study} format={studyName}
        onChange={v=>set({matrixStudy:v,matrixEndpoint:null,matrixDonor:"all",matrixDrug:null})}/>
      <Choice label="Measured endpoint" options={unique(studied.map(s=>s.endpoint))} value={endpoint} format={v=>studied.find(s=>s.endpoint===v)?.endpointLabel || v}
        onChange={v=>set({matrixEndpoint:v})}/>
      <Choice label="Donor" options={["",...unique((matrix?.lines??[]).map(c=>c.donor))]} value={donor} format={v=>v || "All donors"}
        onChange={v=>set({matrixDonor:v || "all"})}/>
      <Choice label="Drug" options={["",...allDrugs]} value={chosenDrug} format={v=>v?drugName(v):"All drugs"}
        onChange={v=>set({matrixDrug:v || null})}/>
    </div>
    {!meta || !matrix ? <EmptySelection message={!matrix?"Ambiguous measurements for this culture line and drug.":"No measured endpoint matches this selection."}
      reset={()=>set({matrixStudy:"krieger",matrixEndpoint:"proliferation_inhibition_AUC",matrixDrug:null,matrixDonor:"all"})}/> : <>
      <div className="tool-section-head"><h3>{meta.endpointLabel}{!meta.endpointLabel.includes(meta.unit) && <small> ({meta.unit})</small>}</h3><Export count={lines.length*drugs.length} onClick={exportCells}/></div>
      <p className="eb-note">{studyName(study)} · {meta.exposure} · {lines.length} culture {lines.length===1?"line":"lines"} · {drugs.length} {drugs.length===1?"drug":"drugs"}. {meta.direction}.</p>
      {!!lines.length && !!drugs.length ? <>
        <div className="matrix-legend"><span>Lower</span><i aria-hidden="true"/><span>Higher within each drug</span>
          {endpoint==="LD50" && <span className="matrix-key-bound"><b>&gt;</b> Right-censored lower bound</span>}</div>
        <div className="tool-scroll" role="region" aria-label="Culture response matrix" tabIndex={0}><table className="tool-table matrix-table" onKeyDown={moveCell} aria-label={studyName(study)+", "+meta.endpointLabel+", "+meta.exposure}>
          <thead><tr><th scope="col">Culture line</th>{drugs.map(drug=><th key={drug} scope="col">{drugName(drug)}</th>)}</tr></thead>
          <tbody>{lines.map((line,rowIndex)=>{
            const selected = pickedLine===line.line && drugs.includes(pickedDrug) ? line.measurements.get(pickedDrug) : undefined;
            return <Fragment key={line.line}><tr><th scope="row">{line.line}</th>{drugs.map((drug,colIndex)=>{
              const p = line.measurements.get(drug);
              if (!p || !finite(p.y)) return <td key={drug} aria-label="No measurement"/>;
              const active = selected===p;
              const domain = matrix.ranges.get(drug);
              const pos = domain && domain.max>domain.min ? (p.y-domain.min)/(domain.max-domain.min) : 0.5;
              const value = (p.censored?"> ":"")+labelValue(p.y,4);
              return <td key={drug}><button type="button" className={p.censored?"matrix-cell matrix-bound":"matrix-cell"}
                style={p.censored?undefined:{"--cell-ink":(8+pos*38)+"%"} as CSSProperties}
                ref={active?selectedCell:undefined} data-row={rowIndex} data-col={colIndex} aria-expanded={active} aria-controls={active?"response-cell-detail":undefined}
                aria-label={line.line+", "+drugName(drug)+", "+value+" "+meta.unit}
                onClick={e=>{trigger.current=e.currentTarget; update({matrixLine:active?null:line.line,matrixSelectedDrug:active?null:drug});}}>{value}</button></td>;
            })}</tr>
              {selected && finite(selected.y) && <tr className="matrix-detail-row"><td colSpan={drugs.length+1}>
                <div className="eb-detail" id="response-cell-detail" aria-live="polite">
                  <div className="matrix-detail-head"><strong>{line.line} · {drugName(pickedDrug)}</strong><button type="button" className="eb-action" onClick={close}>Close</button></div>
                  <p>Donor {line.donor} · {studyName(study)} · {meta.exposure}</p>
                  <p>{meta.endpointLabel} <strong>{selected.censored?"> ":""}{labelValue(selected.y,12)} {meta.unit}</strong>{selected.censored?" (right-censored lower bound)":""}</p>
                  <p><Source id={selected.sourceKey}>{selected.source}, row {selected.sourceRow}</Source> · {selected.authorRows.replace(/^Supplementary Table [^·]+ · /i,"").replace(/^S2b rows /i,"Author rows ")}
                    {study==="gse64392" && <> · <Source id="utrecht-response">Published replicate measurements</Source></>}</p>
                  {pickedSeries && <button className="eb-action" type="button" onClick={()=>update({
                    view:null,study,drug:pickedDrug,endpoint,predictor:pickedSeries.predictor,signature:pickedSeries.signature,
                    donor:line.donor,line:line.line,selectedDonor:line.donor,matrixStudy:study,matrixEndpoint:endpoint,
                    matrixDonor:donor || "all"
                  })}>View paired score</button>}
                </div>
              </td></tr>}
            </Fragment>;
          })}</tbody>
        </table></div>
        <p className="eb-note">Color uses each drug’s observed range across culture lines. Assay dose ranges are source-specific.</p>
      </> : <EmptySelection message="No culture lines or drugs match these filters." reset={()=>set({matrixDrug:null,matrixDonor:"all"})}/>}
    </>}
  </div>;
}
