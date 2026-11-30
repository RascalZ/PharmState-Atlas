import { Link, useLocation } from "react-router-dom";
import { ChevronRight, RotateCcw } from "lucide-react";
import { useAnalysisIndex } from "./useAnalysisIndex";
import {ToolDrugScope} from "./ToolDrugScope";
import {analysisUrl, evidenceStudies, panelToolKeys, toolCatalog, type EvidenceToolKey} from "./toolLinks";
import "./paper-entries.css";

export function StudyAnalyses({slug, listFrom}: {slug: string; listFrom?: string}) {
  const location = useLocation();
  const {panels, failed, retry} = useAnalysisIndex();
  const available = panels && panelToolKeys.flatMap(key => {
    const tool = toolCatalog[key];
    const panel = tool.panels.find(id => panels.some(p => p.id === id && p.studies.includes(slug)));
    return panel ? [{key, tool, to:analysisUrl(panel,slug)}] : [];
  });
  const entries = available && [
    ...available,
    ...(Object.keys(evidenceStudies) as EvidenceToolKey[]).filter(key=>evidenceStudies[key].includes(slug))
      .map(key=>({key,tool:toolCatalog[key],to:"/tools/"+key+"?"+new URLSearchParams({study:slug})}))
  ];
  if (entries?.length === 0) return null;
  return <section className="study-paper" aria-labelledby="study-analyses-title">
    <h2 id="study-analyses-title">Analysis tools</h2>
    {failed ? <div role="status">
      <p>The analysis list is temporarily unavailable.</p>
      <button type="button" className="outline" onClick={retry}><RotateCcw size={13}/>Reload</button>
    </div> : !entries ? <p role="status">Loading analyses…</p>
    : entries.length ? <ul className="study-paper-list">{entries.map(({key,tool,to}) =>
      <li key={key}>
        <Link to={to} state={{from: location.pathname + location.search, listFrom}}>
          <strong>{tool.name}</strong>
          {"singleDrug" in tool ? <ToolDrugScope tool={key}/> : <span>{tool.description}</span>}
          <ChevronRight size={15} aria-hidden="true"/>
        </Link>
      </li>
    )}</ul>
    : null}
  </section>;
}
