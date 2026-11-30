import {toolCatalog,type ToolKey} from "./toolLinks";
import "./tool-drug-scope.css";

export function ToolDrugScope({tool}:{tool:ToolKey}) {
  const entry=toolCatalog[tool];
  if (!("singleDrug" in entry)) return null;
  return <span className="tool-drug-scope" data-drug={entry.singleDrug}>{entry.singleDrug} only</span>;
}
