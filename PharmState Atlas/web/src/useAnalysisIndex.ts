import { useEffect, useState } from "react";
import {siteUrl} from "./siteUrl";
import type {Panel} from "./FigureData";
import {datasetPanel} from "./toolLinks";

export interface IndexedPanel { id: Panel; studies: string[]; rowCount?: number }

export const analysisDrugs = [
  {slug: "irinotecan", name: "Irinotecan", english: "Irinotecan", source: "GDSC", signature: "sig-20898"},
  {slug: "oxaliplatin", name: "Oxaliplatin", english: "Oxaliplatin", source: "CTRP", signature: "sig-21426"}
] as const;

export function panelDrug(panel: Panel) {
  return panel === "2" ? analysisDrugs[1] : analysisDrugs[0];
}

function indexedDataset(value: unknown): IndexedPanel {
  if (!value || typeof value !== "object") throw new Error("Invalid dataset");
  const item = value as {key?:string;rowCount?:number;studies?:string[]};
  const id = item.key && datasetPanel(item.key);
  if (!id || !Number.isSafeInteger(item.rowCount) || item.rowCount! < 0 ||
      !Array.isArray(item.studies) || !item.studies.every(s => typeof s === "string")) throw new Error("Invalid dataset index");
  return {id, studies:item.studies, rowCount:item.rowCount};
}

export function useAnalysisIndex() {
  const [panels, setPanels] = useState<IndexedPanel[] | null>(null);
  const [failed, setFailed] = useState(false);
  const [attempt, setAttempt] = useState(0);
  useEffect(() => {
    const controller = new AbortController();
    setFailed(false);
    fetch(siteUrl("/api/datasets"), {signal: controller.signal})
      .then(async response => {
        if (!response.ok) throw new Error("Analysis index unavailable");
        const data = await response.json();
        if (!Array.isArray(data.datasets)) throw new Error("Invalid analysis index");
        const datasets = data.datasets.map(indexedDataset);
        if (!controller.signal.aborted) setPanels(datasets);
      })
      .catch(() => { if (!controller.signal.aborted) setFailed(true); });
    return () => controller.abort();
  }, [attempt]);
  return {panels, failed, retry: () => setAttempt(n => n + 1)};
}
