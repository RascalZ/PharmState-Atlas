import { useEffect, useState } from "react";

export const facetLabels = {
  type: "Evidence type", drug: "Drug", study: "Study", tissue: "Registered tumor site", disease: "Disease", model: "Culture model",
  donor: "Donor (within study)", method: "Assay or scoring method", source: "Signature source", signature: "Signature ID",
  state: "Cell-state readout", status: "Record status",
} as const;

export type FacetKey = keyof typeof facetLabels;
export const facetKeys = Object.keys(facetLabels) as FacetKey[];
export type FacetOption = {value: string; label: string; count: number};
export interface Evidence {
  id: string;
  drug: string;
  drugLabel: string;
  signature: string | null;
  signatureSource?: string;
  studySlug: string | null;
  studyName: string;
  disease: string;
  tissue: {id:string; label:string};
  model: string;
  type: string;
  typeLabel: string;
  method: string;
  subject: string;
  donor: string | null;
  status: string;
  statusLabel: string;
  result: string;
  denominator: string;
  pointUrl: string | null;
  sourceFile: string;
  sourceRow: number;
  sourceUrl: string;
  details?: {label: string; value: string}[];
  matchedGene?: {symbol: string; direction: "up" | "down" | "up/down"} | null;
}
export interface EvidencePage {
  total: number;
  page: number;
  pageSize: number;
  inventory: {records: number; studies: number; drugs: number};
  facets: Record<FacetKey, FacetOption[]>;
  items: Evidence[];
}

export const pageSizes = [10, 20, 50];
export const sortLabels = {type:"Evidence type", drug:"Drug", study:"Study", subject:"Study-specific entity", status:"Record status", sourceRow:"Source row"};

export function evidenceQuery(params: URLSearchParams) {
  const query = new URLSearchParams();
  for (const key of ["q", "gene", ...facetKeys]) {
    const value = params.get(key)?.trim();
    if (value) query.set(key, value);
  }
  const page = Number(params.get("page"));
  const size = Number(params.get("pageSize"));
  const sort = params.get("sort");
  if (sort && Object.hasOwn(sortLabels, sort)) {
    query.set("sort", sort);
    if (params.get("order") === "desc") query.set("order", "desc");
  }
  if (Number.isSafeInteger(page) && page > 1) query.set("page", String(page));
  if (Number.isSafeInteger(size) && size >= 1 && size <= 100) query.set("pageSize", String(size));
  return query.toString();
}

export function useEvidencePage(query: string) {
  const [attempt, setAttempt] = useState(0);
  const [state, setState] = useState<{key: string; data?: EvidencePage; error?: string}>();
  const key = query + "#" + attempt;
  useEffect(() => {
    const abort = new AbortController();
    fetch(siteUrl("/api/search" + (query ? "?" + query : "")), {signal: abort.signal})
      .then(async response => {
        if (!response.ok) throw new Error(response.status === 400 ? "Invalid search parameters. Adjust the filters and try again." : "Evidence records are temporarily unavailable.");
        const page: EvidencePage = await response.json();
        if (!Array.isArray(page.items) || !page.facets || !page.inventory || !Number.isInteger(page.total)) {
          throw new Error("The evidence response is invalid. Reload the page.");
        }
        if (!abort.signal.aborted) setState({key, data: page});
      }).catch(error => {
        if (!abort.signal.aborted) setState({key, error: error.message || "Evidence records are temporarily unavailable."});
      });
    return () => abort.abort();
  }, [query, key]);
  return {
    data: state?.key === key ? state.data : undefined,
    error: state?.key === key ? state.error : undefined,
    lastPage: state?.data,
    retry: () => setAttempt(n => n + 1)
  };
}
import {siteUrl} from "./siteUrl";
