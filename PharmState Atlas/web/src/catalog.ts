export interface Study {
  slug: string;
  name: string;
  title: string;
  titleEn?: string;
  context?: string;
  accession: string | null;
  cancer: string;
  tissue: {id:string; label:string};
  model: string;
  platform: string;
  donors: number | null;
  units: number | null;
  scope: string;
  eligibility: "scoped" | "hold";
  comparison: string;
  sourceName: string;
  sourceUrl: string;
  reference: string;
  sourceLine: number;
  cancerCode?: string;
  modelCode?: string;
}
export interface Catalog {
  studies: Study[];
  release: string;
  releaseId: string;
  checkedOn: string;
  publicationStatus: string;
}
export function groupCounts(rows: Study[], field: "cancer" | "model") {
  const counts = new Map<string, number>();
  for (const row of rows) counts.set(row[field], (counts.get(row[field]) ?? 0) + 1);
  return [...counts].sort((a,b) => b[1] - a[1] || a[0].localeCompare(b[0],"en"));
}
export function studyLink(row: Study) { return "/studies/" + encodeURIComponent(row.slug); }
export function eligibilityLabel(value: string) { return value === "hold" ? "Scoring on hold" : "Eligible by comparison"; }
export function isExternalUrl(value: string | null | undefined) {
  if (!value) return false;
  try { return ["https:", "http:"].includes(new URL(value).protocol); } catch { return false; }
}
export function matchesSearch(row: Study, value: string) {
  const text = [row.name, row.accession, row.title, row.titleEn, row.cancer, row.cancerCode, row.tissue?.label, row.model, row.modelCode, row.platform, row.scope, row.comparison, row.reference, row.sourceName].filter(Boolean).join(" ").toLowerCase();
  return value.trim().toLowerCase().split(/\s+/u).every(term => text.includes(term));
}

