import type { FigureRow } from "./FigureData";

export type CycleMode = "rna" | "paired";
export type CycleStatus = "included" | "held" | "support";
export const cycleStatusLabels: Record<CycleStatus,string> = {included:"Included", held:"Held", support:"Below minimum group size"};

type CycleEntry = {
  row: FigureRow; status: CycleStatus; rna: number | null; atac: number | null;
};
function median(values: number[]) {
  if (!values.length) return null;
  const ordered = [...values].sort((a,b) => a-b);
  const middle = Math.floor(ordered.length / 2);
  return ordered.length % 2 ? ordered[middle] : (ordered[middle-1] + ordered[middle]) / 2;
}

export function analyzeCycle(rows: FigureRow[], study: string, mode: CycleMode, minN: number, cutoff: number) {
  const entries: CycleEntry[] = [];
  const groups = new Map<string,CycleEntry[]>();
  for (const row of rows) {
    if (study && study !== row.studySlug) continue;
    const rna = (mode === "paired" ? row.rna : row.value) ?? null;
    const atac = mode === "paired" ? row.atac ?? null : null;
    let status: CycleStatus = "included";
    if (!row.plotted || rna == null || (mode === "paired" && atac == null)) status = "held";
    else if (minN > 0 && (row.highN == null || row.lowN == null || Math.min(row.highN,row.lowN) < minN)) status = "support";
    const entry = {row, status, rna, atac};
    entries.push(entry);
    if (!groups.has(row.studySlug)) groups.set(row.studySlug, []);
    groups.get(row.studySlug)!.push(entry);
  }
  const included = entries.filter(entry => entry.status === "included");
  const studies = Array.from(groups, ([slug, members]) => {
    const eligible = members.filter(m => m.status === "included");
    const rna = eligible.map(m => m.rna!);
    const atac = eligible.flatMap(m => m.atac == null ? [] : [m.atac]);
    return {slug, total:members.length, n:eligible.length, rna:median(rna), atac:median(atac),
      above:rna.filter(v => v > cutoff).length,
      positive:rna.filter(v => v > 0).length, negative:rna.filter(v => v < 0).length, zero:rna.filter(v => v === 0).length,
      same:eligible.filter(m => m.atac != null && m.rna! * m.atac > 0).length,
      opposite:eligible.filter(m => m.atac != null && m.rna! * m.atac < 0).length,
      neutral:eligible.filter(m => m.atac != null && (m.rna === 0 || m.atac === 0)).length};
  });
  return {entries, included, studies, held:entries.filter(e => e.status === "held").length,
    support:entries.filter(e => e.status === "support").length,
    above:studies.reduce((n,s) => n+s.above,0)};
}
