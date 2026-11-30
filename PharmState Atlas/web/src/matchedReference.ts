import {type FigureRow} from "./FigureData";

type NumericRow = FigureRow & {value:number};
export type ReferenceScope = "all" | "outside" | "reaches" | "failed";
export interface StudyReference {
  slug:string;
  observed:NumericRow | undefined;
  controls:NumericRow[];
  rejected:FigureRow[];
  median:number | null;
  lower:number | null;
  upper:number | null;
  above:number;
  tied:number;
}

function isMeasured(row:FigureRow): row is NumericRow {
  return row.plotted && row.matchPass === true && typeof row.value === "number" && Number.isFinite(row.value);
}

function quantile(sorted:number[], probability:number) {
  if (!sorted.length) return null;
  const index = (sorted.length - 1) * probability;
  const i = Math.floor(index);
  return sorted[i] + (sorted[Math.ceil(index)] - sorted[i]) * (index - i);
}

export function compareMatchedSets(rows:FigureRow[], study:string, coverage:number):StudyReference[] {
  const groups = new Map<string,FigureRow[]>();
  for (const row of rows) {
    if (study && row.studySlug !== study) continue;
    const group = groups.get(row.studySlug);
    if (group) group.push(row);
    else groups.set(row.studySlug,[row]);
  }
  const tail = (100 - coverage) / 200;
  return Array.from(groups, ([slug,records]) => {
    const observed = records.find((r): r is NumericRow => r.kind === "real" && isMeasured(r));
    const candidates = records.filter(r => r.kind === "control");
    const controls = candidates.filter(isMeasured).sort((a,b) => a.value - b.value || a.sourceRow - b.sourceRow);
    const values = controls.map(r => r.value);
    return {slug, observed, controls, rejected:candidates.filter(r => !isMeasured(r)),
      median:quantile(values,.5), lower:quantile(values,tail), upper:quantile(values,1-tail),
      above:observed ? values.filter(v => v > observed.value).length : 0,
      tied:observed ? values.filter(v => v === observed.value).length : 0
    };
  });
}

export interface ComparedSet {row:FigureRow; group:StudyReference; distance:number | null; position:string}

export function referenceRecords(groups:StudyReference[], scope:ReferenceScope) {
  const results:ComparedSet[] = [];
  for (const group of groups) {
    const {observed, lower, upper} = group;
    const ordered = [...(observed ? [observed] : []), ...group.controls.slice().reverse(), ...group.rejected];
    for (const row of ordered) {
      const valid = isMeasured(row);
      const position = !valid || lower === null || upper === null ? "—"
        : row.value < lower ? "Below interval" : row.value > upper ? "Above interval" : "Within interval";
      if (scope === "failed" && valid) continue;
      if (scope === "outside" && (row.kind !== "control" || position === "Within interval" || position === "—")) continue;
      if (scope === "reaches" && (row.kind !== "control" || !valid || !observed || row.value < observed.value)) continue;
      results.push({row, group, position, distance:valid && observed ? row.value - observed.value : null});
    }
  }
  return results;
}
