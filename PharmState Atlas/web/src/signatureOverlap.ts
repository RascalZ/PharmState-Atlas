import {useEffect, useState} from "react";
import {siteUrl} from "./siteUrl";
import {useAtlas, type AtlasData, type AtlasSignature} from "./atlasData";

export const SIGNATURE_SOURCE_URL = siteUrl("/api/evidence-sources/signature-definitions.json");
export type MemberDirection = "up" | "down" | "both";
type SharedRelation = "same" | "opposite" | "ambiguous";
export type MemberRelation = SharedRelation | "left-only" | "right-only";

export interface OverlapSignature extends AtlasSignature {
  library:string;
  originalId:string;
  sourceIndex:number; // Zero-based index in the frozen JSON array.
  members:ReadonlyMap<string,MemberDirection>;
  linkedStudies:{slug:string; name:string; records:number}[];
}
export interface OverlapLibrary {releaseId:string; signatures:OverlapSignature[]}
export interface SignatureComparison {
  shared:number; union:number; jaccard:number | null;
  same:number; opposite:number; ambiguous:number; leftOnly:number; rightOnly:number;
}
export interface OverlapMember {
  symbol:string;
  left:MemberDirection | null;
  right:MemberDirection | null;
  relation:MemberRelation;
}

function sharedRelation(left:MemberDirection, right:MemberDirection):SharedRelation {
  if (left === "both" || right === "both") return "ambiguous";
  return left === right ? "same" : "opposite";
}

type MemberSet = Pick<OverlapSignature,"members">;
export function compareSignatures(left:MemberSet, right:MemberSet):SignatureComparison {
  const counts = {same:0, opposite:0, ambiguous:0};
  for (const [symbol, a] of left.members) {
    const b = right.members.get(symbol);
    if (b !== undefined) counts[sharedRelation(a,b)]++;
  }
  const shared = counts.same + counts.opposite + counts.ambiguous;
  const union = left.members.size + right.members.size - shared;
  return {...counts, shared, union, jaccard:union === 0 ? null : shared / union,
    leftOnly:left.members.size - shared, rightOnly:right.members.size - shared};
}

export function signatureMembers(left:MemberSet, right:MemberSet):OverlapMember[] {
  const symbols = new Set([...left.members.keys(), ...right.members.keys()]);
  return [...symbols].sort().map(symbol => {
    const a = left.members.get(symbol) ?? null;
    const b = right.members.get(symbol) ?? null;
    const relation = a === null ? "right-only" : b === null ? "left-only" : sharedRelation(a,b);
    return {symbol, left:a, right:b, relation};
  });
}

function isText(value:unknown):value is string {
  return typeof value === "string" && value.length > 0 && value.trim() === value;
}
function isObject(value:unknown):value is Record<string,unknown> {
  return typeof value === "object" && value !== null && !Array.isArray(value);
}

export function readSignatureLibrary(payload:unknown, atlas:AtlasData):OverlapLibrary {
  if (!isText(atlas.releaseId) || !Array.isArray(atlas.studies) || !Array.isArray(atlas.signatures) ||
      !Array.isArray(payload) || payload.length !== atlas.signatures.length || payload.length !== atlas.totals.signatures) {
    throw new Error("Incomplete signature catalogue");
  }
  const byId = new Map(atlas.signatures.map(s => [s.id,s]));
  const definitions = new Map<string,OverlapSignature>();
  for (const [sourceIndex, entry] of payload.entries()) {
    if (!isObject(entry) || !isText(entry.signature_id) || !isText(entry.library) || !isText(entry.original_id)) {
      throw new Error("Invalid signature identity");
    }
    const meta = byId.get(entry.signature_id);
    if (!meta || definitions.has(meta.id) || entry.study !== meta.source || entry.measured_drug !== meta.drug ||
        (entry.cid == null ? null : String(entry.cid)) !== meta.cid) {
      throw new Error("Signature identity differs from catalogue");
    }
    const members = new Map<string,MemberDirection>();
    for (const direction of ["up","down"] as const) {
      const list = entry[direction];
      if (!Array.isArray(list) || list.length !== meta[direction] || !list.every(isText)) {
        throw new Error("Incomplete signature membership");
      }
      for (const symbol of list) {
        const previous = members.get(symbol);
        members.set(symbol, previous === undefined || previous === direction ? direction : "both");
      }
    }
    if (members.size !== meta.genes) throw new Error("Unique signature member count differs from catalogue");
    const linkedStudies = atlas.studies.flatMap(study => {
      const records = study.signatures[meta.id];
      return records > 0 ? [{slug:study.slug, name:study.name, records}] : [];
    });
    if (linkedStudies.length !== meta.studies || linkedStudies.reduce((total,s) => total + s.records, 0) !== meta.records) {
      throw new Error("Signature evidence counts differ from catalogue");
    }
    definitions.set(meta.id, {...meta, library:entry.library, originalId:entry.original_id, sourceIndex, members, linkedStudies});
  }
  return {releaseId:atlas.releaseId, signatures:atlas.signatures.map(s => definitions.get(s.id)!)};
}

const cache = new WeakMap<AtlasData,Promise<OverlapLibrary>>();
function loadLibrary(atlas:AtlasData):Promise<OverlapLibrary> {
  const pending = cache.get(atlas);
  if (pending) return pending;
  const request = fetch(SIGNATURE_SOURCE_URL).then(async response => {
    if (!response.ok) throw new Error("Signature definitions unavailable");
    return readSignatureLibrary(await response.json(),atlas);
  }).catch(error => {
    cache.delete(atlas);
    throw error;
  });
  cache.set(atlas,request);
  return request;
}

export function useSignatureOverlap() {
  const {data:atlas,error:atlasError,retry:retryAtlas} = useAtlas();
  const [attempt,setAttempt] = useState(0);
  const [result,setResult] = useState<{atlas:AtlasData; attempt:number; data?:OverlapLibrary; error?:boolean}>();
  useEffect(() => {
    if (!atlas) return;
    let active = true;
    loadLibrary(atlas).then(data => {
      if (active) setResult({atlas,attempt,data});
    }).catch(() => {
      if (active) setResult({atlas,attempt,error:true});
    });
    return () => { active = false; };
  }, [atlas,attempt]);
  const current = result?.attempt === attempt && result.atlas === atlas ? result : undefined;
  return {data:current?.data, error:atlasError || Boolean(current?.error),
    retry:() => atlas ? setAttempt(n => n+1) : retryAtlas()};
}
