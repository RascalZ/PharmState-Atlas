import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';

const manifest=JSON.parse(await readFile(new URL('../figures/datasets.json',import.meta.url),'utf8'));
const englishFiles=JSON.parse(await readFile(new URL('../figures/english/manifest.json',import.meta.url),'utf8'));
const datasets=new Map(Object.entries(manifest));
const panelsByKey=new Map([...datasets].map(([panel,{key}])=>[key,panel]));

// Return release and membership even for a study-only slice. The study menu
// must remain usable after the user narrows a panel to a single study.
const inventorySQL = `
  SELECT src.panel,src.source_path AS path,src.sha256,src.row_count AS rowCount,
         membership.study_slug AS studySlug
  FROM figure_source src
  JOIN catalog_release rel ON rel.release_id=src.release_id
  JOIN (
    SELECT DISTINCT release_id,panel,study_slug FROM figure_record WHERE release_id=?
  ) membership ON membership.release_id=src.release_id AND membership.panel=src.panel
  JOIN catalog_study s ON s.release_id=membership.release_id AND s.slug=membership.study_slug
  WHERE src.release_id=? AND rel.publication_status='local_preview'
  ORDER BY src.panel,s.paper_order`;
const recordsSQL = `SELECT study_slug AS studySlug,source_row AS sourceRow,payload
                    FROM figure_record WHERE release_id=? AND panel=?`;

export function figureReader(pool, releaseId, resource) {
  const representations = new Map();

  async function inventory() {
    const [rows]=await pool.execute(inventorySQL,[releaseId,releaseId]);
    const panels=new Map();
    for (const {panel,path,sha256,rowCount,studySlug} of rows) {
      if (!datasets.has(panel)) continue;
      const english=englishFiles[panel];
      if (!english || english.originalSha256!==sha256 || english.rows!==rowCount ||
          english.filename!==datasets.get(panel).original) throw new Error('Mismatched English figure source');
      if (!panels.has(panel)) panels.set(panel,{id:panel,studies:[],source:{panel,path,sha256,rowCount,
        englishSha256:english.englishSha256,englishUrl:'/api/figures/'+panel+'/english.csv',originalUrl:'/api/figures/'+panel+'/source.csv'}});
      panels.get(panel).studies.push(studySlug);
    }
    if (panels.size!==datasets.size) throw new Error('Incomplete figure release');
    return panels;
  }

  async function read(panel, study, csv, semanticIndex=false) {
    const panels=await inventory();
    if (!panel) {
      const index=semanticIndex ?
        {releaseId,datasets:Array.from(panels.values(),p=>{
          const {key,label}=datasets.get(p.id);
          return {key,label,studies:p.studies,rowCount:p.source.rowCount};
        })} :
        {releaseId,panels:Array.from(panels.values(),p=>({id:p.id,studies:p.studies,rowCount:p.source.rowCount}))};
      return resource(JSON.stringify(index),'application/json; charset=utf-8');
    }
    const meta=panels.get(panel);
    if (!meta) return null;
    const {source,studies}=meta;
    const cacheKey=[panel,csv || 'json',study??''].join(':');
    const cached=representations.get(cacheKey);
    if (cached && cached.digest===source.sha256) return cached.item;

    let item;
    if (csv) {
      const english = csv==='/english.csv';
      const directory = english ? 'english' : 'sources';
      const bytes=await readFile(new URL('../figures/'+directory+'/'+datasets.get(panel).original,import.meta.url));
      if (createHash('sha256').update(bytes).digest('hex')!==(english ? source.englishSha256 : source.sha256)) {
        throw new Error('Frozen source checksum mismatch');
      }
      item=resource(bytes,'text/csv; charset=utf-8',true);
    } else {
      let records=[];
      if (!study || studies.includes(study)) {
        const sql=recordsSQL+(study?' AND study_slug=?':'')+' ORDER BY source_row';
        const args=study?[releaseId,panel,study]:[releaseId,panel];
        [records]=await pool.execute(sql,args);
        if (!study && records.length!==source.rowCount) throw new Error('Incomplete figure records');
      }
      const rows=records.map(({studySlug,sourceRow,payload})=>({
        ...(typeof payload==='string'?JSON.parse(payload):payload),studySlug,sourceRow
      }));
      item=resource(JSON.stringify({releaseId,panel,studies,source,rows}),'application/json; charset=utf-8',true);
    }
    // Only the finite set of indexed study slices can occupy cache entries.
    if (!study || studies.includes(study)) representations.set(cacheKey,{digest:source.sha256,item});
    return item;
  }
  return {read,panelFor:key=>panelsByKey.get(key),filename:panel=>datasets.get(panel)?.original};
}

