import http from 'node:http';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { createHash } from 'node:crypto';
import { readFile, readdir } from 'node:fs/promises';
import { brotliCompressSync, constants, gzipSync } from 'node:zlib';
import mysql from 'mysql2/promise';
import { figureReader } from './figures.mjs';
import { localizeStudy } from './catalog-english.mjs';
import { atlasReader } from './atlas.mjs';
import { analysisReader } from './analysis-tools.mjs';
import { evidenceReader, parseSearchParams } from './search.mjs';
import { listSupplementarySources, loadSupplementarySearch, readSupplementarySource } from './supplementary-search.mjs';

const dist = fileURLToPath(new URL('../web/dist/', import.meta.url));
const configPath = path.join(process.env.LOCALAPPDATA, 'LumenAtlas', 'mysql', 'reader.json');
const connection = JSON.parse((await readFile(configPath, 'utf8')).replace(/^\uFEFF/, ''));
if (connection.host !== '127.0.0.1' || Number(connection.port) !== 3317 ||
    connection.database !== 'lumen_atlas' || connection.user !== 'lumen_reader' || !connection.password) {
  throw new Error('Invalid Lumen Atlas reader configuration');
}
const pool = mysql.createPool({
  host: connection.host, port: 3317, database: 'lumen_atlas', user: connection.user,
  password: connection.password, charset: 'utf8mb4', dateStrings: true,
  connectionLimit: 8, queueLimit: 32, connectTimeout: 3000, enableKeepAlive: true
});
const releaseId = 'r1-table1-20261124-s6';
const studySelect = `
  SELECT s.slug, s.study_code AS name, s.title_zh AS title, s.title_en AS titleEn,
         s.cancer_code AS cancerCode, s.cancer_label AS cancer, s.model_code AS modelCode,
         s.model_label AS model, s.platform_label AS platform, s.registered_donors AS donors,
         s.registered_units AS units, s.scope_summary AS scope, s.comparison_summary AS comparison,
         s.context_note AS context, s.eligibility_code AS eligibility, s.source_url AS sourceUrl,
         s.source_name AS sourceName, s.source_line AS sourceLine, s.paper_order AS paperOrder,
         r.label AS releaseLabel, r.manuscript_ref AS manuscriptRef, r.checked_on AS checkedOn
    FROM catalog_study s JOIN catalog_release r ON r.release_id = s.release_id
   WHERE s.release_id = ? AND r.publication_status = 'local_preview'`;
const orderedQuery = studySelect + ' ORDER BY s.paper_order';
const detailQuery = studySelect + ' AND s.slug = ?';

async function getCatalog(slug) {
  const [rows] = await pool.execute(slug ? detailQuery : orderedQuery, slug ? [releaseId, slug] : [releaseId]);
  if (!rows.length) return null;
  const {checkedOn} = rows[0];
  const studies = rows.map(({releaseLabel, checkedOn, manuscriptRef, ...study}) => ({
    ...localizeStudy(study), order:study.paperOrder,
    accession:/^GSE\d+$/.test(study.name) ? study.name : null,
    reference:'Study catalogue · '+study.name
  }));
  const meta = {release:'R1 Table 1 · 2026-11-24 S6', releaseId, checkedOn, language:'en',
    manuscriptRef:'R1–R4 Results working manuscript · R3-S6 · Table 1', publicationStatus:'local_preview'};
  return slug ? {...meta, study:studies[0]} : {...meta, studies};
}

function resource(body, type, compress = false) {
  const raw = Buffer.isBuffer(body) ? body : Buffer.from(body);
  const item = {raw, type, etag:'W/"'+createHash('sha256').update(raw).digest('base64url').slice(0,24)+'"'};
  if (compress && raw.length >= 1024) {
    item.br = brotliCompressSync(raw, {params:{[constants.BROTLI_PARAM_QUALITY]:4}});
    item.gzip = gzipSync(raw, {level:5});
  }
  return item;
}
const mime = {'.html':'text/html; charset=utf-8','.js':'text/javascript; charset=utf-8',
  '.css':'text/css; charset=utf-8','.json':'application/json; charset=utf-8','.svg':'image/svg+xml',
  '.webp':'image/webp','.png':'image/png','.ico':'image/x-icon','.woff2':'font/woff2',
  '.jpg':'image/jpeg','.jpeg':'image/jpeg','.avif':'image/avif','.txt':'text/plain; charset=utf-8'};
const staticFiles = new Map();
async function loadBuild(folder) {
  for (const entry of await readdir(folder, {withFileTypes:true})) {
    const fullPath = path.join(folder,entry.name);
    if (entry.isDirectory()) { await loadBuild(fullPath); continue; }
    const type = mime[path.extname(fullPath)];
    if (!type || !entry.isFile()) continue;
    const urlKey = '/'+path.relative(dist,fullPath).split(path.sep).join('/');
    staticFiles.set(urlKey, resource(await readFile(fullPath), type, /text\/|svg|json/.test(type)));
  }
}
await loadBuild(dist);
if (!staticFiles.has('/index.html')) throw new Error('Missing web build');
const [[identity]]=await pool.query('SELECT DATABASE() AS db, @@port AS port, @@datadir AS dataDir');
const expectedDataDir = path.join(path.dirname(configPath),'data');
if (identity.db!=='lumen_atlas' || Number(identity.port)!==3317 ||
    path.resolve(identity.dataDir).toLowerCase()!==path.resolve(expectedDataDir).toLowerCase() || !(await getCatalog())) {
  throw new Error('Independent catalog is not ready');
}

// Cache compressed JSON representations only after re-reading the live release.
let latestCatalog;
function catalogResource(payload, isList) {
  const json=JSON.stringify(payload);
  if (isList && latestCatalog?.json===json) return latestCatalog.item;
  const item=resource(json,'application/json; charset=utf-8',true);
  if (isList) latestCatalog={json,item};
  return item;
}
function sendError(res, status, error, head=false) {
  res.writeHead(status,{'Content-Type':'application/json; charset=utf-8','Cache-Control':'no-store'});
  res.end(head?undefined:JSON.stringify({error}));
}
function send(req,res,item,cache) {
  res.setHeader('Content-Type',item.type);
  res.setHeader('ETag',item.etag);
  res.setHeader('Cache-Control',cache);
  res.setHeader('Vary','Accept-Encoding');
  if ((req.headers['if-none-match'] || '').split(/,\s*/).includes(item.etag)) {
    res.writeHead(304);res.end();return;
  }
  const allowed=(req.headers['accept-encoding'] || '').split(',').map(s=>s.trim().split(/\s*;\s*q=/i));
  const accepts=name=>allowed.some(([codec,q])=>codec===name && (q==null || Number(q)>0));
  const encoding=item.br && accepts('br') ? 'br' : item.gzip && accepts('gzip') ? 'gzip' : null;
  const body=encoding ? item[encoding] : item.raw;
  if (encoding) res.setHeader('Content-Encoding',encoding);
  res.setHeader('Content-Length',body.length);
  res.writeHead(200);
  res.end(req.method==='HEAD' ? undefined : body);
}
const figures=figureReader(pool,releaseId,resource);
const searchEvidence=evidenceReader(pool,releaseId,getCatalog,loadSupplementarySearch);
const readAtlas=atlasReader(pool,releaseId,getCatalog,searchEvidence);
// Only the two analysis tools depend on this separately versioned local snapshot.
// Keep the existing catalogue operational if an optional snapshot has to be restored.
let analysis;
function getAnalysis() {
  if (!analysis) {
    analysis = analysisReader(releaseId,resource).catch(err=>{analysis=null;throw err;});
  }
  return analysis;
}
const server=http.createServer(async (req,res)=>{
  res.setHeader('X-Content-Type-Options','nosniff');
  res.setHeader('Referrer-Policy','strict-origin-when-cross-origin');
  const head=req.method==='HEAD';
  if (req.method!=='GET' && !head) {
    res.setHeader('Allow','GET, HEAD');
    return sendError(res,405,'Method not allowed',head);
  }
  let url,pathname;
  try {
    url=new URL(req.url,'http://127.0.0.1');
    pathname=decodeURIComponent(url.pathname);
  }
  catch {return sendError(res,400,'Invalid URL',head);}
  try {
    const toolPath=pathname.match(/^\/api\/tools\/(pathways|paired-response)$/);
    const toolSource=pathname.match(/^\/api\/tools\/sources\/([a-z0-9-]{1,80})$/);
    if (toolPath || toolSource) {
      if (url.search) return sendError(res,400,'This snapshot accepts no query parameters',head);
      const reader=await getAnalysis();
      if (toolPath) return send(req,res,reader.payload(toolPath[1]),'private, no-cache');
      const source=await reader.source(toolSource[1]);
      if (!source) return sendError(res,404,'Analysis source unavailable',head);
      res.setHeader('Content-Disposition','attachment; filename="'+source.filename+'"');
      return send(req,res,source.item,'private, no-cache');
    }
    if (pathname==='/api/health') {
      const [rows]=await pool.execute('SELECT 1 FROM catalog_study WHERE release_id=? LIMIT 1',[releaseId]);
      if (!rows.length) throw new Error('Catalog unavailable');
      return send(req,res,resource(JSON.stringify({service:'lumen-atlas',ready:true,releaseId}),'application/json; charset=utf-8'),'no-store');
    }
    const detail=pathname.match(/^\/api\/catalog\/([a-zA-Z0-9_-]+)$/);
    if (pathname==='/api/catalog' || detail) {
      const start=performance.now();
      const payload=await getCatalog(detail?.[1]);
      res.setHeader('Server-Timing','db;dur='+(performance.now()-start).toFixed(2));
      if (!payload) return sendError(res,detail?404:503,detail?'Study not found':'Catalog unavailable',head);
      return send(req,res,catalogResource(payload,!detail),'no-cache');
    }
    if (pathname==='/api/search' || pathname==='/api/search.csv') {
      const params=parseSearchParams(url.searchParams);
      if (!params) return sendError(res,400,'Invalid search parameters',head);
      const start=performance.now();
      const csv=pathname.endsWith('.csv');
      const result=await searchEvidence(params,csv);
      res.setHeader('Server-Timing','search;dur='+(performance.now()-start).toFixed(2));
      if (csv) {
        res.setHeader('Content-Disposition','attachment; filename="pharmstate-search.csv"');
        return send(req,res,resource(result,'text/csv; charset=utf-8',true),'private, no-cache');
      }
      return send(req,res,resource(JSON.stringify(result),'application/json; charset=utf-8',true),'private, no-cache');
    }
    const signaturePath=pathname.match(/^\/api\/signatures\/([\w-]{1,64})$/);
    if (pathname==='/api/atlas' || signaturePath) {
      const data=await readAtlas(signaturePath?.[1]);
      if (!data) return sendError(res,404,'Signature not found',head);
      return send(req,res,resource(JSON.stringify(data),'application/json; charset=utf-8',true),'private, no-cache');
    }
    if (pathname==='/api/evidence-sources') {
      const sources=await listSupplementarySources(pool,releaseId);
      return send(req,res,resource(JSON.stringify(sources),'application/json; charset=utf-8'),'private, no-cache');
    }
    if (pathname==='/api/evidence-sources/signature-definitions.json') {
      const file=await readSupplementarySource(pool,releaseId,'signature-definitions',resource);
      if (!file) return sendError(res,404,'Signature definitions unavailable',head);
      res.setHeader('Content-Disposition','attachment; filename="signatures.json"');
      return send(req,res,file,'private, no-cache');
    }
    const evidenceSource=pathname.match(/^\/api\/evidence-sources\/([a-z0-9-]{1,64})\.csv$/);
    if (evidenceSource) {
      const key=evidenceSource[1];
      if (key==='signature-definitions') return sendError(res,404,'Evidence source unavailable',head);
      const file=await readSupplementarySource(pool,releaseId,key,resource);
      if (!file) return sendError(res,404,'Evidence source unavailable',head);
      res.setHeader('Content-Disposition','attachment; filename="'+key+'.csv"');
      return send(req,res,file,'private, no-cache');
    }
    const figureRoute=pathname.match(/^\/api\/figures(?:\/(1A|1B|1C|2)(\/(?:source|english)\.csv)?)?$/);
    const datasetRoute=pathname.match(/^\/api\/datasets(?:\/([a-z0-9-]+)(\/(?:source|english)\.csv)?)?$/);
    if (figureRoute || datasetRoute) {
      const [,id,download]=datasetRoute || figureRoute;
      const panel=datasetRoute && id ? figures.panelFor(id) : id;
      if (id && !panel) return sendError(res,404,'Dataset unavailable',head);
      const study=url.searchParams.get('study');
      if (study!==null && (!panel || download || !/^[a-z0-9_-]{1,64}$/.test(study) || url.searchParams.getAll('study').length!==1)) {
        return sendError(res,400,'Invalid study filter',head);
      }
      const started=performance.now();
      const figure=await figures.read(panel,study,download,Boolean(datasetRoute));
      if (!figure) return sendError(res,404,'Figure panel unavailable',head);
      res.setHeader('Server-Timing','figure;dur='+(performance.now()-started).toFixed(2));
      if (download) {
        const filename=download==='/english.csv' ? (datasetRoute ? id : 'figure-'+panel)+'-english.csv' : datasetRoute ? id+'.csv' : figures.filename(panel);
        res.setHeader('Content-Disposition','attachment; filename="'+filename+'"');
      }
      return send(req,res,figure,'private, no-cache');
    }
    if (pathname==='/sitemap.xml') {
      const atlas=await readAtlas();
      const pages=['/','/browse','/search','/statistics','/download','/methods','/api-docs','/help',
        '/tools','/tools/cycle-rna','/tools/matched-sets','/tools/joint-low','/tools/pathways','/tools/paired-response','/tools/signature-overlap', ...atlas.studies.map(s=>'/studies/'+encodeURIComponent(s.slug)),
        ...atlas.drugs.map(d=>'/drugs/'+encodeURIComponent(d.id)), ...atlas.signatures.map(s=>'/signatures/'+encodeURIComponent(s.id)),
        ...atlas.donors.map(d=>'/studies/'+encodeURIComponent(d.study)+'/donors/'+encodeURIComponent(d.id))];
      const entries=pages.map(p=>'<url><loc>http://127.0.0.1:4177'+p+'</loc><lastmod>'+atlas.checkedOn+'</lastmod></url>');
      const xml='<?xml version="1.0" encoding="UTF-8"?><urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">'+entries.join('')+'</urlset>';
      return send(req,res,resource(xml,'application/xml; charset=utf-8',true),'no-cache');
    }
    const item=staticFiles.get(pathname);
    if (item) {
      const immutable=/^\/assets\/.+-[\w-]{8,}\.[\w]+$/.test(pathname);
      return send(req,res,item,immutable?'public, max-age=31536000, immutable':'no-cache');
    }
    if (pathname==='/' || /^\/(home|browse|statistics|search|download|help|about|methods|api-docs|tools)\/?$/.test(pathname) ||
        /^\/tools\/(?:cycle-rna|matched-sets|joint-low|pathways|paired-response|signature-overlap)\/?$/.test(pathname) ||
        /^\/(studies|drugs|signatures)(?:\/[\w-]+)?\/?$/.test(pathname) || /^\/studies\/[\w-]+\/donors\/[\w.-]+\/?$/.test(pathname) ||
        /^\/(?:search|figures)\/(irinotecan|oxaliplatin)\/?$/.test(pathname)) {
      return send(req,res,staticFiles.get('/index.html'),'no-cache');
    }
    return sendError(res,404,'Not found',head);
  } catch (err) {
    console.error('Request failed:',err.code || err.name);
    return sendError(res,503,'Catalog temporarily unavailable',head);
  }
});
server.on('error',err=>{console.error('HTTP listener failed:',err.code);process.exit(1);});
server.listen(4177,'127.0.0.1',()=>console.log('Lumen Atlas preview http://127.0.0.1:4177/'));
function stop(){ server.close(()=>pool.end()); }
process.once('SIGINT',stop);
process.once('SIGTERM',stop);

