import path from 'node:path';

const filters = ['drug', 'signature', 'source', 'state', 'study', 'tissue', 'disease', 'model', 'donor', 'method', 'type', 'status'];
const sortFields = new Map(Object.entries({type:'typeLabel', drug:'drugLabel', study:'studyName', subject:'subject', status:'statusLabel', sourceRow:'sourceRow'}));
const collator = new Intl.Collator('en', {numeric:true, sensitivity:'base'});
const allowedParams = new Set([...filters, 'q', 'gene', 'page', 'pageSize', 'sort', 'order']);
const statuses = {
  evaluable: 'Evaluable',
  conditional: 'Observed values available; conditional model on hold',
  unmatched: 'Matching criteria unmet',
  held: 'On hold'
};

// The release is immutable. Read a bounded catalogue once per server process,
// and leave the original payloads and gene lists out of paginated responses.
const figureRecords = `
  SELECT r.panel, r.source_row AS sourceRow, r.study_slug AS studySlug, r.payload,
         src.source_path AS sourceFile, src.row_count AS rowCount
  FROM figure_record r
  JOIN figure_source src ON src.release_id=r.release_id AND src.panel=r.panel
  JOIN catalog_release rel ON rel.release_id=r.release_id
  WHERE r.release_id=? AND rel.publication_status='local_preview'
  ORDER BY r.panel,r.source_row`;

const norm = s => String(s ?? '').normalize('NFKC').trim().toLowerCase().replace(/[‐‑–—]/gu, '-');
const fmt = n => n == null ? '—' : Number(n.toPrecision(6)).toString();
const unique = values => [...new Set(values.filter(v => v != null && v !== ''))];
const cycleToolTerms = ['周期RNA差值', 'cycle-rna'];
// Retain existing Chinese search links while using English in responses and exports.
const previousMethods = new Map([
  ['UCell 与 Beyondcell 共同分组', 'Concordant UCell and Beyondcell groups'],
  ['匹配基因表参照', 'Matched gene-set reference'],
  ['72 小时单药测定', '72-hour single-agent assay'],
  ['6 天细胞活力测定', 'Six-day viability assay']
]);

function figureEvidence(record) {
  const {panel, sourceRow, studySlug} = record;
  const row = typeof record.payload === 'string' ? JSON.parse(record.payload) : record.payload;
  const oxa = panel === '2';
  const drug = oxa ? 'oxaliplatin' : 'irinotecan';
  const drugLabel = oxa ? 'Oxaliplatin' : 'Irinotecan';
  const signature = oxa ? 'sig-21426' : 'sig-20898';
  const sourceBank = oxa ? 'CTRP' : 'GDSC';
  const states = oxa ? [['joint-low','Jointly low mesenchymal-like, hypoxia and apoptosis programs']] : [['cycle','Cell-cycle RNA']];
  if (panel === '1C') states.push(['e2f-accessibility','E2F-like motif accessibility']);
  const units = row.measurement === 'nucleus' ? 'nuclei' : 'cells';
  const countText = 'High / low groups (' + units + '): ' + fmt(row.highN) + ' / ' + fmt(row.lowN);
  let type, typeLabel, method, result, denominator = countText, subject = row.donor, keys;
  const details = [];
  const measures = [];
  switch (panel) {
    case '1A':
      type = 'cycle-rna'; typeLabel = 'Donor-level cell-cycle RNA difference'; method = 'Concordant UCell and Beyondcell groups';
      result = row.value == null ? '—' : fmt(row.value) + ' mean log1p(CP10k)';
      measures.push({name:'Donor-level cell-cycle RNA difference',value:row.value,unit:'mean log1p(CP10k)'});
      details.push({label:'Eligible / registered culture units', value:`${row.fitUnits} / ${row.registeredUnits}`});
      keys = [...cycleToolTerms, 'cell cycle', '细胞周期', 'RNA', '164 genes', '164 基因'];
      break;
    case '1B': {
      const real = row.kind === 'real';
      type = real ? 'signature-reference' : 'matched-control';
      typeLabel = real ? 'Observed signature reference' : 'Matched gene-set control';
      method = 'Matched gene-set reference';
      subject = real ? 'Observed signature (study summary)' : 'Matched set ' + row.setId;
      result = row.value == null ? '—' : fmt(row.value) + ' mean log1p(CP10k)';
      measures.push({name:'Donor-weighted cell-cycle RNA difference',value:row.value,unit:'mean log1p(CP10k)'});
      denominator = fmt(row.donorN) + ' donors · ' + fmt(row.unitN) + ' culture units';
      details.push({label:'High / low groups (' + units + ')', value:fmt(row.highN) + ' / ' + fmt(row.lowN)});
      if (!real) details.push({label:'Paired observed signature, high / low groups (' + units + ')',value:fmt(row.realHighN) + ' / ' + fmt(row.realLowN)});
      if (row.donors?.length) details.push({label:'Equally weighted donors', value:row.donors.join(', ')});
      keys = ['cycle RNA', 'cell cycle', '细胞周期', '周期 RNA', '供者等权均值', 'gene set', 'matching',
        '匹配基因集比较', '匹配基因集参照', '匹配基因集对照', 'matched gene sets', 'matched-sets',
        ...(real ? [] : ['对照基因集']), row.setId];
      break;
    }
    case '1C':
      type = 'rna-atac'; typeLabel = 'Same-nucleus RNA and motif accessibility'; method = 'Concordant UCell and Beyondcell groups';
      result = 'RNA ' + fmt(row.rna) + ' mean log1p(CP10k) · ATAC ' + fmt(row.atac) + ' chromVAR Z';
      measures.push({name:'Same-nucleus cell-cycle RNA difference',value:row.rna,unit:'mean log1p(CP10k)'},
        {name:'Same-nucleus E2F-like motif accessibility difference',value:row.atac,unit:'chromVAR Z'});
      keys = [...cycleToolTerms, 'ATAC', '同核RNA与染色质开放', '同核RNA与ATAC', 'cell cycle', '周期 RNA',
        '染色质开放', 'chromatin accessibility', 'paired-rna-atac', 'E2F1', 'MA0024.3', 'chromVAR'];
      break;
    case '2':
      type = 'joint-low'; typeLabel = 'Fraction jointly low across three programs'; method = row.method;
      result = row.highPct == null || row.lowPct == null ? '—' : 'High ' + fmt(row.highPct) + '% / Low ' + fmt(row.lowPct) + '%';
      measures.push({name:'Joint-low fraction in high group',value:row.highPct,unit:'%'}, {name:'Joint-low fraction in low group',value:row.lowPct,unit:'%'},
        {name:'Joint-low fraction, high minus low',value:row.differencePP,unit:'percentage points'});
      if (row.plotted) {
        denominator = 'High ' + row.highEvents + '/' + row.highN + ' · Low ' + row.lowEvents + '/' + row.lowN + ' (events / total)';
        details.push({label:'High minus low',value:fmt(row.differencePP) + ' percentage points'});
      } else {
        denominator = 'Candidate high / low groups (' + units + '): ' + fmt(row.candidateHighN) + ' / ' + fmt(row.candidateLowN);
      }
      keys = ['三程序共低比较', '三程序共低事件与分母', 'joint-low', 'joint low', '间质样', '缺氧', '凋亡',
        'mesenchymal', 'hypoxia', 'apoptosis', '共同偏低'];
      break;
    default:
      throw new Error('Unsupported figure panel: ' + panel);
  }

  let status = 'evaluable';
  if (!row.plotted) status = panel === '1B' ? 'unmatched' : 'held';
  else if (row.modelStatus === 'HOLD_conditional') status = 'conditional';
  const params = new URLSearchParams({panel, study:studySlug, point:String(sourceRow)});
  if (oxa) params.set('method', row.method);
  if (!row.plotted) params.set('view', 'table');
  details.push({label:type === 'matched-control' ? 'Observed reference signature' : 'Drug signature',value:sourceBank + ' · ' + signature});
  return {
    id:'figure-' + panel + '-' + sourceRow, drug, drugLabel, signature, studySlug,
    type, typeLabel, method, subject, donor:row.donor, status, statusLabel:statuses[status],
    result, denominator, details, measures, signatureSource:sourceBank, states,
    keywords:[...(oxa ? ['奥沙利铂'] : ['CPT-11','伊立替康']), ...keys, ...(panel === '1B' ? [] : row.unitIds ?? [])],
    pointUrl:'/search/' + drug + '?' + params, sourceFile:path.basename(record.sourceFile),
    sourceRow, sourceUrl:'/api/figures/' + panel + '/english.csv', originalSourceUrl:'/api/figures/' + panel + '/source.csv'
  };
}

function indexEvidence(record, studies) {
  const study = studies.get(record.studySlug);
  if (!study) throw new Error('Evidence study outside release: ' + record.studySlug);
  const {keywords = [], methods, states = [], geneUp = [], geneDown = [], ...item} = record;
  Object.assign(item, {studyName:study.name, tissue:study.tissue, disease:study.cancer, model:study.model});
  const methodValues = unique(methods ?? [item.method]);
  const fields = {
    drug: [[item.drug, item.drugLabel]],
    signature: item.signature ? [[item.signature, item.signature]] : [],
    source: item.signatureSource ? [[item.signatureSource, item.signatureSource]] : [],
    state: states,
    study: [[study.slug, study.name]],
    tissue: [[study.tissue.id, study.tissue.label]],
    disease: [[study.cancerCode, study.cancer]],
    model: [[study.modelCode, study.model]],
    donor: item.donor ? [[study.slug + '::' + item.donor, study.name + ' · ' + item.donor]] : [],
    method: methodValues.map(m => [m, m]),
    type: [[item.type, item.typeLabel]],
    status: [[item.status, item.statusLabel]]
  };
  const text = norm([
    item.drug, item.drugLabel, item.signature, item.signature?.replaceAll('-', ''), item.subject,
    item.typeLabel, item.method, item.donor, item.statusLabel, item.sourceFile,
    study.slug, study.name, study.cancerCode, study.cancer, study.tissue.label, study.modelCode, study.model,
    study.platform, study.title, study.titleEn, item.signatureSource, ...states.map(([,label]) => label), ...keywords,
    ...(item.details ?? []).map(d => d.label)
  ].filter(Boolean).join(' '));
  return {item, fields, text, up: new Set(geneUp.map(norm)), down: new Set(geneDown.map(norm))};
}

// Round-robin avoids burying uncommon evidence behind hundreds of control sets.
function interleave(records) {
  const byType = new Map();
  for (const row of records) {
    if (!byType.has(row.item.type)) byType.set(row.item.type, []);
    byType.get(row.item.type).push(row);
  }
  const rows = [];
  for (let i = 0; rows.length < records.length; i++) {
    for (const group of byType.values()) if (i < group.length) rows.push(group[i]);
  }
  return rows;
}

export function createEvidenceIndex(records, catalog) {
  const studies = new Map(catalog.studies.map(study => [study.slug, study]));
  const rows = interleave(records.map(record => indexEvidence(record, studies)));
  if (new Set(records.map(r => r.id)).size !== records.length) throw new Error('Duplicate evidence IDs');
  return {
    rows, tissues:new Map(catalog.studies.map(s => [s.tissue.id, s.tissue.label])),
    measureHeaders:unique(records.flatMap(record => (record.measures ?? []).map(measureHeader))),
    inventory:{
      records:records.length,
      studies:new Set(records.map(r => r.studySlug)).size,
      drugs:new Set(records.map(r => r.drug)).size
    }
  };
}

export function parseSearchParams(params) {
  if ([...params].some(([key, value]) => !allowedParams.has(key) || params.getAll(key).length !== 1 || value.length > 240)) return null;
  const page = params.get('page') ?? '1';
  const pageSize = params.get('pageSize') ?? '20';
  if (!/^\d{1,7}$/.test(page) || Number(page) < 1 || !/^\d{1,3}$/.test(pageSize) || Number(pageSize) < 1 || Number(pageSize) > 100) return null;
  const gene = norm(params.get('gene'));
  if (gene && !/^[a-z\d_.@-]{1,64}$/.test(gene)) return null;
  const selected = Object.fromEntries(filters.filter(f => params.get(f)?.trim()).map(f => [f, params.get(f).trim()]));
  if (previousMethods.has(selected.method)) selected.method = previousMethods.get(selected.method);
  const sort = params.get('sort'), order = params.get('order') ?? 'asc';
  if ((sort !== null && !sortFields.has(sort)) || (params.has('order') && !sort) || !['asc','desc'].includes(order)) return null;
  return {terms:norm(params.get('q')).split(/[\s,，、]+/u).filter(Boolean), gene, selected, page:Number(page), pageSize:Number(pageSize), sort, order};
}

export function queryEvidence(index, releaseId, {terms, gene, selected, page:requestedPage, pageSize, sort, order}, asCsv=false) {
  const counts = new Map(filters.map(f => [f,new Map()]));
  if (!terms.length && !gene && Object.keys(selected).every(key => key === 'tissue')) {
    // Catalogue-only sites remain reachable even when they have no indexed evidence.
    for (const [value, label] of index.tissues) counts.get('tissue').set(value, {value,label,count:0});
  }
  const matches = [];
  for (const row of index.rows) {
    if (!terms.every(term => row.text.includes(term) || row.up.has(term) || row.down.has(term))) continue;
    if (gene && !row.up.has(gene) && !row.down.has(gene)) continue;
    const misses = Object.keys(selected).filter(f => !row.fields[f].some(([v]) => v === selected[f]));
    if (misses.length > 1) continue;
    if (!misses.length) matches.push(row);
    // Each dropdown reflects the other filters and keeps alternatives selectable.
    for (const field of misses.length ? misses : filters) {
      const options = counts.get(field);
      for (const [value, label] of row.fields[field]) {
        const existing = options.get(value);
        if (existing) existing.count++;
        else options.set(value, {value,label,count:1});
      }
    }
  }
  if (sort) {
    const field = sortFields.get(sort);
    const direction = order === 'desc' ? -1 : 1;
    matches.sort((a,b) => direction * collator.compare(String(a.item[field] ?? ''), String(b.item[field] ?? '')) ||
      collator.compare(a.item.id, b.item.id));
  }
  const total = matches.length;
  const page = Math.min(requestedPage, Math.max(1, Math.ceil(total / pageSize)));
  const visible = asCsv ? matches : matches.slice((page-1)*pageSize, page*pageSize);
  const items = visible.map(row => {
    const symbol = gene || terms.find(term => row.up.has(term) || row.down.has(term));
    const up = row.up.has(symbol), down = row.down.has(symbol);
    if (!up && !down) return row.item;
    return {...row.item, matchedGene:{symbol:symbol.toUpperCase(),direction:up && down ? 'up/down' : up ? 'up' : 'down'}};
  });
  if (asCsv) return evidenceCsv(items, releaseId, index.measureHeaders);
  const facets = Object.fromEntries([...counts].map(([f, opts]) => [
    f, [...opts.values()].sort((a,b) => b.count - a.count || a.label.localeCompare(b.label, 'en'))
  ]));
  return {releaseId, total, page, pageSize, inventory:index.inventory, facets, items};
}

function measureHeader(m) {
  return m.unit ? m.name + ' [' + m.unit + ']' : m.name;
}

// Numeric measures are written directly so negative values and observed zeroes
// remain numeric. All source text is CSV-escaped and treated as literal text.
function csvCell(value) {
  if (value == null) return '';
  if (typeof value === 'number') {
    if (!Number.isFinite(value)) throw new Error('Invalid numeric measure');
    return String(value);
  }
  const str = String(value);
  const safe = /^\s*[=+@-]/u.test(str) || /^[\t\r\n]/.test(str) ? "'" + str : str;
  return '"' + safe.replaceAll('"','""') + '"';
}

function evidenceCsv(items, releaseId, measureHeaders) {
  const columns = ['release','record_id','drug','drug_name','signature','study','disease','model','evidence_type',
    'method','subject','donor','status','result','denominator',...measureHeaders,'details_json','matched_gene',
    'signature_gene_direction','source_file','source_row','source_download','analysis_url','registered_tumor_site'];
  const lines = [columns.map(csvCell).join(',')];
  for (const r of items) {
    const numbers = new Map((r.measures ?? []).map(m => [measureHeader(m),m.value]));
    const cells = [releaseId,r.id,r.drug,r.drugLabel,r.signature,r.studyName,r.disease,r.model,r.typeLabel,
      r.method,r.subject,r.donor,r.statusLabel,r.result,r.denominator,...measureHeaders.map(name => numbers.get(name)),
      JSON.stringify(r.details ?? []),r.matchedGene?.symbol,r.matchedGene?.direction,r.sourceFile,r.sourceRow,r.sourceUrl,r.pointUrl,r.tissue.label];
    lines.push(cells.map(csvCell).join(','));
  }
  return '\uFEFF' + lines.join('\r\n') + '\r\n';
}

export function evidenceReader(pool, releaseId, getCatalog, loadSupplementarySearch) {
  let pending;
  async function build() {
    const [[figures], catalog, supplementary] = await Promise.all([
      pool.execute(figureRecords, [releaseId]), getCatalog(), loadSupplementarySearch(pool,releaseId)
    ]);
    if (!catalog || catalog.releaseId !== releaseId) throw new Error('Evidence release unavailable');
    const sourceCounts = new Map();
    for (const row of figures) sourceCounts.set(row.panel,(sourceCounts.get(row.panel) ?? 0) + 1);
    if (sourceCounts.size !== 4 || figures.some(row => sourceCounts.get(row.panel) !== row.rowCount)) throw new Error('Incomplete figure evidence');
    return createEvidenceIndex([...figures.map(figureEvidence), ...supplementary], catalog);
  }
  return async (params, asCsv=false) => {
    if (!pending) pending = build().catch(err => { pending = undefined; throw err; });
    return queryEvidence(await pending, releaseId, params, asCsv);
  };
}
