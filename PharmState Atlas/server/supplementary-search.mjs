import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';

const files = new Map([
  ['krieger-scores', {filename:'PDO_signature_scores.csv', title:'Krieger · Source-specific signature scores for six drugs',
    unit:'One row per PDO line and signature, with scores from both methods', browseUrl:'/search?type=signature-score&study=krieger'}],
  ['krieger-response', {filename:'measured_responses_pilot12.csv', title:'Krieger · 72-hour single-agent responses',
    unit:'One row per PDO line and drug, summarizing the in vitro assay', browseUrl:'/search?type=drug-response&study=krieger'}],
  ['utrecht-response', {filename:'published_auc_60.csv', title:'GSE64392 · Six-day irinotecan viability AUC',
    unit:'One row per assay record in the original Table S2b', browseUrl:'/search?type=drug-response&study=gse64392'}],
  ['signature-definitions', {filename:'signatures.json', title:'Drug response signatures · Upregulated and downregulated genes',
    unit:'One record per source signature, with genes and their assigned directions', browseUrl:'/search?type=signature-score'}]
]);
const drugNames = {
  '5-fu': ['5-Fluorouracil', '氟尿嘧啶', '5-FU', '5-fluorouracil', '氟脲嘧啶'],
  erlotinib: ['Erlotinib', '厄洛替尼'], gemcitabine: ['Gemcitabine', '吉西他滨'], irinotecan: ['Irinotecan', '伊立替康', 'CPT-11'],
  oxaliplatin: ['Oxaliplatin', '奥沙利铂'], paclitaxel: ['Paclitaxel', '紫杉醇']
};
const selectSources = `SELECT s.source_key AS sourceKey, s.row_count AS rowCount, s.sha256
  FROM evidence_source s JOIN catalog_release r USING (release_id)
  WHERE s.release_id=? AND r.publication_status='local_preview'`;

export async function listSupplementarySources(pool, releaseId) {
  const [rows] = await pool.execute(selectSources, [releaseId]);
  const byKey = new Map(rows.map(row => [row.sourceKey, row]));
  return Array.from(files, ([key, file]) => {
    const source = byKey.get(key);
    if (!source) throw new Error('Missing evidence source');
    return {key, title:file.title, unit:file.unit, rowCount:source.rowCount, browseUrl:file.browseUrl,
      format:file.filename.endsWith('.json') ? 'JSON' : 'CSV'};
  });
}

export async function readSupplementarySource(pool, releaseId, key, resource) {
  const file = files.get(key);
  if (!file) return null;
  const [[source]] = await pool.execute(selectSources + ' AND s.source_key=?', [releaseId, key]);
  if (!source) return null;
  const data = await readFile(new URL('../evidence/sources/' + file.filename, import.meta.url));
  if (createHash('sha256').update(data).digest('hex') !== source.sha256) throw new Error('Evidence source checksum mismatch');
  return resource(data, (file.filename.endsWith('.json') ? 'application/json' : 'text/csv') + '; charset=utf-8', true);
}

const field = (label, value) => ({label, value:String(value)});
const parsed = value => typeof value === 'string' ? JSON.parse(value) : value;
const measure = (name, raw, unit) => ({name, value:raw === '' || raw == null ? null : Number(raw), unit});
function score(row, signature) {
  if (!signature || signature.measured_drug !== row.drug || signature.study !== row.study) throw new Error('Signature identity mismatch');
  return {
    type:'signature-score', typeLabel:'PDO signature score', status:'scored', statusLabel:'Score available',
    method:'UCell / Beyondcell', methods:['UCell','Beyondcell'], subject:row.pdo_id, donor:row.pdo_id,
    signature:row.signature_id, signatureSource:row.study,
    result:'UCell ' + Number(row.ucell_signed).toFixed(3) + ' · Beyondcell ' + Number(row.bcs).toFixed(2),
    denominator:row.n_eligible + ' / ' + row.n_cells + ' eligible cells',
    measures:[measure('Median UCell score', row.ucell_signed, 'score'), measure('Median Beyondcell score', row.bcs, 'score')],
    geneUp:signature.up, geneDown:signature.down,
    keywords:[row.source_id, row.study, signature.library, signature.original_id, '签名中位分数', '细胞评分', 'median score'],
    details:[field('Median UCell score', row.ucell_signed), field('Median Beyondcell score', row.bcs),
      field('Signature source', row.study + ' · ' + row.signature_id), field('Source identifier', signature.original_id),
      field('Signature library', signature.library), field('Unit of analysis', 'Median cell score within the culture model'),
      field('Signature selection', row.primary_signature === 'True' ? 'Prespecified primary signature' : 'Alternative source signature'),
      field('Original model identifier', row.source_id), field('Signature members', signature.up.length + ' upregulated, ' + signature.down.length + ' downregulated')]
  };
}

function kriegerResponse(row) {
  const censor = row.LD50_right_censored === 'True';
  return {
    type:'drug-response', typeLabel:'In vitro drug response', status:'measured', statusLabel:'Measurement available',
    method:'72-hour single-agent assay', subject:row.pdo_id, donor:row.pdo_id, signature:null,
    result:'Proliferation-inhibition AUC ' + row.proliferation_inhibition_AUC, denominator:'1 PDO line × 1 drug',
    measures:[measure('72-hour proliferation-inhibition AUC', row.proliferation_inhibition_AUC, 'AUC'),
      measure('72-hour cell-death AUC', row.death_AUC, 'AUC'),
      measure(censor ? 'LD50 lower bound (right-censored)' : 'LD50', row.LD50_nM_value_or_lower_bound, 'nM')],
    keywords:['72h', 'proliferation inhibition AUC', 'death AUC', 'LD50', '药敏', row.drug_name_source, ...(censor ? ['右删失'] : [])],
    details:[field('Proliferation-inhibition AUC', row.proliferation_inhibition_AUC), field('Cell-death AUC', row.death_AUC),
      field('LD50 (nM)', row.LD50_nM_source + (censor ? ' (right-censored; reported lower bound)' : '')),
      field('Exposure duration', row.exposure_hours + ' hours'), field('Endpoint direction', 'Higher proliferation-inhibition AUC indicates greater growth inhibition'),
      field('Original source', row.source_table + ' · PDF page ' + row.source_pdf_page)]
  };
}

function utrechtResponse(row) {
  return {
    type:'drug-response', typeLabel:'In vitro drug response', status:'measured', statusLabel:'Measurement available',
    method:'Six-day viability assay', subject:row.pdo, donor:row.donor, signature:null,
    result:'Viability AUC ' + row.published_AUC, denominator:'1 original assay record',
    measures:[measure('Six-day viability AUC', row.published_AUC, 'AUC')],
    keywords:['Utrecht', 'viability AUC', '伊立替康母药', '药敏', row.gsm, row.pdo, 'S2b', '1088'],
    details:[field('Culture model / donor', row.pdo + ' / ' + row.donor), field('GEO sample', row.gsm),
      field('Exposure duration', row.days + ' days'), field('Nominal concentration range', row.lower_nominal_uM + '–' + row.max_uM + ' µM'),
      field('Endpoint direction', 'Higher viability AUC indicates greater residual viability'), field('Original source', 'Table S2b, row ' + row.s2b_row + ', drug ID ' + row.drug_id)]
  };
}

export async function loadSupplementarySearch(pool, releaseId) {
  const sources = await listSupplementarySources(pool, releaseId);
  const [definitions] = await pool.execute('SELECT signature_id AS id, payload FROM evidence_signature WHERE release_id=?', [releaseId]);
  const signatures = new Map(definitions.map(s => [s.id, parsed(s.payload)]));
  const [rows] = await pool.execute(`SELECT rec.source_key AS sourceKey, rec.study_slug AS studySlug, rec.source_row AS sourceRow, rec.payload
    FROM evidence_record rec JOIN catalog_release r USING (release_id)
    WHERE rec.release_id=? AND r.publication_status='local_preview'
    ORDER BY rec.source_key,rec.source_row`, [releaseId]);
  const actualCounts = new Map([['signature-definitions', definitions.length]]);
  for (const row of rows) actualCounts.set(row.sourceKey, (actualCounts.get(row.sourceKey) ?? 0) + 1);
  if (sources.some(source => source.rowCount !== actualCounts.get(source.key))) throw new Error('Incomplete evidence release');
  return rows.map(({sourceKey:key, studySlug, sourceRow, payload}) => {
    const file = files.get(key);
    if (!file) throw new Error('Unmapped evidence source');
    const row = parsed(payload);
    const drug = key === 'utrecht-response' ? 'irinotecan' : row.drug;
    const names = drugNames[drug];
    if (!names) throw new Error('Unmapped study compound');
    const record = key === 'krieger-scores' ? score(row, signatures.get(row.signature_id))
      : key === 'krieger-response' ? kriegerResponse(row) : utrechtResponse(row);
    return {...record, id:key + ':' + sourceRow, studySlug, drug, drugLabel:names[0],
      keywords:[...names, ...record.keywords], pointUrl:null, sourceFile:file.filename, sourceRow, sourceUrl:'/api/evidence-sources/' + key + '.csv'};
  });
}
