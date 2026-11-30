const reportable = new Set(['evaluable', 'conditional', 'scored', 'measured']);
const compare = (a, b) => a.localeCompare(b, 'en', {numeric:true});
const count = (counts, key) => { counts[key] = (counts[key] ?? 0) + 1; };
const drugName = id => id === '5-fu' ? '5-Fluorouracil' : id[0].toUpperCase() + id.slice(1);

// Aggregate the same release-scoped rows and qualification states used by Search.
// A cohort-level control set has no individual donor id.
function summarize(catalog, items, definitions) {
  const studies = catalog.studies.map(s => ({
    slug:s.slug, name:s.name, disease:s.cancer, tissue:s.tissue, model:s.model, records:0, measuredRecords:0, donors:0, evaluableDonors:0,
    drugs:{}, signatures:{}, ucell:0, beyondcell:0, joint:0, jointLowAgreement:{paired:0,same:0,opposite:0,zero:0}
  }));
  const studyMap = new Map(studies.map(s => [s.slug,s]));
  const drugMap = new Map();
  const donors = new Map();
  const types = new Map();
  const statusLabels = new Map();
  const counts = {};
  for (const r of items) {
    const study = studyMap.get(r.studySlug);
    study.records++;
    if (r.type === 'drug-response' && r.status === 'measured') study.measuredRecords++;
    count(study.drugs, r.drug);
    if (r.signature) {
      count(study.signatures, r.signature);
      count(counts, r.signature);
    }
    if (!drugMap.has(r.drug)) drugMap.set(r.drug, {id:r.drug, name:drugName(r.drug), label:r.drugLabel, records:0, donors:0, evaluableDonors:0});
    drugMap.get(r.drug).records++;
    if (!types.has(r.type)) types.set(r.type,{id:r.type,label:r.typeLabel,records:0,statuses:{}});
    const type = types.get(r.type);
    type.records++;
    count(type.statuses,r.status);
    statusLabels.set(r.status,r.statusLabel);
    if (!r.donor) continue;
    const key = r.studySlug + '::' + r.donor;
    if (!donors.has(key)) donors.set(key, {study:r.studySlug, id:r.donor, records:0, drugs:new Set(), assessed:new Set(), methods:new Set(), jointLow:{}, points:[]});
    const donor = donors.get(key);
    donor.records++;
    donor.drugs.add(r.drug);
    if (r.pointUrl) donor.points.push({url:r.pointUrl,type:r.typeLabel,method:r.method,status:r.statusLabel,drug:r.drugLabel});
    if (!reportable.has(r.status)) continue;
    donor.assessed.add(r.drug);
    if (r.method.includes('UCell')) donor.methods.add('UCell');
    if (r.method.includes('Beyondcell')) donor.methods.add('Beyondcell');
    if (r.method === 'Concordant UCell and Beyondcell groups') donor.methods.add('joint');
    if (r.type === 'joint-low') {
      const value = r.measures.find(m => m.name === 'Joint-low fraction, high minus low')?.value;
      if (Number.isFinite(value)) donor.jointLow[r.method]=Math.sign(value);
    }
  }
  const donorList = Array.from(donors.values(), d => {
    const study = studyMap.get(d.study);
    study.donors++;
    if (d.assessed.size) study.evaluableDonors++;
    if (d.methods.has('UCell')) study.ucell++;
    if (d.methods.has('Beyondcell')) study.beyondcell++;
    if (d.methods.has('joint')) study.joint++;
    const {UCell:u, Beyondcell:b} = d.jointLow;
    if (u !== undefined && b !== undefined) {
      study.jointLowAgreement.paired++;
      const direction = u === 0 || b === 0 ? 'zero' : u === b ? 'same' : 'opposite';
      study.jointLowAgreement[direction]++;
    }
    for (const drug of d.drugs) drugMap.get(drug).donors++;
    for (const drug of d.assessed) drugMap.get(drug).evaluableDonors++;
    return {study:d.study,id:d.id,records:d.records,drugs:d.drugs.size,drugIds:[...d.drugs].sort(compare),
      evaluatedDrugs:[...d.assessed].sort(compare),evaluable:d.assessed.size > 0,points:d.points};
  }).sort((a,b) => compare(a.study,b.study) || compare(a.id,b.id));
  const signatures = definitions.map(d => ({
    id:d.signature_id, source:d.study, drug:d.measured_drug, cid:d.cid ? String(d.cid) : null,
    up:d.up.length,down:d.down.length,genes:new Set([...d.up,...d.down]).size,
    records:counts[d.signature_id] ?? 0, studies:studies.filter(s => s.signatures[d.signature_id]).length
  })).sort((a,b) => compare(a.id,b.id));
  const drugs = Array.from(drugMap.values(), d => ({...d, studies:studies.filter(s => s.drugs[d.id]).length,
    signatures:signatures.filter(s => s.drug === d.id).length})).sort((a,b) => compare(a.name,b.name));
  const totals = {
    studies:studies.length, scopedStudies:catalog.studies.filter(s => s.eligibility === 'scoped').length,
    evidenceStudies:studies.filter(s => s.records > 0).length, records:items.length, drugs:drugs.length,
    diseases:new Set(studies.map(s => s.disease)).size, models:new Set(studies.map(s => s.model)).size,
    signatures:signatures.length, donors:donorList.length, evaluableDonors:donorList.filter(d => d.evaluable).length,
    genes:new Set(definitions.flatMap(d => [...d.up,...d.down])).size
  };
  const tissueCounts = new Map();
  for (const study of studies) {
    const {id, label} = study.tissue;
    if (!tissueCounts.has(id)) tissueCounts.set(id, {id, label, registeredStudies:0, measuredStudies:0, records:0, measuredRecords:0});
    const group = tissueCounts.get(id);
    group.registeredStudies++;
    if (study.measuredRecords > 0) group.measuredStudies++;
    group.records += study.records;
    group.measuredRecords += study.measuredRecords;
  }
  const tissues = [...tissueCounts.values()].sort((a,b) => b.records - a.records || compare(a.label,b.label));
  return {releaseId:catalog.releaseId, checkedOn:catalog.checkedOn, totals, studies, tissues, drugs, signatures, donors:donorList,
    types:[...types.values()].sort((a,b) => b.records - a.records), statuses:Object.fromEntries(statusLabels)};
}

export function atlasReader(pool, releaseId, getCatalog, searchEvidence) {
  let cache;
  async function build() {
    const [catalog, evidence, [rows]] = await Promise.all([
      getCatalog(),
      searchEvidence({selected:{},terms:[],gene:'',page:1,pageSize:Number.MAX_SAFE_INTEGER}),
      pool.execute(`SELECT s.payload FROM evidence_signature s JOIN catalog_release r USING (release_id)
        WHERE s.release_id=? AND r.publication_status='local_preview' ORDER BY s.signature_id`, [releaseId])
    ]);
    if (evidence.items.length !== evidence.total || catalog?.releaseId !== evidence.releaseId) throw new Error('Incomplete atlas release');
    const definitions = rows.map(r => typeof r.payload === 'string' ? JSON.parse(r.payload) : r.payload);
    const atlas = summarize(catalog,evidence.items,definitions);
    const signatures = new Map(definitions.map(d => [d.signature_id,{
      id:d.signature_id, source:d.study, drug:d.measured_drug, cid:d.cid ? String(d.cid) : null,
      library:d.library, originalId:d.original_id, sourceFile:'signatures.json', releaseId,
      genes:['up','down'].flatMap(direction => d[direction].map(symbol => ({symbol,direction})))
    }]));
    return {atlas,signatures};
  }
  return async id => {
    cache ??= build().catch(error => { cache=undefined; throw error; });
    const {atlas,signatures} = await cache;
    return id ? signatures.get(id) : atlas;
  };
}
