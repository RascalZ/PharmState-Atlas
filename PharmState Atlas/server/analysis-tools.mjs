import {createHash} from 'node:crypto';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {readFile} from 'node:fs/promises';
import {gunzipSync} from 'node:zlib';

const project = fileURLToPath(new URL('../../', import.meta.url));
const snapshot = new URL('../analysis-data/snapshot/', import.meta.url);
const hash = bytes => createHash('sha256').update(bytes).digest('hex');
const sourceRoots = [
  'PharmState Atlas/evidence/sources/',
  'PharmState-Research/exploration/',
  'PharmState-Research/scoring/'
];

export async function analysisReader(catalogRelease, resource) {
  const manifest = JSON.parse(await readFile(new URL('manifest.json', snapshot),'utf8'));
  if (manifest.releaseId !== catalogRelease || manifest.publicationStatus !== 'local_preview' ||
      manifest.version !== 'pharmstate-tools-20261130') {
    throw new Error('Incompatible tool snapshot');
  }
  const payloads = new Map();
  for (const key of ['pathways','paired-response']) {
    const entry = manifest.files[key];
    if (entry.filename !== key+'-'+entry.sha256.slice(0,16)+'.json.gz') throw new Error('Invalid snapshot filename');
    const raw = gunzipSync(await readFile(new URL(entry.filename,snapshot)));
    const data = JSON.parse(raw);
    if (hash(raw) !== entry.sha256 || data.releaseId !== catalogRelease || data.version !== manifest.version ||
        data.publicationStatus !== manifest.publicationStatus) throw new Error('Tool snapshot verification failed');
    payloads.set(key, resource(raw,'application/json; charset=utf-8',true));
  }
  return {
    payload(key) {return payloads.get(key);},
    async source(key) {
      if (!Object.hasOwn(manifest.sources,key)) return null;
      const entry = manifest.sources[key];
      // Earlier inventories retain the directory names used at the time of the analysis.
      const sourcePath = entry.path
        .replace(/^LumenAtlas\/evidence\/sources\//, 'PharmState Atlas/evidence/sources/')
        .replace(/^ODRP修正_20261104\//, 'PharmState-Research/');
      const target = path.resolve(project,sourcePath);
      const relative = path.relative(project,target).split(path.sep).join('/');
      if (relative !== sourcePath || !sourceRoots.some(prefix=>relative.startsWith(prefix)) ||
          path.basename(target) !== entry.filename || !/^[\w.-]+\.(?:csv(?:\.gz)?|json)$/.test(entry.filename)) {
        throw new Error('Invalid source entry');
      }
      const bytes = await readFile(target);
      if (hash(bytes) !== entry.sha256) throw new Error('Changed tool source');
      const type = entry.filename.endsWith('.gz') ? 'application/gzip' :
        entry.filename.endsWith('.json') ? 'application/json; charset=utf-8' : 'text/csv; charset=utf-8';
      return {item:resource(bytes,type,!entry.filename.endsWith('.gz')), filename:entry.filename};
    }
  };
}

