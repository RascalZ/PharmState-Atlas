import {useEffect, useState} from "react";
import {useLocation} from "react-router-dom";
import {siteUrl} from "./siteUrl";
import {evidenceText} from "./evidenceText";

type Entry = {name:string; label?:string; type:string; description:string; example:string};
type Dataset = {file:string; title:string; fields:Entry[]};

export default function DataDictionary() {
  const {hash} = useLocation();
  const [open, setOpen] = useState(hash === "#dictionary");
  const [datasets, setDatasets] = useState<Dataset[]>();
  const [failed, setFailed] = useState(false);
  const [attempt, setAttempt] = useState(0);
  const [file, setFile] = useState("evidence.csv");
  useEffect(() => { if (hash === "#dictionary") setOpen(true); }, [hash]);
  useEffect(() => {
    if (!open || datasets) return;
    const abort = new AbortController();
    setFailed(false);
    fetch(siteUrl("/data-dictionary.json"), {signal:abort.signal})
      .then(async res => {
        if (!res.ok) throw new Error("Dictionary unavailable");
        const data = await res.json();
        if (!Array.isArray(data.datasets)) throw new Error("Invalid dictionary");
        if (!abort.signal.aborted) setDatasets(data.datasets);
      }).catch(() => { if (!abort.signal.aborted) setFailed(true); });
    return () => abort.abort();
  }, [open, datasets, attempt]);
  const selected = datasets?.find(dataset => dataset.file === file);
  return <details id="dictionary" open={open} onToggle={event => setOpen(event.currentTarget.open)}>
    <summary>Data dictionary</summary><div>
      {datasets ? <><div className="reference-controls"><label>Dataset <select aria-label="Dataset" value={file} onChange={e => setFile(e.target.value)}>
        {datasets.map(d => <option key={d.file} value={d.file}>{d.title}</option>)}</select></label>
        <a href={siteUrl("/data-dictionary.json")} download>Download field dictionary (JSON)</a></div>
        <div className="reference-scroll"><table className="reference-table"><caption className="ref-sr-only">{selected?.title} fields</caption>
          <thead><tr><th scope="col">Field</th><th scope="col">Type</th><th scope="col">Definition</th><th scope="col">Example</th></tr></thead>
          <tbody>{selected?.fields.map(f => <tr key={f.name}><th scope="row"><code>{f.label || f.name}</code></th><td>{f.type}</td><td>{evidenceText(f.description)}</td><td><samp>{f.example || "—"}</samp></td></tr>)}</tbody>
        </table></div></> : failed ? <button type="button" className="outline" onClick={() => setAttempt(i => i + 1)}>Reload data dictionary</button> : <p role="status">Loading data dictionary…</p>}
    </div></details>;
}
