import {useState} from "react";
import {Link} from "react-router-dom";
import {Download} from "lucide-react";
import {useCatalog} from "./App";
import {releaseLabel} from "./brand";
import sources from "../../figures/datasets.json";
import type {Panel} from "./FigureData";
import {panelDrug} from "./useAnalysisIndex";
import {sourceTitle} from "./toolLinks";

const formats = ["Text", "BibTeX", "RIS"] as const;
type Format = typeof formats[number];

const files = [
  {key:"study-catalog", title:"Study catalog"},
  {key:"search-records", title:"All evidence records"},
  ...Object.entries(sources).map(([panel, source]) => ({
    key:source.key, title:panelDrug(panel as Panel).name + " · " + sourceTitle(panel as Panel)
  })),
  {key:"signature-definitions", title:"Drug-response signatures and their up- and downregulated members"},
  {key:"krieger-scores", title:"Krieger · Source-specific signature scores for six drugs"},
  {key:"krieger-response", title:"Krieger · 72-hour single-drug response"},
  {key:"utrecht-response", title:"GSE64392 · Six-day irinotecan viability AUC"}
];

export default function DatabaseReference() {
  const {releaseId, checkedOn, studies} = useCatalog();
  const version = releaseLabel(releaseId);
  const [format, setFormat] = useState<Format>("Text");
  const [subject, setSubject] = useState("");
  const studyChoices = studies.map(study => ({key:"study-" + study.slug, title:study.name}));
  const selected = [...studyChoices, ...files].find(choice => choice.key === subject);
  const today = new Intl.DateTimeFormat("sv-SE", {timeZone:"Asia/Shanghai"}).format(new Date());
  const year = checkedOn.slice(0,4);
  const title = "PharmState Atlas: " + (selected?.title ?? "Drug response signatures and cell states in patient-derived organoids and explants");
  const displayTitle = selected?.title ?? "An atlas of drug-response signatures and cell states";
  const bibTitle = title.replace("PharmState Atlas", "{PharmState Atlas}").replaceAll("_", "\\_");
  const citeKey = ["pharmstate", version, subject].filter(Boolean).join("_").replaceAll("-", "_");
  const citation = {
    "Text": `PharmState Atlas. ${displayTitle} [${selected ? "Dataset" : "Database"}]. ${year}. Release ${version} (local preview). Accessed ${today}.`,
    BibTeX: `@misc{${citeKey},\n  title = {${bibTitle}},\n  year = {${year}},\n  note = {Database release ${version}, local preview, accessed ${today}}\n}`,
    RIS: `TY  - DATA\r\nTI  - ${title}\r\nPY  - ${year}\r\nET  - ${version}\r\nY2  - ${today.replaceAll("-", "/")}\r\nN1  - Local preview\r\nER  -\r\n`
  }[format];
  const extension = {"Text":"txt", BibTeX:"bib", RIS:"ris"}[format];
  return <>
    <section id="database"><h2>Database and release</h2>
      <p>PharmState Atlas links drug-response signatures to within-donor cell states and measured in vitro responses in patient-derived tumor organoids and explants.</p>
      <dl className="reference-facts">
        <div><dt>Current release</dt><dd><code>{version}</code> · Local preview</dd></div>
        <div><dt>Last updated</dt><dd><time dateTime={checkedOn}>{checkedOn}</time></dd></div>
        <div><dt>Data sources</dt><dd><Link to="/browse?view=studies">{studies.length} registered studies</Link> · <Link to="/download">Download datasets</Link></dd></div>
      </dl>
    </section>
    <section id="citation"><h2>Cite the database</h2>
      <div className="reference-controls"><label htmlFor="citation-subject">Cite</label><select id="citation-subject" value={subject} onChange={e => setSubject(e.target.value)}>
        <option value="">PharmState Atlas (entire database)</option>
        <optgroup label="Study">{studyChoices.map(item => <option key={item.key} value={item.key}>{item.title}</option>)}</optgroup>
        <optgroup label="Dataset">{files.map(item => <option key={item.key} value={item.key}>{item.title}</option>)}</optgroup>
      </select></div>
      <div className="reference-controls"><div role="group" aria-label="Citation format">{formats.map(f =>
        <button key={f} type="button" aria-pressed={f === format} onClick={() => setFormat(f)}>{f}</button>)}</div>
        <a className="resource-download" download={["PharmState-Atlas", version, subject].filter(Boolean).join("-") + "." + extension} href={"data:text/plain;charset=utf-8," + encodeURIComponent(citation)}><Download size={14} aria-hidden="true"/>Download {extension.toUpperCase()}</a></div>
      <pre className="reference-code" aria-live="polite">{citation}</pre>
      <p>When citing a record, include its study, source dataset and row number.</p>
    </section>
    <section id="terms"><h2>Data license</h2>
      <p>Atlas records and source files are available for browsing and download. Consult the original study archive for its reuse and attribution terms.</p>
      <Link to="/browse?view=studies">Find study archives</Link>
    </section>
    <section id="contact"><h2>Contact and corrections</h2><p>Submit corrections in the project workspace with the release identifier, source dataset and row number.</p></section>
    <section id="privacy"><h2>Privacy</h2><p>No sign-in is required. Shared page links include the active filters.</p></section>
  </>;
}
