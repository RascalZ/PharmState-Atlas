import {useEffect} from "react";
import {Link, useLocation} from "react-router-dom";
import {setPageTitle} from "./brand";
import DatabaseReference from "./About";
import "./resources.css";

const contents = [
  ["queries","User guide"], ["database","Database and release"], ["citation","Citation"],
  ["terms","License"], ["contact","Corrections"], ["privacy","Privacy"]
] as const;

export default function Help() {
  const {hash} = useLocation();
  useEffect(() => {setPageTitle("Help");}, []);
  return <article className="shell resource-page reference-page">
    <header className="resource-page-head"><h1>Help</h1></header>
    <div className="help-layout">
      <nav className="help-anchors" aria-label="Help contents">
        {contents.map(([id, title]) => <Link key={id} to={"#"+id}
          aria-current={hash === "#"+id ? "location" : undefined}>{title}</Link>)}
      </nav>
      <div className="help-content">
        <section id="queries"><h2>Common queries</h2><dl className="reference-facts">
          <div><dt>Compare scores and measured responses</dt><dd><Link to="/search?study=krieger&donor=krieger%3A%3Ap003&drug=gemcitabine">Krieger · p003 · gemcitabine</Link></dd></div>
          <div><dt>Look up signature members</dt><dd><Link to="/search?gene=HMGCR&drug=paclitaxel&source=CTRP">HMGCR · paclitaxel · CTRP</Link></dd></div>
          <div><dt>Find same-nucleus readouts</dt><dd><Link to="/search?state=e2f-accessibility">E2F-like motif accessibility</Link></dd></div>
        </dl>
          <div className="resource-help resource-notes">
            <details><summary>How can I combine search filters?</summary><div>All space-separated keywords must match. Advanced filters can combine study, signature source, donor and cell state. Enter a complete gene symbol to find a signature member.</div></details>
            <details><summary>How can I compare donors and signatures?</summary><div><ul className="help-tools">
              <li><Link to="/tools/cycle-rna">Compare donor-level cell-cycle RNA and same-nucleus accessibility differences</Link></li>
              <li><Link to="/tools/matched-sets">Rank an observed signature against matched gene sets</Link></li>
              <li><Link to="/tools/joint-low?method=paired">Compare joint-low directions across the two scoring methods</Link></li>
              <li><Link to="/tools/joint-low?chart=rates">Compare actual high- and low-group event rates within each donor</Link></li>
              <li><Link to="/tools/pathways?view=case&model=compare">Compare donor DNA repair contrasts before and after cell-cycle adjustment</Link></li>
              <li><Link to="/tools/pathways?view=hallmark">Inspect archived Hallmark enrichment</Link></li>
              <li><Link to="/tools/paired-response">Pair signature or state readouts with drug response from the same culture line</Link></li>
              <li><Link to="/tools/paired-response?view=matrix">Browse measured drug responses by culture line and endpoint</Link></li>
              <li><Link to="/tools/signature-overlap">Find shared signature genes and check their up/down assignments</Link></li>
            </ul></div></details>
            <details><summary>How can I check denominators and sources?</summary><div>Select a data point or table record in any analysis tool to inspect its denominator and source row. The CSV header counts as row 1.<p><Link to="/methods">Readouts and methods</Link></p></div></details>
            <details><summary>How should I interpret records, donors and missing values?</summary><div>Donor identifiers are specific to each study. A donor may have several measurements. Each matched-control row represents one gene set. A measured group with eligible cells and zero events has a fraction of 0%. Missing values are blank.</div></details>
            <details><summary>How do I export my search results?</summary><div>Download results (CSV) on the Search page exports every matching record. Each tool exports its current comparison. The Download page offers complete datasets.<p><Link to="/download#dictionary">Data dictionary</Link> · <Link to="/api-docs">API examples</Link></p></div></details>
          </div>
        </section>
        <DatabaseReference/>
      </div>
    </div>
  </article>;
}
