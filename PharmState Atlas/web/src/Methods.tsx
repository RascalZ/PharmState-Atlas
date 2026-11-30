import { useEffect } from "react";
import { Link } from "react-router-dom";
import { setPageTitle } from "./brand";
import "./resources.css";

export default function Methods() {
  useEffect(() => { setPageTitle("Methods"); }, []);
  return <article className="shell resource-page reference-page">
    <header className="resource-page-head"><h1>Methods</h1></header>
    <section><h2>Studies and units of comparison</h2>
      <p>The catalog includes patient-derived organoids (PDOs) and explants (PDEs). Study, donor, culture unit and assay platform were checked against the authors’ archives. Each comparison retains its grouping and eligibility criteria.</p>
      <p>Donor IDs are unique within a study. The same donor may contribute several culture units, drugs, scoring methods or repeat assays.</p>
      <Link to="/browse?view=studies">Study catalog and sources</Link>
    </section>
    <section><h2>Signatures and grouping</h2>
      <p>Beyondcell SSc provides the GDSC, CTRP and PRISM signatures with separate up- and downregulated members. UCell ranks genes within each cell. Beyondcell computes its own score from the same expression input.</p>
      <p>Within a culture unit, cells or nuclei strictly above the 75th percentile enter the high group (S). Those strictly below the 25th percentile enter the low group (R). Concordant grouping requires both methods to assign the same tail.</p>
      <Link to="/browse?view=signatures">View signature members</Link>
    </section>
    <section><h2>Readouts and denominators</h2><dl className="reference-facts">
      <div><dt>Cell-cycle RNA</dt><dd>The within-donor cell-cycle readout is the high-minus-low difference in mean log1p(CP10k). Matched gene-set comparisons give each donor equal weight.</dd></div>
      <div><dt>Same-nucleus RNA and ATAC</dt><dd>Cell-cycle RNA and E2F-like motif accessibility differences are measured in the same nuclei. Accessibility is reported in chromVAR Z units.</dd></div>
      <div><dt>Three-program joint-low state</dt><dd>Within each culture unit and scoring method, both groups are pooled to determine the 25th percentile for each of the three programs. Each group fraction divides the number below all three thresholds by its eligible cells or nuclei.</dd></div>
      <div><dt>Model signature scores</dt><dd>Each row pairs one PDO line with one source signature and reports eligible cells, total cells and median scores for both methods.</dd></div>
      <div><dt>72-hour drug response</dt><dd>Higher proliferation-inhibition and death AUC values indicate stronger effects in the Krieger cohort. Right-censored LD50 values are reported as lower bounds.</dd></div>
      <div><dt>Six-day drug response</dt><dd>Higher irinotecan AUC in the Utrecht cohort means greater remaining viability. Each replicate retains its original source row.</dd></div>
    </dl></section>
    <section><h2>Quality control and scope</h2>
      <p>Records retain their status and denominator when common support is insufficient, matching fails or a conditional model is on hold. Observed zero events are recorded as 0. Missing measurements are blank.</p>
      <p>The retrospective six-drug comparison did not meet its prespecified prediction criteria. This release supports review of in vitro research data and has no validated use for predicting patient response.</p>
      <Link to="/download#dictionary">Fields and units</Link>
    </section>
    <div className="resource-help"><details><summary>Primary references</summary><div>
      <dl className="reference-facts">
        <div><dt>Signature library</dt><dd><a href="https://doi.org/10.1186/s13073-021-01001-x" target="_blank" rel="noreferrer">Beyondcell · SSc</a></dd></div>
        <div><dt>72-hour drug response</dt><dd><a href="https://doi.org/10.1038/s41467-021-26059-4" target="_blank" rel="noreferrer">Krieger et al. · Pancreatic cancer organoids</a></dd></div>
        <div><dt>Six-day viability</dt><dd><a href="https://doi.org/10.1016/j.cell.2015.03.053" target="_blank" rel="noreferrer">Utrecht cohort · Colorectal cancer organoids</a></dd></div>
      </dl>
    </div></details></div>
  </article>;
}
