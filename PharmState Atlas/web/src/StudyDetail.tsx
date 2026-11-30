import {useEffect} from "react";
import {Link,useLocation,useParams} from "react-router-dom";
import {NotFound,useCatalog} from "./App";
import {useAtlas} from "./atlasData";
import {setPageTitle} from "./brand";
import {isExternalUrl} from "./catalog";
import {Status} from "./Directory";
import {Breadcrumb,DataState,EvidencePreview,External} from "./EntityEvidence";
import {StudyAnalyses} from "./PaperFigureLinks";
import {evidenceText} from "./evidenceText";
import "./catalog-ui.css";

export default function StudyDetail() {
  const slug = useParams().slug?.toLowerCase();
  const {studies,checkedOn} = useCatalog();
  const {data,error,retry} = useAtlas();
  const loc = useLocation();
  const study = studies.find(s => s.slug === slug);
  const stats = data?.studies.find(s => s.slug === slug);
  useEffect(() => {setPageTitle((study?.name ?? "Study") + " · Studies");},[study]);
  if (!study) return <NotFound/>;
  const search = "/search?" + new URLSearchParams({study:study.slug});
  return <article className="shell entity-page study-detail" key={study.slug}>
    <Breadcrumb category="Studies" current={study.name}/>
    <header className="entity-title"><h1>{study.title}</h1>{study.titleEn && study.titleEn !== study.title && <p lang="en"><i>{study.titleEn}</i></p>}</header>
    <div className="study-columns"><div className="study-findings">
      <StudyAnalyses slug={study.slug} listFrom={loc.state?.from}/>
      <section className="study-comparison"><h2>Comparison scope</h2><p>{study.comparison}</p></section>
      {stats && data && (Object.keys(stats.drugs).length > 0 || Object.keys(stats.signatures).length > 0) &&
        <dl className="study-crosslinks">
          <div><dt>Drug</dt><dd>{data.drugs.filter(d => stats.drugs[d.id]).map(d => <Link key={d.id} to={"/drugs/" + d.id}>{d.label}</Link>)}</dd></div>
          {Object.keys(stats.signatures).length > 0 && <div><dt>Signature</dt><dd>{data.signatures.filter(s => stats.signatures[s.id]).map(s =>
            <Link key={s.id} to={"/signatures/" + s.id}>{s.id}</Link>)}</dd></div>}
        </dl>}
    </div><section className="study-info" aria-labelledby="study-info-heading"><h2 id="study-info-heading">Study information</h2>
      <dl className="study-facts">
        <div><dt>Study ID</dt><dd>{study.name}</dd></div>
        <div><dt>Disease</dt><dd>{study.cancer}</dd></div>
        <div><dt>Culture model</dt><dd>{study.model}</dd></div>
        <div><dt>Assay platform</dt><dd>{study.platform}</dd></div>
        <div><dt>Registered donors</dt><dd>{study.donors == null ? "Unspecified" : study.donors + " donors"}</dd></div>
        <div><dt>Registered culture units</dt><dd>{study.units == null ? "Unspecified" : study.units + " units"}</dd></div>
        <div><dt>Donors with reportable readouts</dt><dd>{stats ? <Link to={"/browse?" + new URLSearchParams({view:"donors",study:study.slug,evaluable:"1"})}>{stats.evaluableDonors} donors</Link> : "—"}</dd></div>
        <div><dt>Evidence records</dt><dd>{stats ? <Link to={search}>{stats.records} records</Link> : "—"}</dd></div>
        <div><dt>Comparison status</dt><dd><Status value={study.eligibility}/></dd></div>
      </dl>{error && <DataState error={error} retry={retry}/>}
    </section></div>
    <EvidencePreview key={study.slug} field="study" value={study.slug}/>
    <details className="study-notes"><summary>Registered scope and data sources</summary>
      <div className="study-note-body"><h3>Registered scope</h3><p>{study.scope}</p>{study.context && <p>{evidenceText(study.context)}</p>}
        <h3>Original study</h3><p>{isExternalUrl(study.sourceUrl) ? <External href={study.sourceUrl}>{study.sourceName}</External> : study.sourceName}</p>
        <h3>Catalog source</h3><p>{["Study registration manifest",study.sourceLine && "row " + study.sourceLine,checkedOn].filter(Boolean).join(" · ")}</p>
      </div></details>
  </article>;
}
