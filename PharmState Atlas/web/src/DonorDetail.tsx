import {useEffect} from "react";
import {Link,useParams} from "react-router-dom";
import {NotFound,useCatalog} from "./App";
import {useAtlas} from "./atlasData";
import {setPageTitle} from "./brand";
import {Breadcrumb,DataState,EvidencePreview,EvidenceToolLinks} from "./EntityEvidence";
import {readerPointUrl} from "./toolLinks";
import {evidenceText} from "./evidenceText";

export default function DonorDetail() {
  const {slug,donor:id} = useParams();
  const {data,error,retry} = useAtlas();
  const {studies} = useCatalog();
  const study = studies.find(s => s.slug === slug?.toLowerCase());
  const donor = data?.donors.find(d => d.study === study?.slug && d.id === id);
  useEffect(() => {setPageTitle((study?.name ?? "Study") + " · " + (id ?? "Donor"));},[study,id]);
  if (!data) return <section className="shell entity-page"><DataState error={error} retry={retry}/></section>;
  if (!donor || !study) return <NotFound/>;
  const key = study.slug + "::" + donor.id;
  return <article className="shell entity-page">
    <Breadcrumb category="Donors" current={study.name + " · " + donor.id}/>
    <header className="entity-title"><h1>Donor {donor.id}</h1><p><Link to={"/studies/" + study.slug}>{study.name}</Link> · {study.cancer} · {study.model}</p></header>
    <dl className="study-crosslinks donor-summary">
      <div><dt>Individual records</dt><dd><Link to={"/search?" + new URLSearchParams({study:study.slug,donor:key})}>{donor.records} records</Link></dd></div>
      <div><dt>Associated drugs</dt><dd>{data.drugs.filter(d => donor.drugIds.includes(d.id)).map(d => <Link key={d.id}
        to={"/search?" + new URLSearchParams({study:study.slug,donor:key,drug:d.id})}>{d.label}</Link>)}</dd></div>
    </dl>
    {donor.points.length > 0 && <section className="entity-section"><h2>Donor-level readouts</h2>
      <ul className="entity-links donor-points">{donor.points.map(point => <li key={point.url}>
        <Link to={readerPointUrl(point.url)} state={{from:"/studies/" + study.slug + "/donors/" + encodeURIComponent(donor.id)}}>
          <strong>{point.drug} · {evidenceText(point.type)}</strong><span>{evidenceText(point.method)}</span><small>{point.status}</small>
        </Link></li>)}</ul></section>}
    <EvidenceToolLinks scope={{study:study.slug,donor:donor.id}}/>
    <EvidencePreview key={key} field="donor" value={key}/>
  </article>;
}
