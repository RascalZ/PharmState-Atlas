import {useEffect} from "react";
import {Link, useParams} from "react-router-dom";
import {NotFound} from "./App";
import {useAtlas} from "./atlasData";
import {setPageTitle} from "./brand";
import {overlapUrl} from "./toolLinks";
import {Breadcrumb,DataState,EvidencePreview,EvidenceToolLinks,External,Stats,StudyLinks} from "./EntityEvidence";

// Frozen PubChem CID → ChEMBL molecule with the identical standard InChIKey.
const chemblByCid: Record<string,string> = {
  "3385":"CHEMBL185", "176870":"CHEMBL553", "60750":"CHEMBL888", "60838":"CHEMBL481", "36314":"CHEMBL428647"
};

export default function DrugDetail() {
  const slug = useParams().drug?.toLowerCase();
  const {data,error,retry} = useAtlas();
  const drug = data?.drugs.find(item => item.id === slug);
  useEffect(() => {setPageTitle((drug?.label ?? slug ?? "Drug") + " · Drugs");},[drug,slug]);
  if (!data) return <section className="shell entity-page"><DataState error={error} retry={retry}/></section>;
  if (!drug) return <NotFound/>;
  const signatures = data.signatures.filter(s => s.drug === drug.id);
  const counts = new Map(data.studies.filter(s => s.drugs[drug.id]).map(s => [s.slug,s.drugs[drug.id]]));
  const search = "/search?" + new URLSearchParams({drug:drug.id});
  const cids = [...new Set(signatures.flatMap(s => s.cid ? [String(s.cid)] : []))];
  return <article className="shell entity-page" key={drug.id}>
    <Breadcrumb category="Drugs" current={drug.name}/>
    <header className="entity-title"><h1>{drug.label}</h1>{drug.name.toLowerCase()!==drug.label.toLowerCase() && <p>{drug.name}</p>}</header>
    <Stats values={[
      {label:"Evidence records",value:drug.records,url:search},{label:"Linked studies",value:drug.studies,url:"#related-studies"},
      {label:"Linked signatures",value:drug.signatures,url:"#related-signatures"},{label:"Donors with reportable readouts",value:drug.evaluableDonors,url:"/browse?" + new URLSearchParams({view:"donors",drug:drug.id,evaluable:"1"})}
    ]}/>
    <div className="entity-columns">
      <section className="entity-section" id="related-signatures"><div className="entity-section-head"><h2>Linked signatures</h2>
        {signatures.length > 1 && <Link to={overlapUrl(signatures[0].id,signatures[1].id)} state={{from:"/drugs/"+drug.id}}>Compare signatures</Link>}
      </div><ul className="entity-links">
        {signatures.map(s => <li key={s.id}><Link to={"/signatures/" + encodeURIComponent(s.id)}><strong>{s.id}</strong>
          <span>{s.source} · {s.genes} genes</span><small>{s.records} records</small></Link></li>)}
      </ul></section>
      <StudyLinks counts={counts}/>
    </div>
    {counts.has("krieger") && <EvidenceToolLinks scope={{drug:drug.id,study:"krieger"}}/>}
    <EvidencePreview key={drug.id} field="drug" value={drug.id}/>
    {cids.length > 0 && <section className="entity-section entity-refs"><h2>External databases</h2>
      {cids.map(cid => <External key={cid} href={"https://pubchem.ncbi.nlm.nih.gov/compound/" + cid}>PubChem · {cid}</External>)}
      {cids.filter(cid => chemblByCid[cid]).map(cid => <External key={cid} href={"https://www.ebi.ac.uk/chembl/explore/compound/" + chemblByCid[cid]}>ChEMBL · {chemblByCid[cid]}</External>)}
    </section>}
  </article>;
}
