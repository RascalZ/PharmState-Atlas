import {useRef, useState} from "react";
import {Link} from "react-router-dom";
import {ArrowRight, ChevronRight} from "lucide-react";
import type {AtlasTissue} from "./atlasData";
import {TissueIcon} from "./TissueIcon";
import {TumorSiteAnatomy} from "./TumorSiteAnatomy";
import "./tissue-explorer.css";

const bodyOrder:Record<string, number> = {brain:1, pancreas:2, pancreatobiliary:3, colorectum:4, ovary:5};

function TissueProfile({tissue}:{tissue:AtlasTissue}) {
  const evidenceUrl = "/search?" + new URLSearchParams({tissue:tissue.id});
  return <aside className="tissue-detail" data-tissue={tissue.id} aria-label="Selected tumor site">
    <div aria-live="polite" aria-atomic="true">
      <h3>{tissue.label}</h3>
      {tissue.id === "pancreatobiliary" && <p className="tissue-site-note">Mixed pancreatic and biliary cohort</p>}
      <dl>
        <div><dt>Registered studies</dt><dd>{tissue.registeredStudies.toLocaleString("en")}</dd></div>
        <div><dt>Studies with measured drug response</dt><dd>{tissue.measuredStudies.toLocaleString("en")}</dd></div>
        <div><dt>Evidence records</dt><dd>{tissue.records.toLocaleString("en")}</dd></div>
      </dl>
    </div>
    <div className="tissue-actions">
      <Link className="tissue-action" to={evidenceUrl}>{tissue.records ? "View evidence" : tissue.registeredStudies === 1 ? "View registered study" : "View registered studies"} <ArrowRight size={16} aria-hidden="true"/></Link>
      {tissue.measuredRecords > 0 && <Link className="tissue-measured" to={evidenceUrl + "&type=drug-response"}>Measured responses <span>({tissue.measuredRecords.toLocaleString("en")})</span></Link>}
    </div>
  </aside>;
}

export function TissueExplorer({tissues}:{tissues:AtlasTissue[]}) {
  const [selectedId,setSelectedId] = useState("pancreas");
  const pointerType = useRef("");
  const selected = tissues.find(tissue => tissue.id === selectedId) ?? tissues[0];
  if (!selected) return null;
  const sites = [...tissues].sort((a,b) => (bodyOrder[a.id] ?? Infinity) - (bodyOrder[b.id] ?? Infinity));

  return <section className="home-tissue" aria-labelledby="home-tissue-title">
    <div className="tissue-atlas">
      <header className="tissue-heading">
        <h2 id="home-tissue-title">Explore by tumor site</h2>
        <p><span className="tissue-pointer-hint">Hover over</span><span className="tissue-touch-hint">Select</span> a site name or a marked body region to preview the anatomy and evidence.</p>
      </header>
      <div className="tissue-plate">
        <div className="tissue-sites" aria-label="Tumor sites" role="group">
          {sites.map(tissue => <Link key={tissue.id} to={"/search?" + new URLSearchParams({tissue:tissue.id})}
              className="tissue-site" data-tissue={tissue.id}
              data-active={selected.id === tissue.id}
              onPointerEnter={event => { if (event.pointerType !== "touch") setSelectedId(tissue.id); }}
              onFocus={() => setSelectedId(tissue.id)}
              onPointerDown={event => { pointerType.current = event.pointerType; }}
              onPointerCancel={() => { pointerType.current = ""; }}
              onClick={event => {
                // A touch selects a site for inspection. The persistent detail link opens its results.
                const touch = event.detail > 0 && pointerType.current === "touch";
                pointerType.current = "";
                if (touch && !event.metaKey && !event.ctrlKey && !event.shiftKey && !event.altKey) {
                  event.preventDefault();
                  setSelectedId(tissue.id);
                }
              }}>
              <TissueIcon tissue={tissue.id}/><span>{tissue.label}</span><ChevronRight className="tissue-site-arrow" size={13} aria-hidden="true"/>
            </Link>)}
        </div>
        <TumorSiteAnatomy tissue={selected.id} label={selected.label} availableSites={sites.map(tissue => tissue.id)} onPreview={setSelectedId}/>
      </div>
    </div>
    <TissueProfile tissue={selected}/>
  </section>;
}
