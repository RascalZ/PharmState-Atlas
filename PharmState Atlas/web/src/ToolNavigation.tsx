import {Link,useLocation,useSearchParams} from "react-router-dom";
import {ArrowLeft,Blend,ChartScatter,Dna,FlaskConical,GitCompareArrows,Layers3} from "lucide-react";
import {donorName} from "./FigureData";
import {overlapUrl,toolCatalog,toolKeys,type ToolKey} from "./toolLinks";
import {ToolDrugScope} from "./ToolDrugScope";

const icons={ "cycle-rna":ChartScatter, "matched-sets":Layers3, "joint-low":GitCompareArrows, pathways:Dna, "paired-response":FlaskConical, "signature-overlap":Blend };

export function ToolNavigation({tool,study,donor,drug,signature}:{tool:ToolKey;study?:string;donor?:string|null;drug?:string;signature?:string}) {
  const location=useLocation();
  const [params]=useSearchParams();
  const from=location.state?.from;
  const back=typeof from==="string" && /^\/(?:$|(?:studies|drugs|signatures)\/[\w./-]+(?:\?|$)|(?:search|browse|statistics)(?:\?|$))/.test(from) ? from:null;
  function target(key:ToolKey) {
    if (key===tool) return location.pathname+location.search;
    if (key==="signature-overlap") return overlapUrl(signature);
    const next=new URLSearchParams();
    const scope=study || params.get("study");
    if (scope) next.set("study",scope);
    const id=donor === undefined ? params.get("donor") : donor;
    if (scope && id && key!=="matched-sets") next.set("donor",donorName(id));
    if (key==="paired-response" || key==="pathways") {
      if (drug) next.set("drug",drug);
      if (signature) next.set("signature",signature);
    }
    return "/tools/"+key+(next.size?"?"+next:"");
  }
  return <>
    <header className="tools-title"><h1>Tools</h1>{back && <Link to={back}><ArrowLeft size={14}/>Back to {back==="/"?"Home":back.startsWith("/search")?"search results":back.startsWith("/statistics")?"statistics":"source record"}</Link>}</header>
    <nav className="tool-tabs" aria-label="Analysis tools">{toolKeys.map(key=>{
      const Icon=icons[key];
      return <Link key={key} to={target(key)} state={location.state} aria-current={key===tool?"page":undefined}>
        <Icon size={18} aria-hidden="true"/><span className="tool-tab-label">{toolCatalog[key].name}<ToolDrugScope tool={key}/></span>
      </Link>;
    })}</nav>
  </>;
}
