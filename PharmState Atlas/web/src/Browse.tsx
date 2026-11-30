import { lazy, Suspense, useEffect, useState } from "react";
import { Link, useSearchParams } from "react-router-dom";
import { useCatalog } from "./App";
import Directory from "./Directory";
import EntityDirectory from "./EntityDirectory";
import { setPageTitle } from "./brand";
import "./discovery.css";
import "./atlas-directory.css";

const DistributionChart = lazy(() => import("./DistributionChart"));

export default function Browse() {
  const { studies } = useCatalog();
  const [params] = useSearchParams();
  const [field, setField] = useState<"cancer" | "model">("cancer");
  const view=params.get("view") || "studies";
  const distribution=view==="distribution";
  useEffect(() => { setPageTitle("Browse"); }, []);

  return <section className="shell discovery-page" aria-labelledby="browse-heading">
    <h1 id="browse-heading">Browse</h1>
    <nav aria-label="Browse views" className="browse-views">
      {Object.entries({studies:"Studies",drugs:"Drugs",signatures:"Signatures",donors:"Donors",distribution:"Study distribution"}).map(([id,label])=>
        <Link key={id} to={"/browse?view="+id} aria-current={view===id ? "page" : undefined}>{label}</Link>)}
      <Link to="/statistics" className="atlas-stats-link">Statistics ↗</Link>
    </nav>
    {distribution ? <section className="browse-distribution" aria-labelledby="distribution-heading">
      <div className="browse-chart-heading">
        <h2 id="distribution-heading">All {studies.length} studies</h2>
        <div className="browse-chart-switch" role="group" aria-label="Study distribution grouping">
          {(["cancer", "model"] as const).map(dimension => <button key={dimension} type="button"
            aria-pressed={field === dimension} onClick={() => setField(dimension)}>{dimension === "cancer" ? "By disease" : "By model"}</button>)}
        </div>
      </div>
      <Suspense fallback={<p role="status">Loading study distribution…</p>}><DistributionChart studies={studies} field={field}/></Suspense>
      <Link to="/statistics?matrix=disease" className="bare-link">Disease × model matrix →</Link>
    </section> : view==="drugs" || view==="signatures" || view==="donors" ? <EntityDirectory view={view}/> : <Directory/>}
  </section>;
}
