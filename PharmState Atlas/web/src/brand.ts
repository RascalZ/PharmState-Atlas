export const brandName = "PharmState Atlas";
export const atlasSubtitle = "Drug signatures and in vitro response evidence in patient-derived tumor models";

export function releaseLabel(id:string) {
  return id === "r1-table1-20261124-s6" ? "R1.20261124.S6" : id;
}

export function setPageTitle(page: string) {
  document.title = page + " · " + brandName;
  const subject: Record<string, string> = {
    Home:"Drug-response signatures, cell states and measured in vitro responses in patient-derived organoids and explants.",
    Browse:"Browse the database by study, drug, signature or study-specific donor.",
    Statistics:"Explore coverage across studies, drugs, signatures and donors, with links to the underlying records.",
    Search:"Filter evidence by study, donor, drug, member gene or cell state.",
    Download:"Access data files, field definitions, release details and downloads.",
    Tools:"Explore cell-cycle expression, matched gene sets, joint-low states, donor-level pathway contrasts and same-line drug responses.",
    Methods:"Study scope, scoring methods, measured endpoints and comparison criteria.",
    Help:"Search, analysis, data downloads, releases and citations.",
    "API Documentation":"Read-only endpoints, parameters, response schemas and examples."
  };
  document.querySelector('meta[name="description"]')?.setAttribute("content", brandName + " · " + (subject[page] ?? page));
}
