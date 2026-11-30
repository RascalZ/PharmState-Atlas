import { createContext, lazy, Suspense, useContext, useEffect, useRef, useState } from "react";
import { Link, Navigate, Outlet, Route, Routes, useLocation } from "react-router-dom";
import { ArrowRight, Menu, RotateCcw, X } from "lucide-react";
import {siteUrl} from "./siteUrl";
import type { Catalog } from "./catalog";
import { brandName, setPageTitle } from "./brand";
import Home from "./Home";
import ThemeToggle from "./ThemeToggle";

import {readerPointUrl} from "./toolLinks";
const ApiDocs = lazy(() => import("./ApiDocs"));
const Browse = lazy(() => import("./Browse"));
const Download = lazy(() => import("./Download"));
const DrugDetail = lazy(() => import("./DrugDetail"));
const DonorDetail = lazy(() => import("./DonorDetail"));
const Tools = lazy(() => import("./Tools"));
const Help = lazy(() => import("./Help"));
const Methods = lazy(() => import("./Methods"));
const Search = lazy(() => import("./Search"));
const SignatureDetail = lazy(() => import("./SignatureDetail"));
const Statistics = lazy(() => import("./Statistics"));
const StudyDetail = lazy(() => import("./StudyDetail"));

const CatalogContext = createContext<Catalog | null>(null);
export function useCatalog() {
  const catalog = useContext(CatalogContext);
  if (!catalog) throw new Error("Catalog unavailable");
  return catalog;
}

const sections = [
  {name:"Home", path:"/"}, {name:"Browse", path:"/browse"}, {name:"Search", path:"/search"},
  {name:"Tools", path:"/tools"}, {name:"Statistics", path:"/statistics"}, {name:"Download", path:"/download"}, {name:"Help", path:"/help"}
];

function Header() {
  const location = useLocation();
  const [menu, setMenu] = useState(false);
  const header = useRef<HTMLElement>(null);
  const mobileTrigger = useRef<HTMLButtonElement>(null);
  const activePath = /^\/(studies|drugs|signatures)(\/|$)/.test(location.pathname) ? "/browse"
    : location.pathname === "/methods" || location.pathname === "/api-docs" ? "/help" : "/" + location.pathname.split("/")[1];
  useEffect(() => { setMenu(false); }, [location.key]);
  useEffect(() => {
    if (!menu) return;
    function closeOnClick(event: PointerEvent) {
      if (!header.current?.contains(event.target as Node)) setMenu(false);
    }
    function escape(event: KeyboardEvent) {
      if (event.key !== "Escape") return;
      setMenu(false);
      mobileTrigger.current?.focus();
    }
    document.addEventListener("pointerdown", closeOnClick);
    document.addEventListener("keydown", escape);
    return () => { document.removeEventListener("pointerdown", closeOnClick); document.removeEventListener("keydown", escape); };
  }, [menu]);
  return <header className="site-header" ref={header}><div className="shell bar">
    <Link className="wordmark" to="/" aria-label={brandName + " Home"}>
      <span className="wordmark-symbol" aria-hidden="true"/><span>{brandName}</span>
    </Link>
    <button ref={mobileTrigger} type="button" className="mobile-nav-button" aria-label={menu ? "Close navigation" : "Open navigation"} aria-expanded={menu}
      aria-controls="main-nav" onClick={() => setMenu(!menu)}>{menu ? <X size={20}/> : <Menu size={20}/>}</button>
    <nav id="main-nav" data-open={menu} aria-label="Main navigation">{sections.map(section => {
      const current = activePath === section.path;
      return <Link key={section.path} to={section.path} lang="en" className={current ? "active" : undefined}
        aria-current={current ? (location.pathname === section.path ? "page" : "location") : undefined}>{section.name}</Link>;
    })}</nav><ThemeToggle/>
  </div></header>;
}

const footerLinks = [["Citation","/help#citation"],["Methods","/methods"],["API","/api-docs"],
  ["Download","/download"],["Help","/help"],["Contact","/help#contact"],["Privacy","/help#privacy"],["Terms","/help#terms"]];
function Footer({catalog}: {catalog: Catalog | null}) {
  return <footer className="site-footer"><div className="shell footer-inner">
    <nav aria-label="Footer">{footerLinks.map(([label,to]) => <Link key={to} to={to}>{label}</Link>)}</nav>
    {catalog && <Link className="release-link" to="/help#database"><span>Data release</span><time dateTime={catalog.checkedOn}>{catalog.checkedOn}</time></Link>}
  </div></footer>;
}

export function NotFound() {
  useEffect(() => {setPageTitle("Page not found");}, []);
  return <section className="shell state"><h1>Page not found</h1>
    <Link className="cta" to="/search">Go to search <ArrowRight size={16}/></Link></section>;
}

function restoreAnchor(hash: string) {
  const id = hash.slice(1);
  const scroll = () => {
    const target = document.getElementById(id);
    if (target) { target.scrollIntoView({block:"start"}); return true; }
    return false;
  };
  if (scroll()) return;
  const observer = new MutationObserver(() => { if (scroll()) observer.disconnect(); });
  observer.observe(document.getElementById("main")!, {subtree:true, childList:true});
  return () => observer.disconnect();
}

export default function App() {
  const {pathname, search, hash, state} = useLocation();
  const [catalog, setCatalog] = useState<Catalog | null>(null);
  const [error, setError] = useState(false);
  const [attempt, setAttempt] = useState(0);
  useEffect(() => {
    const controller = new AbortController();
    setError(false);
    fetch(siteUrl("/api/catalog"), {signal: controller.signal}).then(async response => {
      if (!response.ok) throw new Error("Catalog unavailable");
      const data: Catalog = await response.json();
      if (!Array.isArray(data.studies) || !data.releaseId) throw new Error("Invalid response");
      if (!controller.signal.aborted) setCatalog(data);
    }).catch(() => { if (!controller.signal.aborted) setError(true); });
    return () => controller.abort();
  }, [attempt]);
  useEffect(() => {
    if (hash) return restoreAnchor(hash);
    window.scrollTo(0,0);
  }, [pathname, hash]);

  const gate = catalog ? <Outlet/> : <section className="shell state" role="status">
    <p>{error ? "The study catalog is temporarily unavailable." : "Loading the study catalog…"}</p>
    {error && <button type="button" className="outline" onClick={() => setAttempt(n => n + 1)}><RotateCcw size={14}/>Retry</button>}
  </section>;
  return <CatalogContext.Provider value={catalog}><a className="skip" href="#main">Skip to main content</a>
    <Header/><main id="main" tabIndex={-1}><Suspense fallback={<p className="shell page-loading" role="status">Loading…</p>}><Routes>
      <Route element={gate}>
        <Route path="/" element={hash === "#about" ? <Navigate replace to="/help#database"/> : hash === "#paper-figures" ? <Navigate replace to="/tools"/> : <Home/>}/>
        <Route path="/browse" element={<Browse/>}/><Route path="/search" element={<Search/>}/>
        <Route path="/download" element={<Download/>}/><Route path="/about" element={<Navigate replace to={"/help"+search+(hash||"#database")} state={state}/>}/>
        <Route path="/tools/:tool?" element={<Tools/>}/>
        <Route path="/statistics" element={<Statistics/>}/><Route path="/methods" element={<Methods/>}/>
        <Route path="/api-docs" element={<ApiDocs/>}/><Route path="/help" element={<Help/>}/>
        <Route path="/studies/:slug" element={<StudyDetail/>}/><Route path="/drugs/:drug" element={<DrugDetail/>}/>
        <Route path="/studies/:slug/donors/:donor" element={<DonorDetail/>}/>
        <Route path="/signatures/:signatureId" element={<SignatureDetail/>}/>
      </Route>
      {["/search/irinotecan","/search/oxaliplatin","/figures/irinotecan","/figures/oxaliplatin"].map(path => <Route key={path} path={path} element={<Navigate replace to={readerPointUrl(pathname+search)+hash} state={state}/>}/>)}
      <Route path="/home" element={<Navigate replace to={"/" + search + hash}/>}/>
      <Route path="/studies" element={<Navigate replace to={"/browse" + search + hash}/>}/>
      <Route path="/drugs" element={<Navigate replace to="/browse?view=drugs"/>}/>
      <Route path="/signatures" element={<Navigate replace to="/browse?view=signatures"/>}/>
      <Route path="*" element={<NotFound/>}/>
    </Routes></Suspense></main><Footer catalog={catalog}/>
  </CatalogContext.Provider>;
}

