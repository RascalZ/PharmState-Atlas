"""Audit English DOM, chart labels, downloads, navigation and responsive layouts in local Chrome."""
import argparse
import csv
import hashlib
import io
import json
import platform
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote
from playwright.sync_api import Error as BrowserError, expect, sync_playwright

TASK = Path(__file__).resolve().parents[1]
HAN = re.compile(r"[\u3400-\u9fff]")
CHROME = Path("C:/Program Files/Google/Chrome/Application/chrome.exe")
ROUTES = ["/","/browse","/browse?view=distribution","/browse?view=drugs","/browse?view=signatures","/browse?view=donors",
          "/search","/search?gene=HMGCR","/search?study=krieger&drug=gemcitabine","/statistics","/statistics?matrix=disease",
          "/help","/methods","/api-docs","/download#dictionary","/about","/home","/studies","/drugs","/signatures",
          "/tools","/tools/cycle-rna?mode=paired","/tools/cycle-rna","/tools/matched-sets","/tools/joint-low",
          "/tools/pathways","/tools/pathways?view=hallmark","/tools/paired-response","/search/irinotecan","/figures/oxaliplatin",
          "/studies/unknown-study"]
SCAN = """() => {
  const ign = new Set(['SCRIPT','STYLE','NOSCRIPT']);
  const token = /[\\u3400-\\u9fff]/u;
  const walker = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
  const examples = [];
  let node;
  while (node=walker.nextNode()) if (!ign.has(node.parentElement?.tagName) && token.test(node.textContent)) examples.push(node.textContent.trim().slice(0,145));
  for(const el of document.querySelectorAll('[title],[alt],[aria-label],[placeholder],meta[name=description]')) {
    for(const name of ['title','alt','aria-label','placeholder','content']){
      const value=el.getAttribute(name);
      if(value&&token.test(value))examples.push(value);
    }
  }
  return {lang:document.documentElement.lang, title:document.title,
    examples:[...new Set([...examples,...window.nonEnglishChartText])].slice(0,8),
    viewport:innerWidth,width:document.documentElement.scrollWidth};
}"""
INSTRUMENT = """window.nonEnglishChartText=[];
for(const name of ['fillText','strokeText']){
 const original=CanvasRenderingContext2D.prototype[name];
 CanvasRenderingContext2D.prototype[name]=function(s,...args){
 if(/[\\u3400-\\u9fff]/u.test(s))window.nonEnglishChartText.push(String(s));return original.call(this,s,...args);
 };}
"""

def audit(base,chrome,output,full):
    record={"dateUtc":datetime.now(timezone.utc).isoformat(),"base":base,"chrome":str(chrome),"platform":platform.platform(),
            "routes":[],"interactions":[],"issues":[],"retriedDuringLocalRestart":[],"entrypoints":[]}
    try:
        with sync_playwright() as pw, TemporaryDirectory() as tmp:
            browser=pw.chromium.launch(executable_path=str(chrome),headless=True)
            record["browserVersion"]=browser.version
            context=browser.new_context(viewport={"width":1440,"height":940},accept_downloads=True)
            context.add_init_script(INSTRUMENT)
            page=context.new_page()
            page.set_default_timeout(12000)
            page.on("pageerror",lambda err:record["issues"].append({"error":str(err),"path":page.url}))
            page.on("response", lambda r: record["issues"].append({"status":r.status,"path":r.url}) if r.url.startswith(base+"/api/") and r.status>=400 else None)
            catalog=context.request.get(base+"/api/catalog").json()
            atlas=context.request.get(base+"/api/atlas").json()
            record["release"]=catalog["releaseId"]
            def inspect(path):
                check=page.evaluate(SCAN)
                if check["examples"] or check["lang"]!="en" or check["width"]>check["viewport"]+1:
                    bad={"route":path,**check}
                    if check["width"]>check["viewport"]+1:
                        bad["wide"]=page.evaluate("""() => [...document.querySelectorAll('main *')].filter(e=>e.getBoundingClientRect().right>innerWidth+1 && getComputedStyle(e).position!=='absolute').slice(0,6).map(e=>e.tagName+'.'+e.className)""")
                    record["issues"].append(bad)
                return check

            def visit(path):
                for attempt in range(5):
                    try:
                        response=page.goto(base+path,wait_until="networkidle")
                        break
                    except BrowserError as exc:
                        if attempt==4 or not any(s in str(exc) for s in ("ERR_CONNECTION_REFUSED","ERR_CONNECTION_RESET","ERR_EMPTY_RESPONSE","ERR_ABORTED")):
                            raise
                        record["retriedDuringLocalRestart"].append({"path":path,"attempt":attempt+1})
                        time.sleep(attempt+1)
                assert response.ok,(path,response.status)
                expect(page.locator("main h1").first).to_be_visible()
                check=inspect(path)
                entry=page.locator("script[type='module'][src]").first.get_attribute("src")
                if entry not in record["entrypoints"]:
                    record["entrypoints"].append(entry)
                record["routes"].append({"path":path,"width":check["viewport"],"title":check["title"]})

            def download(button):
                with page.expect_download() as dl:
                    button.click()
                file=Path(tmp)/dl.value.suggested_filename
                dl.value.save_as(file)
                text=file.read_text(encoding="utf-8-sig")
                assert not HAN.search(text),file.name
                items=list(csv.DictReader(io.StringIO(text)))
                assert items,(file.name,"no rows")
                return {"file":file.name,"rows":len(items),"fields":list(items[0])}

            for width in [1440,390]:
                page.set_viewport_size({"width":width,"height":918})
                details=([f"/studies/{s['slug']}" for s in catalog["studies"]]+
                         [f"/drugs/{d['id']}" for d in atlas["drugs"]]+
                         [f"/signatures/{s['id']}" for s in atlas["signatures"]]+
                         [f"/studies/{d['study']}/donors/{quote(d['id'],safe='')}" for d in atlas["donors"]])
                if width!=1440 or not full:
                    details=["/studies/krieger","/studies/krieger/donors/p003","/drugs/irinotecan","/signatures/sig-20898"]
                for path in ROUTES+details: visit(path)
                if width==390:
                    nav=page.get_by_role("button",name="Open navigation")
                    nav.click()
                    expect(page.locator("#main-nav")).to_be_visible()
                    page.get_by_role("button",name="Close navigation").click()
                    record["interactions"].append({"test":"Mobile header open/close"})
            page.set_viewport_size({"width":1440,"height":940})
            visit("/search?study=krieger&drug=gemcitabine")
            page.locator(".record-toggle").first.click()
            expect(page.locator(".record-sheet")).to_be_visible()
            inspect("search record details")
            page.locator(".extra-toggle").click()
            inspect("search filters")
            visit("/statistics")
            page.get_by_role("button",name="Show data table for Coverage matrix").click()
            expect(page.locator(".atlas-plot-data").first).to_be_visible()
            inspect("statistics table")
            visit("/help")
            page.locator("main details").evaluate_all("ds=>ds.forEach(d=>d.open=true)")
            inspect("expanded help")
            for path,select,option,button in [
                ("cycle-rna",".tool-controls select",1,r"Download included donors"),
                ("matched-sets",".tool-controls select",0,r"Export \d+ rows"),
                ("joint-low","select[aria-label='Scoring method']",1,r"Export results")]:
                visit("/tools/"+path)
                expect(page.locator(".tool-chart canvas").first).to_be_visible()
                page.locator(select).first.select_option(index=option)
                inspect("legacy filter "+path)
                result=download(page.get_by_role("button",name=re.compile(button)))
                record["interactions"].append({"test":"Legacy filter/chart and downloadable English CSV","tool":path,**result})
            for file in ["data-dictionary.json","openapi.json"]:
                raw=context.request.get(base+"/"+file)
                assert raw.ok and not HAN.search(raw.text()),file
                json.loads(raw.body())
            record["interactions"].append({"test":"English public OpenAPI specification and data dictionary"})
            visit("/tools/cycle-rna?study=gse173278&point=2")
            page.get_by_text("Source details",exact=True).click()
            frozen=page.get_by_role("link",name="Frozen source CSV",exact=True)
            original=context.request.get(base+frozen.get_attribute("href"))
            digest=hashlib.sha256(original.body()).hexdigest()
            expect(page.locator(".tool-detail")).to_contain_text(digest)
            record["interactions"].append({"test":"SHA-256 matches the linked original, with a separate English reader edition","sha256":digest})
            visit("/statistics")
            theme=page.locator("button.theme-toggle")
            if theme.count():
                original_theme=page.locator("html").get_attribute("data-theme")
                theme.click()
                expect(page.locator("html")).to_have_attribute("data-theme","dark" if original_theme=="light" else "light")
                inspect("alternative color theme")
                theme.click()
                expect(page.locator("html")).to_have_attribute("data-theme",original_theme)
                record["interactions"].append({"test":"Color themes retain English chart labels and controls"})
            browser.close()
        record["passed"]=not record["issues"]
    except Exception as exc:
        record["issues"].append({"exception":str(exc)})
        record["passed"]=False
        raise
    finally:
        output.parent.mkdir(parents=True,exist_ok=True)
        output.write_text(json.dumps(record,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    if not record["passed"]:
        raise RuntimeError(f"{len(record['issues'])} issue(s). See {output}")
if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--base-url",default="http://127.0.0.1:4177")
    parser.add_argument("--chrome",type=Path,default=CHROME)
    parser.add_argument("--output",type=Path,default=TASK/"audit/english-browser.json")
    parser.add_argument("--sample-entities",action="store_true")
    args=parser.parse_args()
    audit(args.base_url.rstrip("/"),args.chrome,args.output,not args.sample_entities)

