"""Capture the deployed Atlas and freeze read-only API values for the Figure 6 review."""
from datetime import datetime, timezone
import csv
import hashlib
import json
from pathlib import Path
import re
from urllib.request import urlopen
from playwright.sync_api import sync_playwright

HERE=Path(__file__).resolve().parent
PROOF=HERE.parents[2]/'utrecht_results_20261130'/'数据库图与补充材料'
BASE='http://127.0.0.1:4177'
CASE='/tools/pathways?view=case&study=gse294559&geneset=primary&model=compare'
CSS=['paper','sheet','ink','muted','accent','plot-axis','plot-grid','plot-blue','plot-sage','plot-copper']
def get(path):
    with urlopen(BASE+path,timeout=15) as res:return json.load(res)
def digest(filename):
    return hashlib.sha256((HERE/filename).read_bytes()).hexdigest()
def rows(filename):
    with (PROOF/filename).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def crop(page,first,last,name,topnav=False):
    start=first.bounding_box();end=last.bounding_box();assert start and end
    left=round(min(start['x'],end['x']))-5
    right=round(max(start['x']+start['width'],end['x']+end['width']))+5
    x=max(0,left);y=0 if topnav else max(0,round(start['y']-4))
    # Capture directly from the page with its native layout and element positions.
    if topnav:x=0;right=page.viewport_size['width']
    clip=dict(x=x,y=y,width=min(right,page.viewport_size['width'])-x,height=round(end['y']+end['height']+5)-y)
    assert 80<clip['height']<1100
    page.screenshot(path=str(HERE/name),clip=clip,animations='disabled')
    return dict(filename=name,url=page.url,clip_css_px=clip,sha256=digest(name))
def ready(page):
    page.evaluate('document.fonts.ready')
    assert not re.search('[\u3400-\u9fff]',page.locator('body').inner_text())
    return page.locator("script[type='module'][src]").first.get_attribute('src')
def main():
    search=get('/api/search')
    counts={r['value']:r['count'] for r in search['facets']['type']}
    baseline=rows('C_search_records.csv')
    assert counts=={r['search_type']:int(r['records']) for r in baseline}
    assert sum(counts.values())==search['total']
    sums={}
    for r in baseline:sums[r['record_class']]=sums.get(r['record_class'],0)+counts[r['search_type']]
    path=get('/api/tools/pathways')
    case=path['case']
    sides={m:{r['unit']:r for r in case['donors'] if (r['study'],r['geneset'],r['model'])==('gse294559','primary',m)} for m in ('depth','depth_cycle')}
    a,b=sides.values();assert a.keys()==b.keys()
    pairs=[k for k in a if a[k]['effect'] is not None and b[k]['effect'] is not None]
    assert all(all(a[k][key]==b[k][key] for key in ['unit','donor','n_genes','high_n','low_n']) for k in pairs)
    b_counts=[len(pairs),len(a),sum(b[k]['effect']>a[k]['effect'] for k in pairs),sum(b[k]['effect']<a[k]['effect'] for k in pairs),sum(b[k]['effect']==a[k]['effect'] for k in pairs)]
    data=get('/api/tools/paired-response')
    series,=[s for s in data['series'] if (s['study'],s['signature'],s['drug'],s['predictor'],s['endpoint'])==('krieger','sig-20898','irinotecan','repair_depth_cycle','proliferation_inhibition_AUC')]
    dots={r['line']:r for r in series['points']}
    frozen=rows('D_culture_pairs.csv')
    assert dots.keys()=={r['culture'] for r in frozen}
    for r in frozen:
        p=dots[r['culture']]
        assert (p['donor'],p['x'],p['y'],p['scoreRow'],p['sourceRow'])==(r['donor'],float(r['dna_repair_contrast']),float(r['proliferation_inhibition_auc']),int(r['expression_row']),int(r['measurement_row']))
    assert len(dots)+len(series['excluded'])==series['registered']
    with sync_playwright() as pw:
        browser=pw.chromium.launch(executable_path='C:/Program Files/Google/Chrome/Application/chrome.exe',headless=True)
        page=browser.new_page(viewport={'width':1024,'height':1600},screen={'width':1024,'height':1600},device_scale_factor=2.5,color_scheme='light',locale='en-US',reduced_motion='reduce')
        page.goto(BASE,wait_until='networkidle')
        profile=page.get_by_role('button',name=re.compile('^Irinotecan,'))
        profile.click()
        page.locator('.home-drug-profile h2 a[href="/drugs/irinotecan"]').wait_for()
        assert 'irinotecan' in page.locator('.home-drug-profile h2').inner_text().lower()
        entry=ready(page)
        A=crop(page,page.locator('.home-masthead'),page.locator('.home-drug-plate'),'home.png',True)
        A['selection']=profile.get_attribute('aria-label')
        A['drug_profile']=page.locator('.home-drug-profile').inner_text()
        page.goto(BASE+CASE,wait_until='networkidle')
        page.locator('.repair-compare .eb-caption').wait_for()
        assert ready(page)==entry
        palette=page.evaluate("(keys) => Object.fromEntries(keys.map(k=>[k,getComputedStyle(document.documentElement).getPropertyValue('--'+k).trim()]))",CSS)
        assert all(palette.values()),palette
        controls=page.locator('.tool-controls select').evaluate_all("nodes => nodes.map(n=>n.selectedOptions[0].label)")
        values=page.locator('.repair-compare .tool-summary dd').all_inner_texts()
        assert [v.replace(' ','') for v in values]==[f'{b_counts[0]}/{b_counts[1]}',*map(str,b_counts[2:])],values
        assert any('Compare' in x for x in controls) and 'Overlap removed' in controls,controls
        page.locator('.repair-compare canvas, .repair-compare svg').first.wait_for()
        page.mouse.move(1,1)
        B=crop(page,page.locator('.repair-compare .tool-section-head').first,page.locator('.repair-compare .eb-caption').first,'repair.png')
        B['summary_capture']=crop(page,page.locator('.repair-compare .tool-section-head').first,page.locator('.repair-compare .tool-summary').first,'repair_summary.png')
        B['controls']=controls; B['metric_values']=values
        B['shown_donors']=[b[k]['donor'] for k in pairs]
        B['pairs']=[dict(donor=b[k]['donor'],unit=k,depth=a[k]['effect'],depth_cycle=b[k]['effect'],cells_high=b[k]['high_n'],cells_low=b[k]['low_n'],genes=b[k]['n_genes'],depth_row=a[k]['sourceRow'],depth_cycle_row=b[k]['sourceRow']) for k in pairs]
        stamp=datetime.now(timezone.utc).astimezone().isoformat(timespec='seconds')
        metadata=dict(captured=stamp,browser='Chrome '+browser.version,theme='light',viewport_css_px=[1024,1600],device_scale_factor=2.5,entrypoint=entry,palette=palette,captures=[A,B],catalog_release=search['releaseId'],analysis_release=data['version'],record_total=search['total'],record_types=counts,record_groups=sums,case_counts=b_counts,assay=dict(registered=series['registered'],points=series['points'],excluded=series['excluded'],rho=series['rho'],ci=series['ci'],predictor=series['predictorLabel'],exposure=series['exposure']))
        (HERE/'live_source.json').write_text(json.dumps(metadata,indent=2,ensure_ascii=False),'utf-8')
        print(entry,A['clip_css_px'],B['clip_css_px'],A['selection'],values,search['total'],series['registered'])
        browser.close()
if __name__=='__main__':main()

