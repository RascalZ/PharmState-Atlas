"""Refresh the single selected figure and the review files that actually contain it."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from datetime import datetime
import csv,hashlib,json,os,re,sys
from urllib.request import urlopen
from PIL import Image,ImageChops
HERE=Path(__file__).resolve().parent
WORK=HERE.parent
sys.path.insert(0,str(WORK))
from preview import OUT,PROOF,main,supp,cand,f,book,sheet,digest
from render import render

def english_legend(s):
    b=s['captures'][1];den=s['case_counts'];groups=list(s['record_groups'].values())
    drug_count=int(re.search(r'([\d,]+) records',s['captures'][0]['selection'])[1].replace(',',''))
    return (
        '### Figure 6. PharmState Atlas and measured irinotecan response\n\n'
        f"**A.** The English-language Atlas homepage is shown with irinotecan selected. Its drug profile links to {drug_count} indexed records. "
        f"**B.** The screenshot shows the model-comparison summary for colorectal tumor organoids (GSE294559). The plot below it reproduces the {den[0]} paired contrasts directly from the Atlas data. "
        'Each segment joins two estimates for the same donor-derived line using the same high- and low-score nuclei. High and low groups are concordant between UCell and Beyondcell for the GDSC irinotecan signature (sig-20898). '
        f"The DNA repair readout comprises {b['pairs'][0]['genes']:.0f} measured Hallmark genes after exclusion of overlap with the signature and cell-cycle covariates. "
        f"Of {den[1]} registered lines, {den[0]} supported both models. The estimated contrast was smaller in {den[3]} after additional adjustment for cell cycle. "
        f"**C.** The {s['record_total']} searchable records across all drugs comprise {groups[0]} comparisons and controls, {groups[1]} culture-level signature scores and {groups[2]} drug response measurements. "
        f"**D.** Each labeled point pairs the depth- and cell-cycle-adjusted DNA repair expression contrast with the same pancreatic patient-derived organoid (PDO) line’s measured 72-hour irinotecan response. "
        f"All {s['assay']['registered']} Krieger lines had assay data, and {len(s['assay']['points'])} had adequate expression support. The horizontal axis gives the high-minus-low contrast in mean log1p counts per 10,000. "
        'Higher proliferation inhibition AUC indicates stronger growth inhibition.'
    )

def main_update():
    s=json.loads((HERE/'live_source.json').read_text('utf8'))
    with urlopen('http://127.0.0.1:4177/',timeout=8) as resp:
        html=resp.read().decode()
    assert s['entrypoint'] in html,'The live build changed. Refresh the two captures before publishing.'
    with urlopen('http://127.0.0.1:4177/api/search?drug=irinotecan',timeout=8) as resp:
        assert str(json.load(resp)['total']) in s['captures'][0]['selection']
    with (PROOF/'数据库图与补充材料/图S16_逐点来源.csv').open(encoding='utf-8-sig',newline='') as inp:
        rows=list(csv.DictReader(inp))
    for r in s['captures'][1]['pairs']:
        for m in ['depth','depth_cycle']:
            src,=[t for t in rows if (t['study'],t['donor'],t['model'],t['geneset'])==('gse294559',r['donor'],m,'primary')]
            assert abs(float(src['effect'])-r[m])<1e-12 and int(src['n_genes'])==r['genes']
    current={k:digest(PROOF/k) for k in ['作者审定稿.docx','作者审定稿.pdf']}
    files=main+supp+cand
    old=[digest(p) for p in files]
    target=main[5]
    dest=HERE/'Figure_6.pdf';render(dest)
    with f.open(dest) as d:
        assert len(d)==1
        pg=d[0]
        assert len(pg.get_images())==2 and len(pg.get_drawings())>=40
        text=pg.get_text()
        for term in ['PharmState Atlas',str(s['record_total']),'RNA depth + cell cycle',*[p['line'] for p in s['assay']['points']],*[p['donor'] for p in s['captures'][1]['pairs']]]:
            assert term in text,term
        assert not re.search(r'[\u3400-\u9fff]',text)
        pg.get_pixmap(dpi=300).save(HERE/'Figure_6.png')
        pg.get_pixmap(dpi=145).save(HERE/'review.png')
    with f.open(OUT/'All_figures.pdf') as d:labels=[n[1] for n in d.get_toc()]
    newfiles=[dest if p==target else p for p in files]
    book(newfiles,HERE/'All_figures.pdf',labels)
    with f.open(HERE/'All_figures.pdf') as allpages, f.open(OUT/'All_figures.pdf') as previous, f.open(dest) as separate:
        assert len(allpages)==len(previous)==24 and allpages.get_toc()==previous.get_toc()
        for i in range(len(previous)):
            original=separate[0] if i==5 else previous[i]
            d=ImageChops.difference(original.get_pixmap().pil_image(),allpages[i].get_pixmap().pil_image())
            assert max(hi for _,hi in d.getextrema())<=3,i
    legends=(OUT/'Figure_legends.md').read_text(encoding='utf8')
    updated,n=re.subn(r'### Figure 6\..*?(?=\n\n## Supplementary figures)',lambda _:english_legend(s),legends,flags=re.S)
    assert n==1
    (HERE/'Figure_legends.md').write_text(updated,encoding='utf8')
    replacements={str(target.relative_to(OUT).as_posix()):dest,str(target.with_suffix('.png').relative_to(OUT).as_posix()):HERE/'Figure_6.png','All_figures.pdf':HERE/'All_figures.pdf','Figure_legends.md':HERE/'Figure_legends.md'}
    oldzip=OUT/'Figure_files.zip';newzip=HERE/'Figure_files.zip'
    with ZipFile(oldzip) as zin,ZipFile(newzip,'w',ZIP_DEFLATED,compresslevel=5) as zout:
        assert set(replacements)<=set(zin.namelist())
        for info in zin.infolist():
            zout.writestr(info,replacements[info.filename].read_bytes() if info.filename in replacements else zin.read(info))
    with ZipFile(newzip) as z,ZipFile(oldzip) as oldz:
        assert z.testzip() is None and len(z.namelist())==52
        for k in z.namelist():assert z.read(k)==(replacements[k].read_bytes() if k in replacements else oldz.read(k))
    version=WORK/'export_manifest.json';receipt=json.loads(version.read_text('utf8'))
    with f.open(dest) as d,Image.open(HERE/'Figure_6.png') as img:
        assert img.width>2000 and min(img.info['dpi'])>299.9
        receipt['figures'][5].update(sha256=digest(dest),pixels=img.size,vector_paths=len(d[0].get_drawings()),raster_images=len(d[0].get_images()),source='work/atlas_current/live_source.json',captured=s['captured'],web_entrypoint=s['entrypoint'])
    (HERE/'export_manifest.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf8')
    sheet(newfiles[:6],HERE/'contact0.jpg',2,(530,495),labels[:6])
    prepared={**{OUT/k:path for k,path in replacements.items()},oldzip:newzip,version:HERE/'export_manifest.json',WORK/'contact0.jpg':HERE/'contact0.jpg'}
    for filename,path in prepared.items():os.replace(path,filename)
    assert all(digest(p)==h for p,h in zip(files,old) if p!=target)
    assert all(digest(PROOF/k)==h for k,h in current.items())
    print('Verified 24 pages, 5 pancreatic lines, 7 colorectal pairs, unchanged 23 independent figure PDFs and source DOCX/PDF.')
    print('Capture',s['captured'],s['entrypoint'],'PDF',digest(target))
if __name__=='__main__':main_update()

