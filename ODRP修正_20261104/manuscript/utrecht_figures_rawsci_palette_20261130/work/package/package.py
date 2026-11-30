"""Build the English 24-page review book, visual index and standalone figure archive."""
from collections import Counter
from datetime import datetime, timedelta, timezone
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import hashlib
import json
import re
import sys
import unicodedata

import numpy as np
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1]
OLD = OUT.parent/'utrecht_figure_review_20261130'
PROOF = OUT.parent/'utrecht_results_20261130'
sys.path.append(str(OLD/'work'/'lib'))
import pymupdf as fitz

MAIN = [(f'Figure {i}', Path('Main figures')/f'Figure_{i}.pdf') for i in range(1,7)]
SUPP = [(f'Figure S{i}', Path('Supplementary figures')/f'Figure_S{i}.pdf') for i in range(1,17)]
CAND = [('Paclitaxel enrichment',Path('Proposed figures/Paclitaxel_enrichment.pdf')),
        ('Paired irinotecan comparison',Path('Proposed figures/Irinotecan_paired.pdf'))]
FILES = MAIN + SUPP + CAND
TITLES = [
    'Study workflow and measured drug response', 'Signature source and scoring method',
    'Irinotecan score groups and cell-cycle expression', 'Held-out prediction in Utrecht',
    'Oxaliplatin score groups and measured response', 'PharmState Atlas',
    'Five irinotecan score groupings', 'Matched control signatures',
    'RNA and motif accessibility in the same nuclei', 'Cell-cycle contrasts and group overlap',
    'Glioblastoma sampling regions', 'Malignant glioblastoma cells',
    'Matched tumors and primary explants', 'Observed and modeled triple-low prevalence',
    'Apoptosis sets with and without GPX1', 'DMSO and ICM arms by UCell',
    'DMSO and ICM arms by Beyondcell', 'Individual and joint program frequencies',
    'Common support in PDO3T', 'Measured oxaliplatin response',
    'Controls matched on donor-specific detection', 'DNA repair and measured irinotecan response',
    'Paclitaxel enrichment across 16 comparisons', 'Irinotecan in paired tumor and adjacent-normal organoids'
]

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def check_sources():
    snapshot = json.loads((HERE/'source_snapshot.json').read_text('utf8'))
    for key,root in [('proof',PROOF),('prior_figures',OLD)]:
        for rel,digest in snapshot[key].items():
            assert sha(root/rel) == digest, root/rel
    assert len(snapshot['proof']) == sum(p.is_file() for p in PROOF.rglob('*'))
    return {k:len(v) for k,v in snapshot.items()}

def numbers(text):
    text = unicodedata.normalize('NFKC', text).replace('\N{MINUS SIGN}', '-').replace('\N{SOFT HYPHEN}', '-')
    # Keep decimal points and signs. Counts and donor IDs remain in the test.
    return Counter(re.findall(r'[+-]?(?:\d+(?:\.\d+)?|\.\d+)', text))

def page_image(page, factor=1):
    pm = page.get_pixmap(matrix=fitz.Matrix(factor,factor),alpha=False)
    return Image.frombytes('RGB',(pm.width,pm.height),pm.samples)

def compose_book():
    book = fitz.open()
    toc = []
    for i,(label,rel) in enumerate(FILES):
        with fitz.open(OUT/rel) as doc:
            assert len(doc) == 1
            book.insert_pdf(doc)
        section = {0:'Main figures',6:'Supplementary figures',22:'Proposed supplementary figures'}.get(i)
        if section is not None:
            toc.append([1,section,i+1])
        toc.append([2,label+' · '+TITLES[i] if i<22 else TITLES[i],i+1])
    book.set_toc(toc,collapse=1)
    book.set_page_labels([{'startpage':0,'prefix':'Figure ','style':'D','firstpagenum':1},
                         {'startpage':6,'prefix':'Figure S','style':'D','firstpagenum':1},
                         {'startpage':22,'prefix':'Proposed · Paclitaxel'},
                         {'startpage':23,'prefix':'Proposed · Irinotecan'}])
    book.set_metadata({'title':'Organoid drug-response figures | Review collection',
                       'subject':'Six main figures, sixteen supplementary figures and two proposed supplementary figures',
                       'keywords':'PharmState Atlas, organoids, figures'})
    book.save(OUT/'All_figures.pdf',deflate=True,garbage=4)
    book.close()

def review_book():
    records = {}
    with fitz.open(OUT/'All_figures.pdf') as book:
        assert len(book) == 24
        assert [r[2] for r in book.get_toc() if r[0]==2] == list(range(1,25))
        for i,(label,rel) in enumerate(FILES):
            pdf = OUT/rel
            with fitz.open(OLD/rel) as prior,fitz.open(pdf) as current,Image.open(pdf.with_suffix('.png')) as png:
                pg,old = current[0],prior[0]
                text = pg.get_text()
                assert len(text.strip()) > 100 and not re.search(r'[\u3400-\u9fff]', text),rel
                assert png.format == 'PNG' and all(abs(d-300)<1 for d in png.info['dpi']),rel
                # R Cairo rounds the PDF media box to whole points and uses the exact millimeter size for PNG.
                assert abs(png.width*72/300-pg.rect.width)<1 and abs(png.height*72/300-pg.rect.height)<1,rel
                traces = len(pg.get_drawings())
                assert traces >=12,rel
                assert abs(pg.rect.width-old.rect.width)<1.5 and abs(pg.rect.height-old.rect.height)<1.5,rel
                newimg = page_image(pg)
                bookimg = page_image(book[i])
                delta = np.abs(np.asarray(newimg,dtype=np.int16)-np.asarray(bookimg,dtype=np.int16))
                # Merging Cairo and Matplotlib pages can round antialiased edges by 1–2 sRGB levels.
                assert np.max(delta)<=3 and delta.mean()<0.05,rel
                oldimg = page_image(old)
                if oldimg.size != newimg.size:
                    oldimg = oldimg.resize(newimg.size,Image.Resampling.LANCZOS)
                changed = (np.abs(np.asarray(newimg,dtype=np.int16)-np.asarray(oldimg,dtype=np.int16)).max(axis=2)>12).mean()
                assert changed>.001, (rel,changed)
                oc,nc = numbers(old.get_text()),numbers(text)
                assert oc == nc, (rel, oc-nc, nc-oc)
                images = [x['digest'].hex() for x in pg.get_image_info(hashes=True)]
                if i==5:
                    assert len(images)==2 and images==[x['digest'].hex() for x in old.get_image_info(hashes=True)]
                records[label] = dict(pdf=str(rel),pdf_sha256=sha(pdf),png_sha256=sha(pdf.with_suffix('.png')),
                    png_px=png.size,nominal_dpi=300,vector_paths=traces,embedded_images=len(images),
                    changes_relative_to_prior={'missing_numeric_tokens':dict(oc-nc),'additional_numeric_tokens':dict(nc-oc),
                        'changed_pixel_fraction_at_72dpi':round(float(changed),5)},
                    mean_book_render_error=round(float(delta.mean()),6))
    return records

def grid(output, sections, columns, cell_width, cell_height):
    margin = 28
    space = 18
    label_h = 27
    header_h = 48
    page_w = 2*margin + columns*cell_width + (columns-1)*space
    height = 2*margin + sum(header_h + ((len(items)+columns-1)//columns)*(cell_height+label_h+space) + 9 for _,items in sections)
    img = Image.new('RGB',(page_w,height),'#F5F2EF')
    draw = ImageDraw.Draw(img)
    font = ImageFont.truetype('C:/Windows/Fonts/arialbd.ttf',17)
    head = ImageFont.truetype('C:/Windows/Fonts/palab.ttf',29)
    y = margin
    for section,items in sections:
        draw.text((margin,y),section,font=head,fill='#382834')
        y += header_h
        for i,(label,rel) in enumerate(items):
            x = margin + (i%columns)*(cell_width+space)
            top = y + (i//columns)*(cell_height+label_h+space)
            draw.rounded_rectangle((x,top,x+cell_width,top+cell_height+label_h),radius=5,
                                   fill='#FFFFFF',outline='#DFD8D1',width=1)
            draw.text((x+10,top+5),label,font=font,fill='#554F4C')
            with fitz.open(OUT/rel) as doc: thumb = page_image(doc[0],1.6)
            thumb.thumbnail((cell_width-16,cell_height-12),Image.Resampling.LANCZOS)
            img.paste(thumb,(x+(cell_width-thumb.width)//2,top+label_h+(cell_height-thumb.height)//2))
        y += ((len(items)+columns-1)//columns)*(cell_height+label_h+space)+9
    img.save(output,optimize=True)

def archive():
    with ZipFile(OUT/'Individual_figures.zip','w',compression=ZIP_DEFLATED,compresslevel=5) as z:
        for _,rel in FILES:
            for ext in ('.pdf','.png'):
                path=rel.with_suffix(ext)
                z.write(OUT/path,path.as_posix())
        for rel in ('Main figures/Figure_1.svg','Figure_legends.md'):
            z.write(OUT/rel,rel)
    with ZipFile(OUT/'Individual_figures.zip') as z:
        assert len(z.namelist()) == 50 and z.testzip() is None

if __name__ == '__main__':
    sources = check_sources()
    compose_book()
    pages = review_book()
    verification = {'checked_on':datetime.now(timezone(timedelta(hours=8))).isoformat(timespec='seconds'),
                    'read_only_inputs_verified':sources,'book_pages':len(pages),
                    'skill':'academic-figure-skill','palette_source':'utrecht_figure_review_20261130/Color proposal/Palette_proposal.pdf',
                    'combined_pdf_sha256':sha(OUT/'All_figures.pdf'),'pages':pages}
    (HERE/'verification.json').write_text(json.dumps(verification,ensure_ascii=False,indent=2),'utf8')
    for label,rec in pages.items():
        changes = rec['changes_relative_to_prior']
        if changes['missing_numeric_tokens'] or changes['additional_numeric_tokens']:
            print(label,'check numeric differences:',changes)
    grid(OUT/'Visual_index.png',[('Main figures',MAIN),('Supplementary figures',SUPP),('Proposed supplementary figures',CAND)],4,345,206)
    archive()

