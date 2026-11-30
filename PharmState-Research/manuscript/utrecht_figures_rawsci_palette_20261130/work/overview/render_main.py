"""Render the workflow and Atlas panels from the reviewed SVG, screenshots and coordinates."""
from pathlib import Path
from urllib.request import urlopen
import hashlib
import json
import os
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1]
OLD = OUT.parent / 'utrecht_figure_review_20261130'
MAIN = OUT / 'Main figures'
ATLAS = OLD / 'work' / 'atlas_current'
sys.path.extend([str(OLD / 'work' / k) for k in ('lib', 'svglib')])
import pymupdf

INK, MUTED = '#20191D', '#554F4C'
BLUE, TERRA = '#4A7BB3', '#C3634A'
JADE, PLUM, WHEAT = '#369479', '#682C5F', '#DEBC63'
SVG = '{http://www.w3.org/2000/svg}'

def tint(hex_color, strength):
    rgb = bytes.fromhex(hex_color[1:])
    return '#' + ''.join(f'{round(255*(1-strength)+c*strength):02X}' for c in rgb)

def paint_workflow():
    ET.register_namespace('', SVG[1:-1])
    tree = ET.parse(OLD / 'Main figures' / 'Figure_1.svg')
    root = tree.getroot()
    groups = {el.get('id'): el for el in root.iter() if el.get('id')}
    # The study branches use distinct tints; the method keys inside them use fixed mark colors.
    palette = {
        '#173248': INK, '#182D39': INK, '#415C6A': MUTED, '#2166AC': PLUM,
        '#EFF7FC': tint(JADE, .082), '#FFF5EB': tint(PLUM, .052),
        '#F0F7F5': '#F7F4F0', '#F2F6F6': '#F7F4F0',
        '#67838B': '#817670', '#C3D5D2': '#DED5CC',
        '#D4EAF7': tint(JADE, .22), '#F9E1CE': tint(PLUM, .16),
        '#0072B2': JADE, '#005987': '#226B57', '#58A6CF': tint(JADE,.74),
        '#D5EAF6': tint(JADE,.22), '#71BADC': tint(JADE,.60),
        '#CCE3ED': tint(JADE,.23), '#EFF7FB': tint(JADE,.07),
        '#BAD9E7': tint(JADE,.31), '#74AAC4': tint(JADE,.68),
        '#539DC1': tint(JADE,.77), '#457B96': '#427967', '#6999AF': '#5F9383',
        '#943E09': PLUM, '#D55E00': '#934E86', '#CF885B': '#AD7CA6',
        '#F5C7A2': '#E9CADE', '#D57A43': '#B67BA9', '#FFDBB8': '#F1E0EC',
        '#F5B482': '#D8B2D1', '#F9CAA8': '#ECD5E6', '#CC7445': '#BC87B0',
        '#E5A276': '#CCA0C4', '#C79270': '#A69C95', '#C7A593': '#A69C95',
        '#167C76': '#6E5834', '#3E938B': '#A58A51', '#C6E5E5': '#EAE1CE',
        '#548A92': '#96866B', '#E8F6F4': '#F7F2E7', '#8CB9B9': '#C1B39C',
        '#BCE7D9': '#EFDEAB', '#A4DFD3': '#EBD399', '#8FCFC3': '#DDBC75',
        '#C8ECDF': '#F3E3B9', '#499E92': '#B99B5D', '#83C4B8': '#D1B277',
        '#A9DDD0': '#EBDDAD', '#448D86': '#A98D57', '#F1FBF7': '#FAF7EF',
        '#91C9CA': '#D7C49C', '#9DC3BF': '#D0C0A1', '#DDF4EF': '#F3E9CE',
        '#E1F4EE': '#F6EDD7', '#D4ECE8': '#EEE3CA', '#E2F3EF': '#F8EFD9',
        '#699B97': '#9D8966', '#60958F': '#A58D60', '#BAD5CF': '#D9CAB2'
    }
    for element in root.iter():
        for key in ('fill', 'stroke'):
            src = element.get(key)
            if src and src.startswith('#') and src.upper() != '#FFFFFF':
                assert src.upper() in palette, src
                element.set(key, palette[src.upper()])
    root.find(SVG+'desc').text = (
        'Eleven public studies were assessed. The jade row follows the irinotecan cell-cycle '
        'contrast to independent prediction of drug response. The plum row follows the '
        'oxaliplatin triple-low state to measured response in the Krieger pilot. '
        'Blue circles represent UCell and terracotta squares represent Beyondcell.')
    signatures = groups['signatures']
    for el in list(signatures):
        if el.get('d') == 'M50 578 h251':
            signatures.remove(el)
        if el.tag == SVG+'text' and el.text == 'UCell and Beyondcell':
            el.text = None
            for phrase, col in [('UCell', '#365B85'), (' and ', MUTED), ('Beyondcell', '#924C38')]:
                ET.SubElement(el, SVG+'tspan', {'fill': col}).text = phrase
    series = list(groups['observed-correlation-intervals'])
    for el, col in [(series[1], BLUE), (series[3], TERRA), (series[5], BLUE), (series[7], TERRA)]:
        el.set('stroke',col)
    for group in (groups['observed-correlation-intervals'], groups['krieger']):
        for el in group:
            if el.tag == SVG+'ellipse':
                el.set('fill', BLUE)
            elif el.tag == SVG+'rect':
                el.set('fill', TERRA)
                el.set('stroke', TERRA)
    svg = MAIN/'Figure_1.svg'
    tree.write(svg, encoding='utf-8', xml_declaration=True)
    dlls = os.add_dll_directory('C:/poppler/Library/bin')
    os.environ['PATH'] = 'C:/poppler/Library/bin;' + os.environ['PATH']
    import cairosvg
    cairosvg.svg2pdf(url=str(svg),write_to=str(svg.with_suffix('.pdf')))

def verify_atlas_live():
    source = json.loads((ATLAS/'live_source.json').read_text('utf8'))
    def request(route):
        with urlopen('http://127.0.0.1:4177' + route, timeout=10) as response:
            return response.read()
    assert source['entrypoint'] in request('/').decode()
    search = json.loads(request('/api/search'))
    assert search['total'] == source['record_total']
    assert {r['value']:r['count'] for r in search['facets']['type']} == source['record_types']
    selection = json.loads(request('/api/search?drug=irinotecan'))['total']
    assert f'{selection} records' in source['captures'][0]['selection']
    case = json.loads(request('/api/tools/pathways'))['case']['donors']
    for pair in source['captures'][1]['pairs']:
        for model in ('depth','depth_cycle'):
            row, = [r for r in case if (r['study'], r['geneset'], r['model'], r['unit']) ==
                    ('gse294559','primary',model,pair['unit'])]
            assert row['effect'] == pair[model] and row['n_genes'] == pair['genes']
    assays = json.loads(request('/api/tools/paired-response'))['series']
    series, = [r for r in assays if (r['study'],r['signature'],r['drug'],r['predictor'],r['endpoint']) ==
               ('krieger','sig-20898','irinotecan','repair_depth_cycle','proliferation_inhibition_AUC')]
    assert series['registered'] == source['assay']['registered']
    fields = ('line','donor','x','y','sourceRow','scoreRow')
    assert {tuple(r[f] for f in fields) for r in series['points']} == {
        tuple(r[f] for f in fields) for r in source['assay']['points']}
    return source

def atlas_panel():
    # Retain the reviewed panel geometry, the real English screen captures and all numeric data.
    path = ATLAS/'render.py'
    code = path.read_text('utf8')
    changes = {
        "accent=pal['accent']; copper=pal['plot-copper']": "accent='#682C5F'; depth='#736965'; adjusted='#369479'",
        "symbol(6.1,168,accent,'o',False)": "symbol(6.1,168,depth,'o',False)",
        "symbol(6.1,174,copper,'D')": "symbol(6.1,174,adjusted,'D')",
        "edgecolor=accent,lw=.85": "edgecolor=depth,lw=.85",
        "c=copper,marker='D',edgecolor=copper": "c=adjusted,marker='D',edgecolor=adjusted",
        "colors=[accent,pal['plot-sage'],pal['plot-blue']]": "colors=['#DEBC63','#369479','#682C5F']",
        "s=19,c=accent,zorder=3": "s=19,c=adjusted,marker='D',zorder=3",
    }
    for a,b in changes.items():
        assert code.count(a) == 1, a
        code = code.replace(a,b)
    scope = {'__file__':str(path),'__name__':'atlas_panels'}
    exec(compile(code,str(path),'exec'),scope)
    scope['render'](MAIN/'Figure_6.pdf')

def png(path):
    with pymupdf.open(path) as d:
        d[0].get_pixmap(dpi=300,alpha=False).save(path.with_suffix('.png'))

if __name__ == '__main__':
    paint_workflow()
    verify_atlas_live()
    atlas_panel()
    for num in (1,6):
        png(MAIN / f'Figure_{num}.pdf')

