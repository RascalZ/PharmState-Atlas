"""Render the Word PDF for visual review and check figure-page bounds against the printed page."""
import json
import os
from pathlib import Path
import subprocess
from tempfile import gettempdir
from PIL import Image,ImageOps,ImageDraw

ROOT=Path(__file__).resolve().parents[1]
PDF=ROOT/"audit/utrecht_revised.pdf"
PAGES=Path(gettempdir())/"pharmstate-utrecht-english-render"
PAGES.mkdir(exist_ok=True)
poppler=Path("C:/poppler/Library/bin")
subprocess.run([str(poppler/"pdftoppm.exe"),"-r","110","-png",str(PDF),str(PAGES/"p")],check=True)
info=json.loads((ROOT/"audit/document_pdf.json").read_text("utf-8"))
files=[PAGES/f"p-{i:02d}.png" for i in range(1,info["pages"]+1)]
for k in range(0,len(files),6):
    group=files[k:k+6]
    sheet=Image.new("RGB",(3*300,2*440),"#dedede")
    draw=ImageDraw.Draw(sheet)
    for j,f in enumerate(group):
        img=Image.open(f).convert("RGB")
        sheet.paste(ImageOps.contain(img,(286,405)),((j%3)*300+7,(j//3)*440+5))
        draw.text(((j%3)*300+8,(j//3)*440+417),str(j+k+1),fill="black")
    sheet.save(PAGES/f"sheet-{k//6+1}.jpg",quality=89)
fig=files[info["figure6_page"]-1]
ImageOps.contain(Image.open(fig),(1030,1360)).save(PAGES/"figure6-review.png")
print(str(PAGES),len(files))
