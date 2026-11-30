"""Capture two unmodified views of the running local English-language Atlas in Chrome."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import os

from playwright.sync_api import sync_playwright

TASK = Path(__file__).resolve().parents[1]
OUT = TASK / "figures"
BASE = "http://127.0.0.1:4177"
CHROME = Path(os.environ.get("PROGRAMFILES", "C:/Program Files")) / "Google/Chrome/Application/chrome.exe"


def band(page, first, last, name, include_navigation=False):
    start = page.locator(first).first.bounding_box()
    end = page.locator(last).first.bounding_box()
    container = page.locator("main .shell").first.bounding_box()
    assert start and end and container
    left = max(0, int(container["x"]) - 5)
    top = 0 if include_navigation else max(0, int(start["y"]) - 5)
    width = min(1040 - 2*left, int(container["width"] + 10))
    height = int(end["y"] + end["height"] - top + 5)
    assert 100 < height < 760, (name, height)
    clip = dict(x=left, y=top, width=width, height=height)
    file = OUT / (name + ".png")
    page.screenshot(path=str(file), clip=clip, animations="disabled")
    return {"file":file.name, "url":page.url, "crop_in_css_pixels":clip,
            "sha256":hashlib.sha256(file.read_bytes()).hexdigest()}


def main():
    OUT.mkdir(exist_ok=True)
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=str(CHROME), headless=True)
        page = browser.new_page(viewport={"width":1040, "height":1000}, device_scale_factor=2, locale="en-US", color_scheme="light")
        page.goto(BASE + "/search?study=krieger&drug=irinotecan", wait_until="networkidle")
        page.locator(".evidence-results-head a").first.wait_for()
        page.evaluate("document.fonts.ready")
        assert not re.search(r"[\u3400-\u9fff]",page.locator("body").inner_text())
        search = band(page, ".evidence-header", ".evidence-results-head", "A_search", include_navigation=True)
        page.goto(BASE + "/tools/pathways?view=case&study=gse294559&model=depth_cycle&geneset=primary", wait_until="networkidle")
        page.locator(".tool-summary dd").first.wait_for()
        page.evaluate("document.fonts.ready")
        assert not re.search(r"[\u3400-\u9fff]",page.locator("body").inner_text())
        options=page.locator(".tool-controls select").evaluate_all("nodes => nodes.map(n => n.selectedOptions[0].label)")
        assert "Overlap removed" in options and "Depth + cell cycle" in options,options
        pathway = band(page, ".eb-mode", ".tool-summary", "B_pathway")
        palette=page.evaluate("""() => Object.fromEntries(['paper','sheet','ink','muted','accent','plot-axis','plot-grid','plot-sage','plot-blue','plot-copper','serif','sans'].map(k=>[k,getComputedStyle(document.documentElement).getPropertyValue('--'+k).trim()]))""")
        assert all(palette.values()),palette
        entry=page.locator("script[type='module'][src]").first.get_attribute("src")
        report = {"timestamp":datetime.now(timezone.utc).isoformat(),"browser":"Google Chrome "+browser.version,
                  "entrypoint":entry,"theme":"light","style_tokens":palette,
                  "viewport_css_px":[1040,1000],"device_scale_factor":2,"captures":[search,pathway],
                  "method":"Browser screenshots cropped to DOM element bounds. No DOM changes or image synthesis."}
        (OUT/"capture.json").write_text(json.dumps(report, ensure_ascii=False, indent=2)+"\n",encoding="utf-8")
        print(report)
        browser.close()


if __name__ == "__main__":
    main()
