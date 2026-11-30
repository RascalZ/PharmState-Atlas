"""Exercise the local PharmState Atlas and capture the actual rendered homepage."""

import csv
import hashlib
import io
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from playwright.sync_api import expect, sync_playwright

from record_hover import hotspot_point, record_hover


BASE = "http://127.0.0.1:4177"
CHROME = Path("C:/Program Files/Google/Chrome/Application/chrome.exe")
OUT = Path(__file__).resolve().parent
GROUPS = {
    "pancreas": "pancreatic",
    "colorectum": "colorectal",
    "brain": "glioblastoma",
    "ovary": "ovarian",
    "pancreatobiliary": "pancreatobiliary",
}
TOOLS = ["cycle-rna", "matched-sets", "joint-low", "pathways", "paired-response", "signature-overlap"]
NUMERIC_FIELDS = ("registeredStudies", "measuredStudies", "records", "measuredRecords")


def api(request, url):
    response = request.get(BASE + url)
    assert response.ok, (url, response.status)
    return response.json()


def reference(request):
    studies = api(request, "/api/catalog")["studies"]
    first = api(request, "/api/search?pageSize=100")
    rows = list(first["items"])
    for n in range(2, math.ceil(first["total"] / first["pageSize"]) + 1):
        rows.extend(api(request, f"/api/search?pageSize=100&page={n}")["items"])
    assert len({r["id"] for r in rows}) == first["total"] == len(rows)
    assert {s["cancerCode"] for s in studies} == set(GROUPS.values())
    grouped = {}
    for group, code in GROUPS.items():
        members = {s["slug"] for s in studies if s["cancerCode"] == code}
        group_rows = [r for r in rows if r["studySlug"] in members]
        measured = [r for r in group_rows if r["type"] == "drug-response" and r["status"] == "measured"]
        grouped[group] = {
            "registeredStudies": len(members),
            "measuredStudies": len({r["studySlug"] for r in measured}),
            "records": len(group_rows),
            "measuredRecords": len(measured),
            "ids": {r["id"] for r in group_rows},
            "measured_ids": {r["id"] for r in measured},
            "studies": sorted(members),
        }
    assert sum(g["records"] for g in grouped.values()) == len(rows)
    return first["releaseId"], grouped


def csv_ids(request, url):
    response = request.get(url)
    assert response.ok, (url, response.status)
    raw = io.StringIO(response.body().decode("utf-8-sig"))
    records = list(csv.DictReader(raw))
    result = {r["record_id"] for r in records}
    assert len(result) == len(records)
    return result


def site(page, group):
    return page.locator(f".tissue-atlas a[data-tissue='{group}']")


def route_is(page, group, measured=False):
    assert urlparse(page.url).path == "/search", page.url
    query = parse_qs(urlparse(page.url).query)
    assert query["tissue"] == [group], query
    if measured:
        assert query["type"] == ["drug-response"], query


def open_home(page):
    page.mouse.move(0, 0)
    page.goto(BASE, wait_until="networkidle")
    expect(page.locator("#home-tissue-title")).to_be_visible()
    expect(page.locator(".tissue-detail")).to_have_attribute("data-tissue", "pancreas")
    page.evaluate("document.fonts.ready")


def evidence(page, group, counts, measured=False):
    route_is(page, group, measured)
    count = counts["measuredRecords" if measured else "records"]
    expect(page.locator("#evidence-heading")).to_contain_text(f"{count} records")
    expect(page.locator("select[name=tissue]")).to_have_value(group)
    if count:
        download = page.locator("a.evidence-export").get_attribute("href")
        assert download and parse_qs(urlparse(download).query)["tissue"] == [group], download
        assert csv_ids(page.request, BASE + download) == counts["measured_ids" if measured else "ids"]
    else:
        expect(page.get_by_text("No matching evidence records", exact=True)).to_be_visible()
        expect(page.locator(f"a[href='/studies/{counts['studies'][0]}']").first).to_be_visible()


def no_overflow(page):
    dims = page.evaluate("""() => [document.documentElement.scrollWidth, window.innerWidth]""")
    assert dims[0] <= dims[1], dims
    boxes = page.locator(".tissue-atlas a[data-tissue]").evaluate_all("""nodes => nodes.map(n => {
      const {left, right, top, bottom}=n.getBoundingClientRect(); return {left,right,top,bottom};})""")
    assert len(boxes) == len(GROUPS), boxes
    for i, a in enumerate(boxes):
        assert 0 <= a["left"] < a["right"] <= dims[1], a
        for b in boxes[:i]:
            assert min(a["right"], b["right"]) - max(a["left"], b["left"]) <= 1 or (
                min(a["bottom"], b["bottom"]) - max(a["top"], b["top"]) <= 1), (a, b)


def save_capture(page, name, box):
    page.screenshot(path=str(OUT / name), clip=box, full_page=True, animations="disabled")
    return {"file": name, "css_crop": box, "sha256": hashlib.sha256((OUT / name).read_bytes()).hexdigest()}


def capture_home(page):
    page.evaluate("window.scrollTo(0,0)")
    site(page, "pancreas").hover()
    expect(page.locator(".tissue-detail")).to_have_attribute("data-tissue", "pancreas")
    page.wait_for_timeout(600)  # let the real entrance and hover motion settle before capture
    box = page.locator(".home-tools").bounding_box()
    return save_capture(page, "homepage-pancreas.png", {
        "x": 0, "y": 0, "width": page.viewport_size["width"], "height": math.ceil(box["y"] + box["height"] + 18),
    })


def capture_plate(page, name):
    box = page.locator(".tissue-detail").evaluate("""detail => {
      let el=detail; while(!el.querySelector('#home-tissue-title')) el=el.parentElement;
      const rect=el.getBoundingClientRect();
      return {x:Math.floor(scrollX+rect.left),y:Math.floor(scrollY+rect.top),
          width:Math.ceil(rect.width),height:Math.ceil(rect.height)};
    }""")
    return save_capture(page, name, box)


def desktop(page, grouped):
    open_home(page)
    no_overflow(page)
    assert not re.search(r"[\u3400-\u9fff]", page.locator("main").inner_text())
    assert page.locator(".home-tool-list a").evaluate_all("nodes => nodes.map(n=>n.pathname)") == [
        "/tools/" + slug for slug in TOOLS]
    unique = {t["id"]: t for t in api(page.request, "/api/atlas")["tissues"]}
    assert set(unique) == set(grouped)
    screenshots = [capture_home(page), capture_plate(page, "pancreas-detail.png")]
    anatomy = page.locator(".tumor-site-anatomy")
    enlargement = page.locator(".anatomy-enlargement")
    organ_screens = {}
    detail = page.locator(".tissue-detail")
    for group, counts in grouped.items():
        actual = unique[group]
        assert all(actual[k] == counts[k] for k in NUMERIC_FIELDS), (group, actual, counts)
        expect(site(page, group)).to_have_count(1)
        site(page, group).hover()
        expect(detail).to_have_attribute("data-tissue", group)
        expect(anatomy).to_have_attribute("data-tissue", group)
        expect(enlargement).to_have_attribute("data-tissue", group)
        expect(enlargement).to_be_visible()
        art = enlargement.locator("image")
        image = art.evaluate("""async el => {
          const img=new Image(); img.src=el.href.baseVal; await img.decode();
          return {href:img.src,width:img.naturalWidth,height:img.naturalHeight};
        }""")
        assert image["width"] > 0 and image["height"] > 0 and image["href"].startswith(BASE + "/")
        organ_screens[group] = {"asset_url": image["href"],
                                "sha256": hashlib.sha256(enlargement.screenshot(animations="disabled")).hexdigest()}
        marked = set(anatomy.locator("[data-site-hotspot][data-active=true]").evaluate_all(
            "nodes => nodes.map(n => n.dataset.siteHotspot)"))
        expected = {group} if group != "pancreatobiliary" else {"pancreatobiliary", "pancreas"}
        assert marked == expected, (group, marked)
        assert unique[group]["label"] in detail.inner_text()
        shown = detail.locator("dl > div").evaluate_all("""rows => Object.fromEntries(rows.map(
          row => [row.querySelector('dt').textContent, Number(row.querySelector('dd').textContent.replaceAll(',',''))]))""")
        assert shown == {"Registered studies": counts["registeredStudies"],
                         "Studies with measured drug response": counts["measuredStudies"],
                         "Evidence records": counts["records"]}, (group, shown, counts)
        measured_link = detail.locator("a[href*='type=drug-response']")
        if counts["measuredRecords"]:
            expect(measured_link).to_contain_text(f"({counts['measuredRecords']})")
        else:
            expect(measured_link).to_have_count(0)
        site(page, group).click()
        evidence(page, group, counts)
        open_home(page)

    for group in ("pancreas", "colorectum"):
        site(page, group).hover()
        link = detail.locator("a[href*='type=drug-response']")
        expect(link).to_be_visible()
        link.click()
        evidence(page, group, grouped[group], measured=True)
        open_home(page)

    for field in ("sha256", "asset_url"):
        assert len({entry[field] for entry in organ_screens.values()}) == len(grouped), organ_screens
    for group in ("colorectum", "brain", "pancreas", "ovary", "pancreatobiliary"):
        hotspot = page.locator(f"[data-site-hotspot='{group}']")
        expect(hotspot).to_be_visible()
        point = hotspot_point(page, group)
        page.mouse.move(*point)
        expect(detail).to_have_attribute("data-tissue", group)
        expect(enlargement).to_have_attribute("data-tissue", group)
        page.mouse.click(*point)
        assert urlparse(page.url).path == "/"
    page.locator("[data-site-hotspot='ovary']").focus()
    page.keyboard.press("Enter")
    expect(detail).to_have_attribute("data-tissue", "ovary")

    controls = page.locator(".tissue-atlas a[data-tissue]")
    controls.first.focus()
    page.keyboard.press("Tab")
    expect(controls.nth(1)).to_be_focused()
    group = controls.nth(1).get_attribute("data-tissue")
    expect(detail).to_have_attribute("data-tissue", group)
    page.keyboard.press("Enter")
    evidence(page, group, grouped[group])
    open_home(page)
    drugs = page.locator(".home-drug-bars button")
    assert drugs.count() >= 2
    drugs.nth(1).click()
    expect(drugs.nth(1)).to_have_attribute("aria-pressed", "true")
    chosen = drugs.nth(1).inner_text().splitlines()[0]
    expect(page.locator(".home-drug-profile h2")).to_contain_text(chosen)
    return screenshots, organ_screens


def touch(browser, grouped, errors):
    context = browser.new_context(viewport={"width": 390, "height": 844}, device_scale_factor=2,
                                  is_mobile=True, has_touch=True, locale="en-US", color_scheme="light")
    page = context.new_page()
    page.on("pageerror", lambda error: errors.append(str(error)))
    open_home(page)
    no_overflow(page)
    control = site(page, "colorectum")
    control.tap()
    assert urlparse(page.url).path == "/"
    expect(page.locator(".tissue-detail")).to_have_attribute("data-tissue", "colorectum")
    expect(page.locator(".anatomy-enlargement")).to_have_attribute("data-tissue", "colorectum")
    shot = capture_plate(page, "mobile-colorectum.png")
    page.touchscreen.tap(*hotspot_point(page, "brain"))
    expect(page.locator(".tissue-detail")).to_have_attribute("data-tissue", "brain")
    control.tap()
    page.locator(".tissue-detail a[href*='tissue=colorectum']:not([href*='type='])").first.tap()
    evidence(page, "colorectum", grouped["colorectum"])
    context.close()
    return shot


def main():
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=str(CHROME), headless=True)
        context = browser.new_context(viewport={"width": 1280, "height": 1300}, device_scale_factor=1,
                                      locale="en-US", color_scheme="light")
        page = context.new_page()
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        release, groups = reference(page.request)
        screenshots, organs = desktop(page, groups)
        screenshots.append(touch(browser, groups, errors))
        recording = record_hover(page, OUT / "tissue-hover.gif")
        page.emulate_media(color_scheme="dark", reduced_motion="reduce")
        for width in (320, 600, 768, 1024, 1440):
            page.set_viewport_size({"width": width, "height": 920})
            open_home(page)
            no_overflow(page)
            site(page, "brain").hover()
            expect(page.locator(".tissue-detail")).to_have_attribute("data-tissue", "brain")
            assert page.locator("html").get_attribute("data-theme") == "dark"
            assert page.evaluate("matchMedia('(prefers-reduced-motion: reduce)').matches")
            assert not page.locator(".tissue-atlas").evaluate("n=>n.getAnimations({subtree:true}).length")
        assert not errors, errors
        report = {
            "time_utc": datetime.now(timezone.utc).isoformat(), "release_id": release, "url": BASE,
            "browser": "Google Chrome " + browser.version, "home_js": page.locator("script[type=module][src]").first.get_attribute("src"),
            "independent_reference": "Counts regrouped from the full unfiltered catalog and every page of /api/search.",
            "coverage": {group: {key: counts[key] for key in (*NUMERIC_FIELDS, "studies")} for group, counts in groups.items()},
            "desktop": "All five site selectors, anatomical hotspots and organ detail images, tissue search + full CSV identity, two measured subsets, empty study, Tab + Enter, previous drug and six tool links.",
            "enlarged_organ_browser_screenshot_sha256": organs,
            "mobile": "390 px, real touch emulation; first tap selects, separate action navigates.",
            "theme_and_motion": "Dark and reduced motion; checked at 320, 600, 768, 1024 and 1440 CSS px.",
            "screenshots": screenshots, "recording": recording, "runtime_errors": errors,
        }
        (OUT / "verification.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(json.dumps(report, indent=2, ensure_ascii=False))
        browser.close()


if __name__ == "__main__":
    main()
