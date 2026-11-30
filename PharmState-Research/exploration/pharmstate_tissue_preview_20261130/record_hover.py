"""Create a looping GIF from direct, unmodified Chrome captures of the local atlas."""

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def hotspot_point(page, group):
    target = page.locator(f"[data-site-hotspot='{group}']")
    target.scroll_into_view_if_needed()
    # The centre of a hollow/paired organ's bounding box can sit outside its hit area.
    # Use Chrome's actual hit-testing to choose an interior pixel of the selected map region.
    point = target.evaluate("""el => {
      const r=el.getBoundingClientRect(), cx=r.left+r.width/2, cy=r.top+r.height/2;
      const hits=(x,y)=>document.elementFromPoint(x,y)?.closest('[data-site-hotspot]')===el;
      let best=null, nearest=Infinity;
      for(let y=Math.ceil(r.top); y<=r.bottom; y++)
        for(let x=Math.ceil(r.left); x<=r.right; x++){
          if(!hits(x,y)) continue;
          const margin=[[-1,0],[1,0],[0,-1],[0,1]].every(([dx,dy])=>hits(x+dx,y+dy));
          const cost=(x-cx)**2+(y-cy)**2+(margin?0:1e6);
          if(cost<nearest){ best=[x,y]; nearest=cost; }
        }
      return best;
    }""")
    assert point, (group, "No pointer-accessible pixels were found in the body's marked region.")
    return tuple(point)


def encode(frames_dir, destination):
    from PIL import Image

    durations = json.loads((frames_dir / "durations.json").read_text())
    frames = [Image.open(frames_dir / f"{i:03d}.png").convert("RGB") for i in range(len(durations))]
    # Derive a common palette from the actual screenshots to avoid flickering icon colors.
    sample = Image.new("RGB", (frames[0].width, frames[0].height * len(frames)))
    for i, frame in enumerate(frames):
        sample.paste(frame, (0, i * frame.height))
    palette = sample.quantize(colors=256, method=Image.Quantize.MEDIANCUT)
    indexed = [frame.quantize(palette=palette, dither=Image.Dither.FLOYDSTEINBERG) for frame in frames]
    indexed[0].save(destination, save_all=True, append_images=indexed[1:], duration=durations,
                    loop=0, disposal=1, optimize=False)
    with Image.open(destination) as gif:
        assert 3 < gif.n_frames <= len(frames)
        assert gif.info["loop"] == 0
        assert gif.size == frames[0].size and 900 <= gif.width <= 1100
        duration = 0
        for i in range(gif.n_frames):
            gif.seek(i)
            duration += gif.info["duration"]
        assert abs(duration - sum(durations)) < 30


def record_hover(page, destination):
    page.set_viewport_size({"width": 1160, "height": 950})
    page.mouse.move(0, 0)
    page.goto("http://127.0.0.1:4177", wait_until="networkidle")
    panel = page.locator(".home-tissue")
    panel.wait_for()
    page.evaluate("document.fonts.ready")
    rect = panel.evaluate("""el => {
      const {left,top,width,height}=el.getBoundingClientRect();
      return {x:Math.floor(left+scrollX), y:Math.floor(top+scrollY),
              width:Math.ceil(width), height:Math.ceil(height)};
    }""")
    groups = ["pancreas", "colorectum", "brain", "pancreas"]
    with TemporaryDirectory(prefix="pharmstate-tissue-hover-") as tmp:
        source = Path(tmp)
        durations = []

        def capture(duration):
            page.screenshot(path=str(source / f"{len(durations):03d}.png"), clip=rect, animations="allow")
            durations.append(duration)

        def transition():
            for ms in (70, 100, 150):
                capture(ms)
                page.wait_for_timeout(ms)
            page.wait_for_timeout(300)
            capture(1450)

        for index, group in enumerate(groups):
            if index in (1, 2):
                page.mouse.move(*hotspot_point(page, group))
            else:
                page.locator(f".tissue-atlas a[data-tissue='{group}']").hover()
            assert page.locator(".tissue-detail").get_attribute("data-tissue") == group
            assert page.locator(".anatomy-enlargement").get_attribute("data-tissue") == group
            transition()
        (source / "durations.json").write_text(json.dumps(durations))
        try:
            import PIL
        except ImportError:
            pillow_runtime = os.environ.get("PHARMSTATE_PILLOW_PYTHON", "D:/Env/python3/python.exe")
            subprocess.run([pillow_runtime, "-B", str(Path(__file__).resolve()), str(source),
                            str(destination)], check=True)
        else:
            encode(source, destination)
    return {"file": destination.name, "css_crop": rect, "hover_sequence": groups,
            "duration_ms": sum(durations), "capture": "Unmodified Chrome screenshot frames; mouse hover",
            "sha256": hashlib.sha256(destination.read_bytes()).hexdigest()}


if __name__ == "__main__":
    encode(Path(sys.argv[1]), Path(sys.argv[2]))
