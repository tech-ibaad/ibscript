"""Fetch and prepare the real surface maps IBScript ships.

Run offline; the results land in ibscript/data/textures/ and are embedded into
`view` scenes.  Every source is public domain or CC BY 4.0, and the credit line
for each is carried through into the generated HTML and into CREDITS.md.

    python3 tools/build_textures.py [--size 1024] [--quality 82]
"""
from __future__ import annotations

import argparse
import io
import json
import os
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "ibscript", "data", "textures")
CACHE = os.path.join("/tmp", "ibscript-texture-cache")

NASA = ("public domain", "NASA")
SSS = ("CC BY 4.0", "Solar System Scope (solarsystemscope.com)")

# name -> (url, (licence, credit), note)
SOURCES = {
    "earth": ("https://eoimages.gsfc.nasa.gov/images/imagerecords/57000/57752/"
              "land_shallow_topo_2048.tif", NASA,
              "Blue Marble: Next Generation, NASA Earth Observatory"),
    "moon": ("https://svs.gsfc.nasa.gov/vis/a000000/a004700/a004720/"
             "lroc_color_poles_1k.jpg", NASA,
             "LROC WAC colour mosaic, NASA/GSFC/Arizona State University"),
    "mercury": ("https://www.solarsystemscope.com/textures/download/2k_mercury.jpg",
                SSS, "based on MESSENGER imagery"),
    "venus": ("https://www.solarsystemscope.com/textures/download/"
              "2k_venus_atmosphere.jpg", SSS, "cloud tops"),
    "mars": ("https://www.solarsystemscope.com/textures/download/2k_mars.jpg",
             SSS, "based on Viking/MGS imagery"),
    "jupiter": ("https://www.solarsystemscope.com/textures/download/2k_jupiter.jpg",
                SSS, "based on Cassini/Juno imagery"),
    "saturn": ("https://www.solarsystemscope.com/textures/download/2k_saturn.jpg",
               SSS, "based on Cassini imagery"),
    "uranus": ("https://www.solarsystemscope.com/textures/download/2k_uranus.jpg",
               SSS, ""),
    "neptune": ("https://www.solarsystemscope.com/textures/download/2k_neptune.jpg",
                SSS, "based on Voyager 2 imagery"),
    "sun": ("https://www.solarsystemscope.com/textures/download/2k_sun.jpg",
            SSS, "photosphere granulation"),
}

# the ring map is a radial strip: colour plus transmission
RINGS = {
    "saturn_rings": ("https://www.solarsystemscope.com/textures/download/"
                     "2k_saturn_ring_alpha.png", SSS,
                     "ring optical profile, radial"),
}


def grab(url):
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, url.rsplit("/", 1)[-1])
    if not os.path.exists(path):
        req = urllib.request.Request(url, headers={"User-Agent": "ibscript-build/1.0"})
        with urllib.request.urlopen(req, timeout=120) as r, open(path, "wb") as fh:
            fh.write(r.read())
    return path


def main():
    from PIL import Image

    ap = argparse.ArgumentParser()
    ap.add_argument("--size", type=int, default=1024, help="texture width (height is half)")
    ap.add_argument("--quality", type=int, default=82)
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    manifest = {}
    for name, (url, (lic, credit), note) in sorted(SOURCES.items()):
        src = grab(url)
        img = Image.open(src).convert("RGB")
        w, h = args.size, args.size // 2
        img = img.resize((w, h), Image.LANCZOS)
        dst = os.path.join(OUT, name + ".jpg")
        img.save(dst, "JPEG", quality=args.quality, optimize=True, progressive=False)
        manifest[name] = {"file": name + ".jpg", "w": w, "h": h, "kind": "equirect",
                          "licence": lic, "credit": credit, "note": note, "source": url,
                          "bytes": os.path.getsize(dst)}
        print("%-10s %5d x %-4d %7d bytes  %s" % (name, w, h, manifest[name]["bytes"], lic))

    for name, (url, (lic, credit), note) in sorted(RINGS.items()):
        src = grab(url)
        img = Image.open(src).convert("RGBA")
        strip = img.resize((512, 1), Image.LANCZOS)
        dst = os.path.join(OUT, name + ".png")
        strip.save(dst, "PNG", optimize=True)
        manifest[name] = {"file": name + ".png", "w": 512, "h": 1, "kind": "radial",
                          "licence": lic, "credit": credit, "note": note, "source": url,
                          "bytes": os.path.getsize(dst)}
        print("%-10s %5d x %-4d %7d bytes  %s" % (name, 512, 1, manifest[name]["bytes"], lic))

    with open(os.path.join(OUT, "manifest.json"), "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=1, sort_keys=True)

    lines = ["# Texture credits", "",
             "IBScript ships these surface maps, prepared by `tools/build_textures.py`.",
             "They are resampled to %d x %d equirectangular JPEG; nothing else is changed."
             % (args.size, args.size // 2), ""]
    for name in sorted(manifest):
        m = manifest[name]
        lines.append("- **%s** — %s%s  \n  %s. <%s>"
                     % (name, m["credit"], (", " + m["note"]) if m["note"] else "",
                        m["licence"], m["source"]))
    lines += ["", "NASA imagery is public domain. Solar System Scope textures are ",
              "licensed CC BY 4.0 <https://creativecommons.org/licenses/by/4.0/>; the ",
              "attribution above is reproduced in every scene IBScript generates."]
    with open(os.path.join(OUT, "CREDITS.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("total %.0f KB" % (sum(m["bytes"] for m in manifest.values()) / 1024))


if __name__ == "__main__":
    main()
