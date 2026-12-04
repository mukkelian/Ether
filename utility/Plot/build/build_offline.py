#!/usr/bin/env python3
"""
Build the offline Plot.html from Plot_online.html.

Plot_online.html loads four libraries (MathJax, Plotly, jsPDF, svg2pdf) from public
CDNs, so it needs internet. This script downloads those same libraries once,
compresses them, and packs them into a single self-contained Plot.html that works
without internet. The packed libraries are unpacked in the browser's memory when
Plot.html is opened; nothing is written to disk.

Usage (from anywhere):
    python3 utility/Plot/build/build_offline.py
    python3 utility/Plot/build/build_offline.py --libs DIR   # use local copies, no download

Only the Python standard library is needed. The output is reproducible: the same
input always gives a byte-identical Plot.html, so Git stores only real changes.
"""
import argparse
import base64
import gzip
import pathlib
import re
import sys
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
PLOT_DIR = HERE.parent
SRC = PLOT_DIR / "Plot_online.html"
OUT = PLOT_DIR / "Plot.html"

# Offline Plot.html uses the "full" MathJax build: it contains every TeX extension
# (e.g. \boldsymbol), so nothing has to be fetched later.
OFFLINE_SWAP = {"/es5/tex-svg.js": "/es5/tex-svg-full.js"}

SCRIPT_TAG = re.compile(r'<script src="(https://[^"]+)"></script>')

LOADER = """<script>
(async()=>{const msg=t=>{const w=document.querySelector('.wait');if(w)w.textContent=t};
 if(typeof DecompressionStream!=='function'){msg('This browser is too old to open Plot. Please use a recent Chrome, Edge, Firefox or Safari.');return}
 try{for(const el of document.querySelectorAll('script.zlib')){const bin=atob(el.textContent);const u=new Uint8Array(bin.length);for(let i=0;i<bin.length;i++)u[i]=bin.charCodeAt(i);
   const code=await new Response(new Blob([u]).stream().pipeThrough(new DecompressionStream('gzip'))).text();
   const sc=document.createElement('script');sc.textContent=code;document.body.appendChild(sc);el.remove()}
  const app=document.createElement('script');app.textContent=document.getElementById('appcode').textContent;document.body.appendChild(app);
 }catch(e){msg('Plot could not start: '+e.message)}})();
</script>
</body>"""


def offline_url(url):
    for a, b in OFFLINE_SWAP.items():
        if url.endswith(a):
            return url[: -len(a)] + b
    return url


def get_library(url, libdir):
    """Return the library's bytes, from the local folder (by file name) or the internet."""
    name = url.rsplit("/", 1)[1]
    if libdir:
        path = pathlib.Path(libdir) / name
        if not path.is_file():
            sys.exit(f"ERROR: {name} not found in {libdir}")
        data = path.read_bytes()
        print(f"  {name:<28} {len(data)/1048576:5.2f} MB  (local)")
    else:
        req = urllib.request.Request(url, headers={"User-Agent": "ether-plot-build"})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
        except Exception as e:  # network error, HTTP error, timeout
            sys.exit(f"ERROR: could not download {url}\n       ({e})\n"
                     "       Check the internet connection, or use --libs DIR with local copies.")
        print(f"  {name:<28} {len(data)/1048576:5.2f} MB  ({url})")
    if len(data) < 10_000:
        sys.exit(f"ERROR: {name} looks too small ({len(data)} bytes); download failed?")
    return data


def build(libdir=None):
    s = SRC.read_text(encoding="utf-8")
    urls = SCRIPT_TAG.findall(s)
    if len(urls) != 4:
        sys.exit(f"ERROR: expected 4 library <script src> tags in {SRC.name}, found {len(urls)}")

    print("Packing libraries:")
    for url in urls:
        packed = base64.b64encode(gzip.compress(get_library(offline_url(url), libdir), 9, mtime=0)).decode()
        s = s.replace(f'<script src="{url}"></script>',
                      f'<script type="application/x-gzip-b64" class="zlib">{packed}</script>', 1)

    # The app's own script must run after the libraries are unpacked.
    i = s.rfind("<script>\n{")
    if i < 0:
        sys.exit("ERROR: could not find Plot's main script (a <script> block starting with '{').")
    s = s[:i] + '<script type="text/plain" id="appcode">' + s[i + len("<script>"):]

    if s.count("</body>") != 1:
        sys.exit("ERROR: expected exactly one </body> tag.")
    s = s.replace("</body>", LOADER, 1)

    # No web fonts offline (the interface falls back to system fonts).
    s = re.sub(r'<link rel="preconnect" href="https://fonts\.googleapis\.com">\n', "", s)
    s = re.sub(r'<link rel="stylesheet" href="https://fonts\.googleapis\.com/[^"]*">\n', "", s)
    s = re.sub(r"<title>(.*?)</title>", lambda m: f"<title>{m.group(1)} (offline)</title>", s, count=1)

    OUT.write_text(s, encoding="utf-8")
    print(f"Wrote {OUT} ({len(s.encode())/1048576:.2f} MB)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--libs", metavar="DIR", help="folder with local copies of the libraries (no download)")
    build(ap.parse_args().libs)
