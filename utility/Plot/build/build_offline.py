#!/usr/bin/env python3
"""
Build the offline Plot.html from Plot_online.html.

Plot_online.html loads four libraries (MathJax, Plotly, jsPDF, svg2pdf) from the
jsDelivr CDN, so it needs internet. This script downloads those same files once,
checks each one against the fingerprint (integrity="sha384-...") written in
Plot_online.html, compresses them, and packs them into one self-contained
Plot.html that works without internet. The packed libraries are unpacked in the
browser's memory when Plot.html is opened; nothing is written to disk.

A library that does not match its fingerprint is never packed: the build stops.
This protects Plot.html against a tampered or corrupted download.

Usage (from anywhere):
    python3 utility/Plot/build/build_offline.py               # normal build
    python3 utility/Plot/build/build_offline.py --libs DIR    # use local copies, no download
    python3 utility/Plot/build/build_offline.py --update-sri  # after YOU change a library
                                                              # version: write the new
                                                              # fingerprints into Plot_online.html

Only the Python standard library is needed. The output is reproducible: the same
input always gives a byte-identical Plot.html, so Git stores only real changes.
"""
import argparse
import base64
import gzip
import hashlib
import pathlib
import re
import sys
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
PLOT_DIR = HERE.parent
SRC = PLOT_DIR / "Plot_online.html"
OUT = PLOT_DIR / "Plot.html"

# A library tag in Plot_online.html. Libraries must come from jsDelivr's npm mirror.
SCRIPT_TAG = re.compile(
    r'<script src="(https://cdn\.jsdelivr\.net/npm/[^"]+)" '
    r'integrity="(sha384-[A-Za-z0-9+/=]+)" crossorigin="anonymous"></script>')
EXPECTED_LIBS = 4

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


def sri(data):
    return "sha384-" + base64.b64encode(hashlib.sha384(data).digest()).decode()


def get_library(url, libdir):
    """Return the library's bytes, from the local folder (by file name) or the internet."""
    name = url.rsplit("/", 1)[1]
    if libdir:
        path = pathlib.Path(libdir) / name
        if not path.is_file():
            sys.exit(f"ERROR: {name} not found in {libdir}")
        data = path.read_bytes()
        where = "local"
    else:
        req = urllib.request.Request(url, headers={"User-Agent": "ether-plot-build"})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
        except Exception as e:  # network error, HTTP error, timeout
            sys.exit(f"ERROR: could not download {url}\n       ({e})\n"
                     "       Check the internet connection, or use --libs DIR with local copies.")
        where = url
    print(f"  {name:<24} {len(data)/1048576:5.2f} MB  ({where})")
    return data


def library_tags(s):
    tags = SCRIPT_TAG.findall(s)
    if len(tags) != EXPECTED_LIBS:
        sys.exit(f"ERROR: expected {EXPECTED_LIBS} library tags in {SRC.name} of the form\n"
                 '       <script src="https://cdn.jsdelivr.net/npm/..." integrity="sha384-..." '
                 'crossorigin="anonymous"></script>\n'
                 f"       but found {len(tags)}.")
    return tags


def update_sri(libdir=None):
    """Write the fingerprints of the libraries named in Plot_online.html into it."""
    s = SRC.read_text(encoding="utf-8")
    print("Fingerprinting libraries:")
    for url, old in library_tags(s):
        new = sri(get_library(url, libdir))
        s = s.replace(f'src="{url}" integrity="{old}"', f'src="{url}" integrity="{new}"', 1)
        print(f"    {'unchanged' if new == old else 'UPDATED  '} {new}")
    SRC.write_text(s, encoding="utf-8")
    print(f"Wrote {SRC}. Open it in a browser to test before you commit.")


def build(libdir=None):
    s = SRC.read_text(encoding="utf-8")
    print("Packing libraries (each checked against its fingerprint):")
    for url, expected in library_tags(s):
        data = get_library(url, libdir)
        if sri(data) != expected:
            sys.exit(f"ERROR: {url}\n       does not match its fingerprint in {SRC.name}.\n"
                     f"       expected {expected}\n       got      {sri(data)}\n"
                     "       Plot.html was NOT written. If you changed this library's version on\n"
                     "       purpose, run this script with --update-sri first.")
        packed = base64.b64encode(gzip.compress(data, 9, mtime=0)).decode()
        tag = f'<script src="{url}" integrity="{expected}" crossorigin="anonymous"></script>'
        s = s.replace(tag, f'<script type="application/x-gzip-b64" class="zlib">{packed}</script>', 1)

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
    ap.add_argument("--update-sri", action="store_true",
                    help="write the libraries' current fingerprints into Plot_online.html, then stop")
    a = ap.parse_args()
    update_sri(a.libs) if a.update_sri else build(a.libs)
