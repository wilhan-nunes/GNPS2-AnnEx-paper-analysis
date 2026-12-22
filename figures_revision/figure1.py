"""Revision Figure 1: scoring workflow (a) and worked example (b-e), drawn at print size.

Run: python figure1.py   (needs rdkit; playwright + Chromium for the PNG). Writes revision_figure1.svg/.png.
Coordinates are points on a 7 in (504 pt) wide page, so font sizes are the printed sizes (minimum 7 pt).
The worked example (PlusRise scan 641) comes from sources/example_scan641.json, exported from the web app
by sources/export_example_scan.py.
"""
import glob
import json
import os
from pathlib import Path
from xml.sax.saxutils import escape

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

HERE = Path(__file__).resolve().parent
W, H = 504, 609
FONT = "Arial, 'Liberation Sans', Helvetica, sans-serif"
BLUE, GREY, RED = "#1f5f99", "#b4b2ad", "#b2493f"  # class colors shared with Figure 3
out = []


def text(x, y, s, size=7.2, bold=False, anchor="start", fill="#000"):
    out.append(f'<text x="{x}" y="{y}" font-family="{FONT}" font-size="{size}" '
               f'font-weight="{"bold" if bold else "normal"}" text-anchor="{anchor}" fill="{fill}">{escape(s)}</text>')


def line(x0, y0, x1, y1, width=0.6, color="#000"):
    out.append(f'<line x1="{x0}" y1="{y0}" x2="{x1}" y2="{y1}" stroke="{color}" stroke-width="{width}"/>')


def rect(x, y, w, h, fill="none", stroke="none", rx=0):
    out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" '
               'stroke-width="0.7"/>')


def panel(letter, x, y):
    text(x, y, letter, size=11, bold=True)


def box(x, y, w, h, lines, rounded=False):
    rect(x, y, w, h, stroke="#000", rx=7 if rounded else 0)
    top = y + h / 2 - (len(lines) - 1) * 4.4 + 2.6
    for i, s in enumerate(lines):
        text(x + w / 2, top + 8.8 * i, s, bold=(i == 0), anchor="middle")


def diamond(x, y, w, h, lines):
    out.append(f'<polygon points="{x},{y+h/2} {x+w/2},{y} {x+w},{y+h/2} {x+w/2},{y+h}" fill="#eeeeee" '
               'stroke="#000" stroke-width="0.7"/>')
    for i, s in enumerate(lines):
        text(x + w / 2, y + h / 2 - (len(lines) - 1) * 4.2 + 2.5 + 8.4 * i, s, size=7, anchor="middle")


def path(*pts, head=True):
    p = " ".join(f"{x},{y}" for x, y in pts)
    out.append(f'<polyline points="{p}" fill="none" stroke="#000" stroke-width="0.7"/>')
    if not head:
        return
    (x0, y0), (x1, y1) = pts[-2], pts[-1]
    n = ((x1 - x0) ** 2 + (y1 - y0) ** 2) ** 0.5
    ux, uy = (x1 - x0) / n, (y1 - y0) / n
    out.append(f'<polygon points="{x1},{y1} {x1-4.5*ux-2.2*uy},{y1-4.5*uy+2.2*ux} '
               f'{x1-4.5*ux+2.2*uy},{y1-4.5*uy-2.2*ux}" fill="#000"/>')


# ---- a: workflow ---------------------------------------------------------------
panel("a", 0, 10)
box(14, 6, 130, 56, ["(I) Library-search rows", "Required: scan, cosine", "Used: SMILES, InChIKey,",
                     "shared peaks, ppm error,", "library name"])
path((144, 34), (162, 34))
diamond(162, 9, 120, 50, ["Scan and cosine", "columns found?"])
path((222, 59), (222, 76))
text(226, 70, "no")
box(176, 76, 92, 28, ["(II) Stop", "missing columns"], rounded=True)
path((282, 34), (344, 34))
text(300, 30, "yes")
box(344, 8, 152, 52, ["(III) Candidate groups", "Derive structure and", "support groups; unknown",
                      "structures stay separate"])
path((428, 60), (428, 72))
diamond(358, 72, 140, 58, ["≥ 2 groups and", "usable representative", "SMILES?"])
path((358, 101), (346, 101), (346, 85), (330, 85))
text(345, 82, "yes", anchor="middle")
path((428, 130), (428, 140), (308, 140), (308, 132))
text(396, 148, "no")
box(286, 74, 44, 24, ["(IV)", "WCRS"])
box(286, 108, 44, 24, ["(V) Top", "count"])
path((286, 86), (276, 86), (276, 120), (286, 120), head=False)
path((276, 120), (276, 154), (68, 154), (68, 166))
box(8, 166, 128, 54, ["(VI) Six evidence signals", "agreement, consistency,", "max cosine, Tanimoto,",
                      "shared peaks, libraries"])
path((136, 193), (148, 193))
box(148, 174, 104, 38, ["(VII) Combine", "100 × weighted sum", "× m/z factor"])
path((252, 193), (264, 193))
diamond(264, 163, 124, 60, ["Every row lacks", "SMILES and", "InChIKey?"])
path((388, 193), (394, 193), (394, 176), (400, 176))
text(393, 170, "yes", anchor="end")
path((326, 223), (326, 230), (400, 230))
text(330, 238, "no")
box(400, 160, 102, 32, ["(VIII) Structure unknown", "min(score × 0.5, 55)"], rounded=True)
box(400, 200, 102, 44, ["(IX) Label", "≥ 80 consistent", "55–79.9 inconclusive", "< 55 inconsistent"], rounded=True)

# ---- data of the worked example --------------------------------------------------
data = json.loads((HERE / "sources/example_scan641.json").read_text())
s, weights = data["summary"], data["weights"]
hits = sorted(data["hits"], key=lambda h: -float(h["MQScore"]))
NAMES = {"JCQLYHFGKNRPGE": "Lactulose", "DKXNBNKWCZZMJT": "Lactose", "HDTRYLNUVZCQOY": "Trehalose"}

# ---- b: library matches ------------------------------------------------------------
y0 = 258
panel("b", 0, y0)
text(14, y0, f"Library matches for one feature (precursor m/z {s['precursor_mz']:.2f})", size=7.5, bold=True)
COLS = [("Annotation", 18, "start"), ("Library", 110, "start"), ("Cosine", 342, "end"),
        ("Shared peaks", 416, "end"), ("m/z error (ppm)", 494, "end")]
line(14, y0 + 5, 498, y0 + 5, 0.8)
for label, x, anchor in COLS:
    text(x, y0 + 14, label, anchor=anchor, bold=True)
line(14, y0 + 18, 498, y0 + 18, 0.5)
for i, h in enumerate(hits):
    y = y0 + 27 + 9.4 * i
    name = next(n for n in NAMES.values() if n.lower() in h["Compound_Name"].lower())
    values = [name, h["LibraryName"].replace(".mgf", ""), f"{float(h['MQScore']):.4f}",
              f"{int(float(h['SharedPeaks']))}", f"{float(h['MZErrorPPM']):.2f}"]
    for (_, x, anchor), v in zip(COLS, values):
        text(x, y, v, anchor=anchor)
line(14, y0 + 115, 498, y0 + 115, 0.8)

# ---- c: candidate structure groups --------------------------------------------------
y0 = 387
panel("c", 0, y0)
text(14, y0, "Candidate structure groups", size=7.5, bold=True)
rdDepictor.SetPreferCoordGen(True)
for i, g in enumerate(sorted(s["_groups"], key=lambda g: -g["count"])):
    mol = Chem.MolFromSmiles(g["smiles"])
    rdDepictor.Compute2DCoords(mol)
    d = rdMolDraw2D.MolDraw2DSVG(162, 66)
    o = d.drawOptions()
    o.useBWAtomPalette()
    o.clearBackground = False
    o.fixedFontSize = 7
    o.bondLineWidth = 1
    o.padding = 0.02
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    svg = d.GetDrawingText()
    svg = svg[svg.index("<svg"):].replace("<svg ", f'<svg x="{12 + 165 * i}" y="{y0 + 3}" ', 1)
    out.append(svg)
    cx = 12 + 165 * i + 81
    libs = len(g["library_names"])
    text(cx, y0 + 79, NAMES[g["inchikey"].split("-")[0]] + (" (selected)" if i == 0 else ""), size=7.5,
         bold=True, anchor="middle")
    text(cx, y0 + 88, f"{g['count']} of {s['total_matches']} matches · max cosine {g['max_cosine']:.3f} · "
                      f"{libs} librar{'y' if libs == 1 else 'ies'}", size=7, anchor="middle")

# ---- d: weights, e: score of the example ----------------------------------------------
y0 = 492
panel("d", 0, y0)
panel("e", 148, y0)
text(14, y0, "Component", bold=True)
text(136, y0, "Weight", bold=True, anchor="end")
text(162, y0, "Evidence in this scan", bold=True)
text(300, y0, "Value", bold=True, anchor="end")
text(310, y0, "Contribution (outline: maximum)", bold=True)
text(498, y0, "Points", bold=True, anchor="end")
line(14, y0 + 4, 140, y0 + 4)
line(158, y0 + 4, 498, y0 + 4)
n, total = s["supporting_matches"], s["total_matches"]
rows = [("Structure agreement", "structure_agreement", s["support_fraction"], f"({n} + 1) / ({total} + 2) matches"),
        ("Cosine consistency", "cosine_consistency", s["cosine_consistency"], f"{n} cosines, mean {s['mean_cosine']:.3f}"),
        ("Max cosine", "max_cosine", s["max_cosine"], "best match in group"),
        ("Tanimoto similarity", "tanimoto", s["tanimoto_score"], "to the other groups"),
        ("Shared peaks", "shared_peaks", s["shared_peaks_score"],
         f"{s['shared_peaks']:.1f} of {s['query_peak_count']} query peaks"),
        ("Library diversity", "library_diversity", s["library_diversity_score"],
         f"{round(5 * s['library_diversity_score'])} of 5 libraries")]
PT = 3.9  # points on the page per score point
for i, (label, key, value, basis) in enumerate(rows):
    y = y0 + 14 + 10.5 * i
    w = 100 * weights[key]
    text(14, y, label)
    text(136, y, f"{w:.0f}%", anchor="end")
    text(162, y, basis)
    text(300, y, f"{value:.3f}", anchor="end")
    rect(310, y - 6, w * PT, 7, stroke="#777")
    rect(310, y - 6, w * value * PT, 7, fill="#555")
    text(498, y, f"{w * value:.1f}", anchor="end")
y = y0 + 77
line(14, y - 5, 140, y - 5)
line(158, y - 5, 498, y - 5)
text(14, y + 5, "score = Σ (weight × value)")
text(14, y + 14, "× m/z factor (1, or 0.7 if the")
text(14, y + 23, "median error exceeds the")
text(14, y + 32, "instrument tolerance)")
text(162, y + 5, f"m/z factor {s['mz_precision']:.1f} (median {s['median_abs_ppm_error']:.2f} ppm ≤ "
                 f"{s['ppm_tolerance']} ppm)")
text(498, y + 5, f"Score {s['confidence_score']}", size=8, bold=True, anchor="end")

# score on the 0-100 class scale
x0, sx, ys = 162, 3.36, y + 20
for lo, hi, color, label in ((0, 55, RED, "Inconsistent (< 55)"), (55, 80, GREY, "Inconclusive (55–79.9)"),
                             (80, 100, BLUE, "Consistent (≥ 80)")):
    rect(x0 + lo * sx, ys, (hi - lo) * sx - 1, 6, fill=color)
    text(x0 + (lo + hi) / 2 * sx, ys + 14, label, anchor="middle")
xm = x0 + s["confidence_score"] * sx
out.append(f'<polygon points="{xm},{ys} {xm-4},{ys-6} {xm+4},{ys-6}" fill="#000"/>')
line(xm, ys, xm, ys + 6, 1)

svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="7in" height="{H / 72:.3f}in">'
       f'<rect width="{W}" height="{H}" fill="#fff"/>' + "".join(out) + "</svg>")
(HERE / "revision_figure1.svg").write_text(svg)

from playwright.sync_api import sync_playwright

chrome = sorted(glob.glob(os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome")))[-1]
with sync_playwright() as p:
    browser = p.chromium.launch(executable_path=chrome, args=["--no-sandbox"])
    page = browser.new_page(viewport={"width": 672, "height": int(H * 4 / 3)}, device_scale_factor=3.125)
    page.set_content('<body style="margin:0">' + svg + "</body>")
    page.screenshot(path=str(HERE / "revision_figure1.png"), clip={"x": 0, "y": 0, "width": 672, "height": H * 4 / 3})
    browser.close()
print("wrote revision_figure1.svg/.png,", round(H / 72, 2), "in tall")
