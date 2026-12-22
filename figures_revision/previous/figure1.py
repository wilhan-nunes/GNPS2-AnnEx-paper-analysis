"""Revision Figure 1: redrawn workflow (a) above the submitted worked example (b-e).

Run: python figure1.py   (standard library only). Writes revision_figure1.svg.
The flowchart text follows submitted Figure 1; panels a-d of submitted Figure 2
are reused unchanged apart from relettering to b-e.
"""
import re
from pathlib import Path
from xml.sax.saxutils import escape

HERE = Path(__file__).parent
W, TOP = 1640, 600
FONT = "Arial, 'Liberation Sans', Helvetica, sans-serif"
out = []


def text(x, y, s, size=20, bold=False, anchor="middle"):
    out.append(f'<text x="{x}" y="{y}" font-family="{FONT}" font-size="{size}" '
               f'font-weight="{"bold" if bold else "normal"}" text-anchor="{anchor}" '
               f'fill="#000">{escape(s)}</text>')


def block(x, y, w, h, lines):
    cy = y + h / 2 - (len(lines) - 1) * 13 + 7
    for i, line in enumerate(lines):
        text(x + w / 2, cy + 26 * i, line, bold=(i == 0))


def box(x, y, w, h, lines, rounded=False):
    out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{18 if rounded else 0}" '
               'fill="none" stroke="#000" stroke-width="1.8"/>')
    block(x, y, w, h, lines)


def diamond(x, y, w, h, lines):
    pts = f"{x},{y+h/2} {x+w/2},{y} {x+w},{y+h/2} {x+w/2},{y+h}"
    out.append(f'<polygon points="{pts}" fill="#eeeeee" stroke="#000" stroke-width="1.8"/>')
    for i, line in enumerate(lines):
        text(x + w / 2, y + h / 2 - (len(lines) - 1) * 12 + 7 + 24 * i, line, size=19)


def arrow(*pts):
    p = " ".join(f"{x},{y}" for x, y in pts)
    out.append(f'<polyline points="{p}" fill="none" stroke="#000" stroke-width="1.8"/>')
    (x0, y0), (x1, y1) = pts[-2], pts[-1]
    dx, dy = x1 - x0, y1 - y0
    n = (dx * dx + dy * dy) ** 0.5
    ux, uy = dx / n, dy / n
    a = (x1 - 12 * ux - 6 * uy, y1 - 12 * uy + 6 * ux)
    b = (x1 - 12 * ux + 6 * uy, y1 - 12 * uy - 6 * ux)
    out.append(f'<polygon points="{x1},{y1} {a[0]},{a[1]} {b[0]},{b[1]}" fill="#000"/>')


text(0, 30, "a", size=34, bold=True, anchor="start")

# row 1
box(40, 55, 320, 150, ["(I) Library-search rows", "Required: scan, cosine",
                       "Evidence: SMILES, InChIKey,", "shared peaks, ppm error,", "library name"])
arrow((360, 130), (400, 130))
diamond(400, 65, 270, 130, ["Scan and cosine", "columns found?"])
arrow((535, 195), (535, 232))
text(548, 220, "no", size=19, anchor="start")
box(410, 232, 250, 66, ["(II) Stop", "missing-column error"], rounded=True)
arrow((670, 130), (730, 130))
text(699, 120, "yes", size=19)
box(730, 55, 310, 150, ["(III) Candidate groups", "Derive structure and",
                        "support groups; unknown", "structures stay separate"])
arrow((1040, 130), (1070, 130))
diamond(1070, 50, 300, 160, ["≥ 2 groups and", "usable representative", "SMILES?"])
arrow((1370, 130), (1390, 130), (1390, 85), (1420, 85))
text(1378, 72, "yes", size=19, anchor="end")
arrow((1220, 210), (1220, 240), (1420, 240))
text(1232, 232, "no", size=19, anchor="start")
box(1420, 45, 195, 82, ["(IV) ECFP4 +", "WCRS selects"])
box(1420, 200, 195, 82, ["(V) Highest", "group count"])
# both selections feed (VI)
out.append('<polyline points="1615,86 1634,86 1634,330 1517,330" fill="none" stroke="#000" stroke-width="1.8"/>')
arrow((1517, 282), (1517, 330), (230, 330), (230, 375))

# row 2
box(40, 375, 390, 150, ["(VI) Six evidence signals", "support, structural similarity,",
                        "cosine consistency, best cosine,", "shared peaks, library diversity"])
arrow((430, 450), (480, 450))
box(480, 385, 340, 130, ["(VII) Combine", "100 × weighted sum,", "× m/z precision factor"])
arrow((820, 450), (880, 450))
diamond(880, 372, 360, 156, ["Every row lacks", "both SMILES and", "InChIKey?"])
arrow((1240, 450), (1275, 450), (1275, 400), (1320, 400))
text(1262, 390, "yes", size=19, anchor="end")
arrow((1060, 528), (1060, 545), (1320, 545))
text(1072, 567, "no", size=19, anchor="start")
box(1320, 360, 300, 80, ["(VIII) Structure unknown", "min(score × 0.5, 55)"], rounded=True)
box(1320, 462, 300, 128, ["(IX) Label", "≥ 80 consistent", "55–79.9 inconclusive",
                          "< 55 inconsistent"], rounded=True)

example = (HERE / "sources" / "submitted_Figure_2.svg").read_text()
example = example[example.index("<svg"):]
# reletter a-d -> b-e (each letter is a standalone <text> element)
for old, new in zip("dcba", "edcb"):
    example, n = re.subn(rf'(<text class="cls-6[01]"[^>]*><tspan x="0" y="0">){old}(</tspan></text>)',
                         rf"\g<1>{new}\g<2>", example)
    assert n == 1, (old, n)
eh = 920.44
example = example.replace("<svg ", f'<svg x="0" y="{TOP + 25}" width="{W}" height="{eh}" ', 1)
H = TOP + 25 + eh
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
       f'viewBox="-6 0 {W + 12} {H}" width="7in" height="{7 * H / (W + 12):.3f}in">'
       f'<rect x="-6" width="{W + 12}" height="{H}" fill="#fff"/>' + "".join(out) + example + "</svg>")
(HERE / "revision_figure1.svg").write_text(svg)
print("wrote revision_figure1.svg", round(7 * H / (W + 12), 2), "in tall")
