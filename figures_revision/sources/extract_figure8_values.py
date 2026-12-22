"""Recover detection rates from the saved Plotly SVGs behind submitted Figure 8.

Used because the ReDU query service timed out. Rates are read from bar lengths
and axis tick positions; sample counts are not stored in the SVGs.
"""
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
NS = "{http://www.w3.org/2000/svg}"


def translate(e):
    m = re.search(r"translate\(([-\d.]+)[ ,]*([-\d.]*)", e.get("transform", ""))
    return (float(m.group(1)), float(m.group(2) or 0)) if m else (0.0, 0.0)


rows = []
for name in ("hippurate", "histamine"):
    root = ET.parse(HERE / f"{name}_detection_rate.svg").getroot()
    parent = {c: p for p in root.iter() for c in p}
    for level, sub in (("organism", "xy"), ("tissue", "x2y2")):
        x = sub[:-len(sub) // 2]
        y = sub[len(sub) // 2:]
        plot = next(g for g in root.iter(NS + "g") if g.get("class") == f"subplot {sub}")
        lengths = []
        for p in plot.iter(NS + "path"):
            m = re.match(r"M0,[\d.]+V[\d.]+H([\d.]+)V[\d.]+Z", p.get("d", ""))
            if m:
                lengths.append(float(m.group(1)))

        def ticks(axis, cls):
            found = []
            for t in root.iter(NS + "text"):
                node = t
                while node in parent and not (node.get("class") or "").startswith(cls):
                    node = parent[node]
                if (node.get("class") or "") == cls:
                    found.append((t, "".join(t.itertext())))
            return found

        xt = [(float(t.get("x", 0)) + translate(t)[0], float(s)) for t, s in ticks(x, f"{x}tick")]
        yt = [(translate(t)[1] + float(t.get("y", 0)), s) for t, s in ticks(y, f"{y}tick")]
        (p0, v0), (p1, v1) = min(xt, key=lambda a: a[1]), max(xt, key=lambda a: a[1])
        scale = (v1 - v0) / (p1 - p0)
        labels = [s for _, s in sorted(yt, reverse=True)]  # bars run bottom (lowest) to top
        assert len(labels) == len(lengths), (name, level, len(labels), len(lengths))
        for label, length in zip(labels, lengths):
            rows.append((name.title(), level, label, round(length * scale, 3)))

pd.DataFrame(rows, columns=["compound", "level", "category", "rate"]).to_csv(
    HERE / "figure4_detection_rates.csv", index=False)
