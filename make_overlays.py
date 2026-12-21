"""Compare Figs. 1, 2 and 4 of the article with the titers in Additional file 4.

The three figures are vector bar charts in the article PDF (sources/pdf/<doi>.pdf, PMC Open
Access copy). Each bar is the arithmetic mean, its error bar the mean +/- SD and a blue dash
the geometric mean ("Bars represent the arithmetic mean ± standard deviation, and blue dashes
indicate the geometric mean", Fig. 1-4 legends). This script

  * reads every bar top, error-bar cap and blue dash from the PDF drawing commands;
  * calibrates each panel's y axis from its own tick marks (tick positions from the PDF; the
    tick labels are drawn as glyph outlines, not text, so their values are written below as
    constants, read off the figure);
  * recomputes the mean, SD (n - 1) and geometric mean of the Antibody_Titer column of
    elisa_dataset.csv for each bar's group;
  * writes figure_comparison.csv (one row per bar) and one overlay PNG per figure in overlays/.

A bar agrees when its top and both caps are within TOL_PT (half a point) of the recomputed
mean and mean +/- SD. The blue dashes are compared separately (geo_dash_minus_file_pt: how far
the dash centre sits below the recomputed geometric mean, in PDF points).

Run after replay.py (it reads compare.csv for the number of reproduced rows in each group).
"""

import csv
import math
from pathlib import Path

import fitz  # PyMuPDF
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "pdf" / "10.1186--s12917-026-05459-y.pdf"
ZOOM = 6  # pixels per PDF point
TOL_PT = 0.5  # agreement tolerance, in PDF points (about one line width)

BAR_FILL = (0.475, 0.851, 0.859)   # the cyan bars
DASH_FILL = (0.0, 0.0, 1.0)         # the blue geometric-mean dashes
TICK_GREY = 0.2                     # stroke colour of the tick marks

REGION = {"Beheira": "Delta", "Gharbia": "Delta", "Kafr El-Sheikh": "Delta", "Menoufia": "Delta",
          "Qalyubia": "Delta", "Sharqia": "Delta", "Beni-Suef": "Middle Egypt", "Fayoum": "Middle Egypt",
          "Giza": "Middle Egypt", "Asyut": "Upper Egypt", "Luxor": "Upper Egypt", "Minya": "Upper Egypt"}
GOVS = sorted(REGION)  # Fig. 4 orders the governorates alphabetically

# One entry per panel: PDF page (0-based), the panel's plot area in PDF points (x0, y0, x1, y1),
# the y tick labels bottom to top (read off the figure), the x groups left to right, the age.
PANELS = [
    dict(fig="1", panel="1", page=4, area=(95, 80, 285, 292), yticks=[0, 2000, 4000, 6000, 8000],
         groups=[("Rearing (16 weeks)", "age", 16), ("Production (35 weeks)", "age", 35)]),
    dict(fig="2", panel="2A", page=4, area=(160, 525, 285, 680), yticks=[0, 2500, 5000, 7500, 10000],
         groups=[(r, "region", 16) for r in ("Delta", "Middle Egypt", "Upper Egypt")]),
    dict(fig="2", panel="2B", page=4, area=(338, 525, 460, 680), yticks=[0, 2500, 5000, 7500, 10000],
         groups=[(r, "region", 35) for r in ("Delta", "Middle Egypt", "Upper Egypt")]),
    dict(fig="4", panel="4A", page=5, area=(160, 290, 460, 420), yticks=[0, 2500, 5000, 7500, 10000],
         groups=[(g, "governorate", 16) for g in GOVS]),
    dict(fig="4", panel="4B", page=5, area=(160, 455, 460, 587), yticks=[0, 2500, 5000, 7500, 10000],
         groups=[(g, "governorate", 35) for g in GOVS]),
]
# Crop of each figure (PDF points) for the overlay images, with the axis titles and labels.
CROPS = {"1": (4, (40, 78, 292, 312)), "2": (4, (60, 522, 470, 690)), "4": (5, (60, 286, 470, 622))}


def close(c, ref, tol=0.01):
    return c is not None and len(c) == 3 and all(abs(a - b) < tol for a, b in zip(c, ref))


def inside(r, area):
    return area[0] <= (r.x0 + r.x1) / 2 <= area[2] and area[1] <= (r.y0 + r.y1) / 2 <= area[3]


def read_panel(page, p):
    """Bar tops, cap centres and dash centres (PDF points), left to right; y tick positions."""
    bars, caps, dashes, yt, xt = [], [], [], [], []
    for d in page.get_drawings():
        r = d["rect"]
        if not inside(r, p["area"]):
            continue
        fill, col = d.get("fill"), d.get("color")
        if d["type"] == "f" and close(fill, BAR_FILL):
            bars.append(((r.x0 + r.x1) / 2, r.y0, r.y1))
        elif d["type"] == "f" and close(fill, DASH_FILL):
            dashes.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
        elif d["type"] == "f" and fill is not None and len(d["items"]) == 8 and r.width > 5 and r.height < 1:
            caps.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
        elif d["type"] == "s" and col is not None and abs(col[0] - TICK_GREY) < 0.01:
            for it in d["items"]:
                a, b = it[1], it[2]
                if abs(a.y - b.y) < 1e-6:
                    yt.append(a.y)
                else:
                    xt.append(a.x)
    bars.sort()
    yt = sorted(set(round(v, 3) for v in yt), reverse=True)  # bottom (largest y) first
    assert len(yt) == len(p["yticks"]), (p["panel"], yt)
    assert len(bars) == len(p["groups"]), (p["panel"], len(bars))
    out = []
    for xc, top, bottom in bars:
        mine = sorted(c[1] for c in caps if abs(c[0] - xc) < 3)
        dash = [c[1] for c in dashes if abs(c[0] - xc) < 3]
        assert len(mine) == 2 and len(dash) == 1, (p["panel"], xc, mine, dash)
        out.append(dict(x=xc, top=top, cap_hi=mine[0], cap_lo=mine[1], dash=dash[0]))
    return out, yt


def calib(yt, labels):
    """Linear map PDF y -> titer from the panel's own ticks (least squares over all ticks)."""
    k, c = np.polyfit(np.array(yt), np.array(labels, float), 1)
    resid = np.array(labels) - (k * np.array(yt) + c)
    return k, c, float(np.abs(resid).max())


rows = list(csv.DictReader(open(HERE / "elisa_dataset.csv", encoding="utf-8")))
reproduced = {r["file_row"] for r in csv.DictReader(open(HERE / "compare.csv", encoding="utf-8"))}


def members(kind, name, age):
    sel = []
    for r in rows:
        if int(r["Age"]) != age:
            continue
        if kind == "age" or (kind == "region" and REGION[r["Governorate"]] == name) or \
                (kind == "governorate" and r["Governorate"] == name):
            sel.append(r)
    return sel


doc = fitz.open(PDF)
table, drawn = [], {}
for p in PANELS:
    page = doc[p["page"]]
    marks, yt = read_panel(page, p)
    k, c, tick_resid = calib(yt, p["yticks"])
    to_val = lambda y: k * y + c  # noqa: E731
    to_y = lambda v: (v - c) / k  # noqa: E731
    tol = abs(k) * TOL_PT
    print(f"Fig. {p['panel']}: y axis {abs(k):.2f} titer units per point; ticks fit to within {tick_resid:.2f}")
    for (name, kind, age), m in zip(p["groups"], marks):
        sel = members(kind, name, age)
        t = np.array([float(r["Antibody_Titer"]) for r in sel])
        mean, sd, gm = t.mean(), t.std(ddof=1), math.exp(np.log(t).mean())
        n_rep = sum(r["file_row"] in reproduced for r in sel)
        pub = dict(mean=to_val(m["top"]), hi=to_val(m["cap_hi"]), lo=to_val(m["cap_lo"]), gm=to_val(m["dash"]))
        file_ = dict(mean=mean, hi=mean + sd, lo=mean - sd, gm=gm)
        agree = all(abs(pub[q] - file_[q]) <= tol for q in ("mean", "hi", "lo"))
        table.append({
            "figure_panel": p["panel"], "group": name, "age_weeks": age, "n_file_rows": len(sel),
            "n_reproduced_rows": n_rep,
            "bar_mean_published": f"{pub['mean']:.0f}", "mean_file": f"{mean:.1f}",
            "upper_cap_published": f"{pub['hi']:.0f}", "mean_plus_sd_file": f"{mean + sd:.1f}",
            "lower_cap_published": f"{pub['lo']:.0f}", "mean_minus_sd_file": f"{mean - sd:.1f}",
            "geo_dash_published": f"{pub['gm']:.0f}", "geometric_mean_file": f"{gm:.1f}",
            "max_abs_diff_mean_sd": f"{max(abs(pub[q] - file_[q]) for q in ('mean', 'hi', 'lo')):.1f}",
            "geo_dash_minus_file_pt": f"{m['dash'] - to_y(gm):.2f}",
            "tolerance": f"{tol:.0f}", "agree": "yes" if agree else "no",
        })
        drawn.setdefault(p["fig"], []).append((p, m["x"], {q: to_y(v) for q, v in file_.items()}, agree))

with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(table[0]))
    w.writeheader()
    w.writerows(table)

# ---- overlays ----------------------------------------------------------------------------
(HERE / "overlays").mkdir(exist_ok=True)
for fig, (pno, crop) in CROPS.items():
    page = doc[pno]
    clip = fitz.Rect(*crop)
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3]
    items = drawn[fig]
    rows_fig = [t for t in table if t["figure_panel"].startswith(fig)]
    n_ok = sum(t["agree"] == "yes" for t in rows_fig)
    tols = sorted({t["tolerance"] for t in rows_fig})
    w_in = img.shape[1] / 100
    h_in = img.shape[0] / 100
    fig_, axes = plt.subplots(1, 2, figsize=(2 * w_in / 2.2, h_in / 2.2 + 0.9), dpi=110)
    for ax in axes:
        ax.imshow(img)
        ax.set_axis_off()
    axes[0].set_title(f"Fig. {fig} as published", fontsize=10)
    ax = axes[1]
    px = lambda x: (x - clip.x0) * ZOOM  # noqa: E731
    py = lambda y: (y - clip.y0) * ZOOM  # noqa: E731
    half = 4.5 if fig != "4" else 3.2
    for p, xc, ys, agree in items:
        x = px(xc)
        ax.plot([x, x], [py(ys["lo"]), py(ys["hi"])], color="red", lw=1.0)
        for q in ("lo", "hi"):
            ax.plot([px(xc - half), px(xc + half)], [py(ys[q])] * 2, color="red", lw=1.4)
        ax.plot([x], [py(ys["mean"])], marker="o", ms=5, mfc="none", mec="red", mew=1.4)
        ax.plot([px(xc - half), px(xc + half)], [py(ys["gm"])] * 2, color="darkorange", lw=1.6, ls=(0, (1, 1)))
    ax.plot([], [], marker="o", ms=5, mfc="none", mec="red", ls="-", color="red",
            label="mean ± SD recomputed from Additional file 4")
    ax.plot([], [], color="darkorange", lw=1.6, ls=(0, (1, 1)), label="geometric mean recomputed from the file")
    ax.legend(loc="upper right", fontsize=6.5, framealpha=0.9)
    n_rep = sum(t["n_reproduced_rows"] for t in rows_fig)
    n_all = sum(t["n_file_rows"] for t in rows_fig)
    ax.set_title(f"Fig. {fig}: {n_ok} of {len(rows_fig)} bars (mean ± SD) equal the file's values "
                 f"(±{'/'.join(tols)} titer units)\n{n_all} file rows, {n_rep} of them reproduced "
                 f"by NumPy RandomState(42)", fontsize=8.5)
    fig_.tight_layout()
    out = HERE / "overlays" / f"figure_{fig}_overlay.png"
    fig_.savefig(out)
    plt.close(fig_)
    print(f"Fig. {fig}: {n_ok} of {len(rows_fig)} bars agree -> {out.relative_to(HERE)}")
