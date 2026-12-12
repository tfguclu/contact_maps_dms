"""Shared manuscript figure style (v66): soft pastel palette, inward long ticks.

Use either
  * directly:   import ms_style; ms_style.apply()   ... ; ms_style.beautify(fig)
  * as runner:  python3 fold/ms_style.py <script.py> [<script.py> ...]
    which executes each existing figure script unchanged and, at savefig time,
    re-colours every artist and sets ticks, then writes the PNG under the same
    name with its version suffix replaced by _v66.  Data, positions and text are
    untouched; only colours, tick style and spines change.
"""
import colorsys, os, re, sys, runpy
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.ticker
from matplotlib.colors import LinearSegmentedColormap

VERSION = os.environ.get("MS_VERSION", "")
_OUTDIR = None

# ---------------- palette: (fill, mid, deep) per family ----------------------
BLUE      = ("#9DBFE4", "#6F9CCB", "#3F6C9C")   # AF2 / "blind" stages / primary
ROSE      = ("#EEA6BC", "#E08AA6", "#A94D6E")   # MuMi / fitted stages (replaces coral/orange)
SAGE      = ("#9CD1BD", "#7CC0A9", "#3E8A74")   # local score / Step 3 / "good"
LAVENDER  = ("#C2B3E6", "#A794D5", "#6A57A0")   # MuMi min2 / secondary accent
PEACH     = ("#F1C7A3", "#E3B790", "#A8714A")   # sparing warm accent (was gold/orange)
GREY      = ("#CBC7BF", "#A19D95", "#6F6B64")   # baselines / controls
INK, INK2 = "#2B2B2B", "#5F5E5A"
GRID, BAND = "#EBEBEB", "#F5F5F5"

# project colours -> family (tone is chosen by role)
EXPLICIT = {
    "#2f5068": "BLUE", "#3e6a96": "BLUE", "#2b6cb0": "BLUE", "#1a365d": "BLUE",
    "#1d9e75": "SAGE", "#0e6b4f": "SAGE",
    "#d85a30": "ROSE", "#b8431d": "ROSE", "#c0582f": "ROSE",
    "#c47d3b": "LAVENDER", "#d9a53d": "PEACH",
}

def _hex(c):
    try: return mcolors.to_hex(c, keep_alpha=False).lower()
    except Exception: return None

FAM = dict(BLUE=BLUE, ROSE=ROSE, SAGE=SAGE, LAVENDER=LAVENDER, PEACH=PEACH, GREY=GREY)
TONE = {"fill": 0, "line": 1, "edge": 1, "text": 2}
_PALETTE_HEX = {c.lower() for fam in (BLUE, ROSE, SAGE, LAVENDER, PEACH, GREY) for c in fam} | {INK.lower(), INK2.lower()}

# ---------------- v102 output palette: grayscale + two muted method hues ----------------
OUT_FAM = {
    "GREY":  ("#D6D6D6", "#A3A3A3", "#5A5A5A"),   # baselines, controls, steps, shuffled, bands
    "K":     ("#8F8F8F", "#3D3D3D", "#1E1E1E"),   # emphasis in grayscale figures
    "GREY2": ("#C4C4C4", "#7D7D7D", "#4A4A4A"),   # third grey level (e.g. shuffled maps)
    "BLUE":  ("#BACADC", "#7590AE", "#3F5A78"),   # AF2 (only where methods are compared)
    "ROSE":  ("#E5C4CC", "#BE8796", "#80485A"),   # Constrained MuMi
    "ROSE2": ("#F1E2E6", "#D7B0BB", "#A57584"),   # Constrained MuMi after release
}
DEFAULT_FAMMAP = {"BLUE": "BLUE", "ROSE": "ROSE", "LAVENDER": "ROSE2", "SAGE": "GREY", "PEACH": "GREY", "GREY": "GREY"}
def _fammap():
    m = dict(DEFAULT_FAMMAP)
    for kv in filter(None, os.environ.get("MS_FAMMAP", "").split(",")):
        k, v = kv.split("="); m[k.strip()] = v.strip()
    return m
_PAL_LOOKUP = {}
for _n, _f in dict(BLUE=BLUE, ROSE=ROSE, SAGE=SAGE, LAVENDER=LAVENDER, PEACH=PEACH, GREY=GREY).items():
    for _i, _c in enumerate(_f): _PAL_LOOKUP[_c.lower()] = (_n, _i)
_OUT_HEX = {c.lower() for f in OUT_FAM.values() for c in f}

def _remap_rgb(rgb, role="fill"):
    """Map a colour to the v102 palette: hue family -> output family (per-figure MS_FAMMAP), tone by role."""
    r, g, b = rgb[:3]
    alpha = tuple(rgb[3:]) if len(rgb) > 3 else ()
    hx = mcolors.to_hex((r, g, b)).lower()
    if hx in _OUT_HEX or hx in (INK.lower(), INK2.lower()):
        return rgb
    if hx in _PAL_LOOKUP:                                   # manuscript palette colour: keep its tone
        fam, tone = _PAL_LOOKUP[hx]
        return mcolors.to_rgb(OUT_FAM[_fammap()[fam]][tone]) + alpha
    if role == "text" and hx == "#ffffff":
        return mcolors.to_rgb(INK) + alpha
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    chroma = max(r, g, b) - min(r, g, b)
    if chroma < 0.10 or l > 0.96 or l < 0.08:               # neutrals: make them true greys
        if role == "fill" and chroma < 0.10 and 0.25 < l < 0.80:
            k = 0.55
            r, g, b = (c + (1 - c) * k for c in (r, g, b))
        v = 0.299 * r + 0.587 * g + 0.114 * b
        return (v, v, v) + alpha
    if hx in EXPLICIT: fam = EXPLICIT[hx]
    else:
        deg = h * 360
        fam = ("ROSE" if (deg < 48 or deg >= 330) else "PEACH" if deg < 70 else
               "SAGE" if deg < 185 else "BLUE" if deg < 255 else "LAVENDER")
    out = mcolors.to_rgb(OUT_FAM[_fammap()[fam]][TONE.get(role, 0)])
    if role == "fill" and l > 0.80:
        out = tuple(o + (1 - o) * 0.45 for o in out)
    return tuple(out) + alpha

def _map(c, role="fill"):
    if c is None: return c
    if isinstance(c, str) and c.lower() in ("none", "face", "auto", "inherit"): return c
    try: rgba = mcolors.to_rgba(c)
    except Exception: return c
    if rgba[3] == 0: return "none"
    return _remap_rgb(rgba, role)

PASTEL_CMAP = LinearSegmentedColormap.from_list("ms_pastel", ["#FFFFFF", "#E2E2E2", "#B4B4B4", "#7A7A7A", "#3C3C3C"])

RC = {
    "font.family": "DejaVu Sans",
    "axes.edgecolor": INK, "axes.labelcolor": INK, "axes.linewidth": 0.8,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.major.size": 6.0, "ytick.major.size": 6.0,
    "xtick.minor.size": 3.0, "ytick.minor.size": 3.0,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "legend.frameon": False, "axes.grid": False,
    "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.facecolor": "white",
}

def apply():
    matplotlib.rcParams.update(RC)

def _is_category(axis):
    labs = [l.get_text() for l in axis.get_ticklabels() if l.get_text()]
    if not labs: return False
    def num(s):
        s = s.replace("\u2212", "-").replace("%", "").replace(",", "").replace("$", "")
        try: float(s); return True
        except ValueError: return "mathdefault" in s or bool(__import__("re").match(r"^[\d.\-]+\^?", s))
    return not all(num(s) for s in labs)

LABELS = [  # analysis names -> words used in the manuscript (applied to every visible text at save time)
    ("Median collateral flips (protocol-specific ref)", "Median unrequested changes (vs. own reference)"),
    ("AF2 med flips (vs AF2 WT)", "AF2 unrequested changes (median)"), ("MuMi med flips (vs free)", "MuMi unrequested changes (median)"),
    ("Edits met and flips vs. edit budget", "Edits met and unrequested changes vs. edit budget"),
    ("MuMi\nflips\n(med)", "MuMi\nunreq.\nchanges"), ("Collateral flips vs. ctrl", "Unrequested changes vs. control"),
    ("Flips", "Unreq.\nchanges"), ("Free MuMi", "Unconstrained MuMi"),
    ("MuMi min2 persist (mean %)", "MuMi min2 retention (mean %)"), ("Edit satisfaction / persistence (%)", "Edit satisfaction / retention (%)"),
    ("MuMi min2\npersistence", "MuMi min2\nretention"), ("Edit satisfaction & release persistence", "Edit satisfaction & release retention"),
    ("static physics", "chemistry and burial"), ("Rigid PDB (Step 2)", "Rigid network (Step 2)"), ("MuMi Step 5a (untethered)", "Unconstrained MuMi (Step 5a)"),
    ("Whole-protein mj_total", "Whole-protein score"), ("Local mj_shell r", "Local-score r"),
    ("Local (mj_shell; mj_site for 5a)", "Local (site score for 5a)"), ("Whole-protein (mj_total)", "Whole-protein"),
    ("(mj_total)", "(whole protein)"), ("strain dE_vs_cage", "strain"), ("dE_vs_cage", "strain"),
    ("n_broken + n_formed", "breaks + formations"), ("mj_shell", "local"), ("mj_total", "whole-protein"),
    ("mj_site", "site"), ("pair_bias", "pair bias"), ("K_edit", "$K_\\mathrm{edit}$"), ("K_bb", "$K_\\mathrm{bb}$"),
    # v126: 'graph' -> 'map' for the fitted contact map, as in the text
    ("Graph target edits", "Requested edits"), ("Graph\ntarget", "Map\ntarget"), ("Graph target", "Map target"), ("Graph met tol.", "Map met tol."),
    ("3D-to-graph", "3D-to-map"), ("Graph ΔΔG", "Fitted-map ΔΔG"),
]

_EXTRA = None
def _extra():
    """v131: optional per-figure relabelling, MS_RELABEL=<file defining EXACT (dict, whole-text match) and SUB (list of pairs)>."""
    global _EXTRA
    if _EXTRA is None:
        _EXTRA = ({}, [])
        p = os.environ.get("MS_RELABEL")
        if p:
            ns = {}; exec(open(p, encoding="utf-8").read(), ns)
            _EXTRA = (ns.get("EXACT", {}), ns.get("SUB", []))
    return _EXTRA

def _apply_extra(s):
    ex, sub = _extra()
    if s in ex: return ex[s]
    for a, b in sub: s = s.replace(a, b)
    return s

def _sub(s0):
    s1 = s0
    for a, b in LABELS: s1 = s1.replace(a, b)
    return _apply_extra(s1)          # v131: per-figure relabels act on the LABELS-processed text

def relabel(fig):
    fig.canvas.draw()
    for ax in fig.get_axes():          # tick labels are only created at draw time
        for axis, getter, setter in ((ax.xaxis, ax.get_xticklabels, ax.set_xticklabels), (ax.yaxis, ax.get_yticklabels, ax.set_yticklabels)):
            labs = getter(); txt = [l.get_text() for l in labs]
            new = [t if "$" in t else _sub(t) for t in txt]
            if new != txt and isinstance(axis.get_major_formatter(), (matplotlib.ticker.FixedFormatter, matplotlib.ticker.FuncFormatter)) and len(labs) == len(axis.get_majorticklocs()):
                props = [(l.get_fontsize(), l.get_fontweight(), l.get_color()) for l in labs]
                setter(new)
                for l, (fs, fw, c) in zip(getter(), props): l.set_fontsize(fs); l.set_fontweight(fw); l.set_color(c)
    for t in fig.findobj(matplotlib.text.Text):
        s0 = t.get_text()
        if not s0: continue
        parts = s0.split("$")
        for i in range(0, len(parts), 2):              # only text outside $...$ math
            for a, b in LABELS: parts[i] = parts[i].replace(a, b)
        s1 = "$".join(parts)
        ex, sub = _extra()                             # v131: per-figure relabels on the LABELS-processed text
        if s1 in ex:
            s1 = ex[s1]
        elif sub:
            parts = s1.split("$")
            for i in range(0, len(parts), 2):
                for a, b in sub: parts[i] = parts[i].replace(a, b)
            s1 = "$".join(parts)
        if s1 != s0: t.set_text(s1)

def _chroma(c):
    r, g, b = mcolors.to_rgb(c)
    return max(r, g, b) - min(r, g, b)

def beautify(fig):
    relabel(fig)
    cat_x, cat_y = set(), set()
    for ax in fig.get_axes():
        if _is_category(ax.yaxis):
            cat_y.add(ax); cat_y.update(ax.get_shared_y_axes().get_siblings(ax))
        if _is_category(ax.xaxis):
            cat_x.add(ax); cat_x.update(ax.get_shared_x_axes().get_siblings(ax))
    for ax in fig.get_axes():
        # ticks: inward and long, on the visible spines only
        vis = {k: s.get_visible() for k, s in ax.spines.items()}
        ax.tick_params(axis="both", which="major", direction="in", length=6.0, width=0.8, color=INK,
                       top=False, right=False)
        if ax in cat_x: ax.tick_params(axis="x", which="both", length=0)   # category axis: no tick marks
        if ax in cat_y: ax.tick_params(axis="y", which="both", length=0)
        ax.tick_params(axis="both", which="minor", direction="in", length=3.0, width=0.6, color=INK,
                       top=False, right=False)
        for k, s in ax.spines.items():
            if vis[k]:
                s.set_linewidth(0.8); s.set_color(INK)
        if ax.get_facecolor()[:3] != (1.0, 1.0, 1.0) and ax.get_facecolor()[3] > 0:
            ax.set_facecolor(_map(ax.get_facecolor()))
        for p in ax.patches:
            explicit_edge = getattr(p, "_original_edgecolor", None) is not None
            p.set_facecolor(_map(p.get_facecolor()))
            if explicit_edge: p.set_edgecolor(_map(p.get_edgecolor(), "edge"))
            a = p.get_alpha()
            if a is not None and a < 0.45 and _chroma(p.get_facecolor()) > 0.08:   # no washed-out coloured fills
                p.set_alpha(min(0.85, a * 2.4))
        for ln in ax.lines:
            ln.set_color(_map(ln.get_color(), "edge"))
            mfc, mec = ln.get_markerfacecolor(), ln.get_markeredgecolor()
            ln.set_markerfacecolor(_map(mfc, "line")); ln.set_markeredgecolor(_map(mec, "edge"))
        for col in ax.collections:
            if getattr(col, "get_array", None) is not None and col.get_array() is not None \
               and getattr(col, "cmap", None) is not None and col.cmap.name not in ("ms_pastel",):
                col.set_cmap(PASTEL_CMAP)
            else:
                try:
                    fc = col.get_facecolor(); ec = col.get_edgecolor()
                    frole = "line" if type(col).__name__ == "PathCollection" else "fill"
                    if len(fc): col.set_facecolor([_map(c, frole) for c in fc])
                    if len(ec): col.set_edgecolor([_map(c, "edge") for c in ec])
                except Exception: pass
        for im in ax.images:
            if im.get_array() is not None and im.get_array().ndim == 2: im.set_cmap(PASTEL_CMAP)
        for t in ax.texts:
            t.set_color(_map(t.get_color(), "text"))
            ap = getattr(t, "arrow_patch", None)
            if ap is not None:
                ap.set_color(_map(ap.get_edgecolor(), "edge"))
            bb = t.get_bbox_patch()
            if bb is not None:
                bb.set_facecolor(_map(bb.get_facecolor())); bb.set_edgecolor(_map(bb.get_edgecolor(), "edge"))
        for lab in ax.get_xticklabels() + ax.get_yticklabels():
            lab.set_color(_map(lab.get_color(), "text"))
        for t in (ax.title, ax._left_title, ax._right_title, ax.xaxis.label, ax.yaxis.label):
            t.set_color(_map(t.get_color(), "text"))
        for t in (ax.title, ax._left_title, ax._right_title):     # one heading style everywhere
            if __import__("re").match(r"^[A-F]\.\s", t.get_text()):
                t.set_fontweight("normal")
        leg = ax.get_legend()
        if leg is not None:
            for h in getattr(leg, "legend_handles", getattr(leg, "legendHandles", [])):
                try:
                    if hasattr(h, "set_facecolor"):
                        ee = getattr(h, "_original_edgecolor", "x") is not None
                        h.set_facecolor(_map(h.get_facecolor(), "line" if type(h).__name__ == "PathCollection" else "fill"))
                        if ee and hasattr(h, "set_edgecolor"): h.set_edgecolor(_map(h.get_edgecolor(), "edge"))
                    if hasattr(h, "set_color") and not hasattr(h, "set_facecolor"): h.set_color(_map(h.get_color(), "edge"))
                    if hasattr(h, "set_markerfacecolor"):
                        h.set_markerfacecolor(_map(h.get_markerfacecolor(), "line")); h.set_markeredgecolor(_map(h.get_markeredgecolor(), "edge"))
                except Exception: pass
            for t in leg.get_texts(): t.set_color(_map(t.get_color(), "text"))
            leg.get_frame().set_edgecolor(_map(leg.get_frame().get_edgecolor(), "edge"))
    for leg in getattr(fig, "legends", []):
        for h in getattr(leg, "legend_handles", getattr(leg, "legendHandles", [])):
            try:
                if hasattr(h, "set_markerfacecolor"):
                    h.set_color(_map(h.get_color(), "edge"))
                    h.set_markerfacecolor(_map(h.get_markerfacecolor(), "line")); h.set_markeredgecolor(_map(h.get_markeredgecolor(), "edge"))
                elif hasattr(h, "set_facecolor"):
                    h.set_facecolor(_map(h.get_facecolor(), "line" if type(h).__name__ == "PathCollection" else "fill"))
                    if hasattr(h, "set_edgecolor"): h.set_edgecolor(_map(h.get_edgecolor(), "edge"))
            except Exception: pass
        for t in leg.get_texts(): t.set_color(_map(t.get_color(), "text"))
    for t in fig.texts: t.set_color(_map(t.get_color(), "text"))
    for p in fig.patches:
        ee = getattr(p, "_original_edgecolor", None) is not None
        p.set_facecolor(_map(p.get_facecolor()))
        if ee: p.set_edgecolor(_map(p.get_edgecolor(), "edge"))
    for ln in fig.lines: ln.set_color(_map(ln.get_color(), "edge"))
    if os.environ.get("MS_ROUND"): round_values(fig)
    printw = float(os.environ.get("MS_PRINTW", "7.2") or 7.2)      # v136: print width (in) for minpt and check
    tscale = float(os.environ.get("MS_TEXTSCALE", "1") or 1)       # v136: scale every text size
    if tscale != 1:
        for t in fig.findobj(matplotlib.text.Text):
            t.set_fontsize(t.get_fontsize() * tscale)
    tmed = float(os.environ.get("MS_TARGETMED", "0") or 0)        # v136: scale all text so the median printed size is tmed pt
    if tmed and os.environ.get("MS_PRINTW"):
        import statistics
        for _ in range(3):
            ts = [t for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip() and t.get_visible()]
            sc0 = printw / _eff_w(fig)
            med = statistics.median(t.get_fontsize() * sc0 for t in ts)
            f = tmed / med
            if abs(f - 1) < 0.01: break
            for t in ts: t.set_fontsize(t.get_fontsize() * f)
    minpt = float(os.environ.get("MS_MINPT", "0") or 0)
    if minpt:                                   # lift any text below minpt (at the print width)
        sc = printw / (_eff_w(fig) if os.environ.get("MS_PRINTW") else fig.get_figwidth())
        for t in fig.findobj(matplotlib.text.Text):
            if t.get_text().strip() and t.get_fontsize() * sc < minpt:
                t.set_fontsize(minpt / sc)
    maxpt = float(os.environ.get("MS_MAXPT", "0") or 0)          # v138: cap oversized text (panel letters exempt)
    if maxpt and os.environ.get("MS_PRINTW"):
        sc = printw / _eff_w(fig)
        for t in fig.findobj(matplotlib.text.Text):
            s_ = t.get_text().strip()
            if s_ and not (len(s_) == 1 and s_.isupper()) and t.get_fontsize() * sc > maxpt:
                t.set_fontsize(maxpt / sc)
    panelpt = float(os.environ.get("MS_PANELPT", "0") or 0)      # v176: one printed size for panel letters (single bold capital)
    if panelpt or os.environ.get("MS_PANELREPORT"):                  # v178: also without MS_PRINTW (SI figures)
        sc = printw / (_eff_w(fig) if os.environ.get("MS_PRINTW") else fig.get_figwidth())
        for t in fig.findobj(matplotlib.text.Text):
            s_ = t.get_text().strip()
            if len(s_) == 1 and s_.isupper() and s_ in "ABCDEFGH" and str(t.get_fontweight()) in ("bold", "700", "heavy", "semibold", "600"):
                if os.environ.get("MS_PANELREPORT"): print("PANEL %s %.1f pt" % (s_, t.get_fontsize() * sc))
                if panelpt: t.set_fontsize(panelpt / sc)
    if os.environ.get("MS_CHECK"): check(fig, final_width_in=printw, tag=os.environ.get("MS_TAG", ""),
                                         eff_w=_eff_w(fig) if os.environ.get("MS_PRINTW") else None)
    # colorbars created by the scripts follow their mappable automatically

_RX_PCT = re.compile(r"(?<![\w.])([−\-]?)(\d+\.\d+)(\s?%)")
_RX_CNT = re.compile(r"(=\s*)?(?<![\d.,])(\d{1,3}(?:,\d{3})+)(?![\d,])")
_RX_BIG = re.compile(r"(?<![\w.])([−\-]?)(\d{2,}\.\d+)(?![\d%])")
_RX_DEC = re.compile(r"(?<![\w.])([−\-]?)(\d\.\d{2,})(?![\d%])")

def _round_str(s):
    """Same rule as the main text: percentages whole, counts to round figures, values >= 10 whole,
    other values with two or more decimals (correlations, kcal/mol, A) to one decimal."""
    def pct(m):
        return "%s%d%s" % (m.group(1), int(float(m.group(2)) + 0.5), m.group(3))
    def cnt(m):
        v = int(m.group(2).replace(",", ""))
        sf = 2 if v >= 30000 else 3
        k = 10 ** (len(str(v)) - sf); r = int(round(v / k)) * k
        if r == v: return m.group(0)               # already round (e.g. 10,000 steps)
        return ("≈ " if m.group(1) else "~") + format(r, ",")
    def big(m):
        return "%s%d" % (m.group(1), int(float(m.group(2)) + 0.5))
    def dec(m):
        x = float(m.group(2)); r = "%.1f" % (int(x * 10 + 0.5) / 10)
        return ("" if r == "0.0" else m.group(1)) + r
    s = _RX_PCT.sub(pct, s)
    s = _RX_CNT.sub(cnt, s)
    s = _RX_BIG.sub(big, s)
    s = _RX_DEC.sub(dec, s)
    return s

def round_values(fig):
    """Round printed values (annotations, legends, titles); tick labels are left unchanged. MS_ROUND=2 also prints changes."""
    fig.canvas.draw()
    ticks = set()
    for ax in fig.get_axes():
        for l in ax.get_xticklabels(which="both") + ax.get_yticklabels(which="both"): ticks.add(id(l))
        for axis in (ax.xaxis, ax.yaxis):
            for tk in axis.get_major_ticks() + axis.get_minor_ticks(): ticks.update((id(tk.label1), id(tk.label2)))
    for t in fig.findobj(matplotlib.text.Text):
        if id(t) in ticks: continue
        s0 = t.get_text()
        if not s0 or not any(ch.isdigit() for ch in s0): continue
        if os.environ.get("MS_NOROUND") and re.search(os.environ["MS_NOROUND"], s0): continue   # v136: keep exact
        s1 = _round_str(s0)
        if s1 != s0:
            if os.environ.get("MS_ROUND") == "2": print("ROUND:", repr(s0), "->", repr(s1))
            t.set_text(s1)

def _eff_w(fig):
    """v136: width (in) of the saved PNG: tight bounding box plus the 0.1 in pad on each side."""
    fig.canvas.draw()
    return fig.get_tightbbox(fig.canvas.get_renderer()).width + 0.2

def check(fig, final_width_in=7.2, min_pt=6.5, tag="", eff_w=None):
    """Layout check: overlapping text, text off the canvas, smallest printed size. Prints a report."""
    import itertools
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    hidden = set()
    for ax in fig.get_axes():
        if not ax.axison:
            hidden.update(id(l) for l in ax.get_xticklabels() + ax.get_yticklabels())
        for axis, lim in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            lo, hi = min(lim), max(lim); eps = (hi - lo) * 1e-6
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                if not (lo - eps <= tk.get_loc() <= hi + eps) or not tk.get_visible():
                    hidden.update((id(tk.label1), id(tk.label2)))
    texts = []
    for t in fig.findobj(matplotlib.text.Text):
        if id(t) in hidden: continue
        if not t.get_visible() or not t.get_text().strip(): continue
        try: bb = t.get_window_extent(r)
        except Exception: continue
        if bb.width < 1 or bb.height < 1: continue
        texts.append((t, bb))
    scale = final_width_in / (eff_w or fig.get_figwidth())
    small = sorted({round(t.get_fontsize() * scale, 1) for t, _ in texts if t.get_fontsize() * scale < min_pt})
    over = []
    for (t1, b1), (t2, b2) in itertools.combinations(texts, 2):
        ix = min(b1.x1, b2.x1) - max(b1.x0, b2.x0); iy = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
        if ix > 1.5 and iy > 1.5:
            if t1.get_text() == t2.get_text(): continue
            over.append((t1.get_text()[:28].replace("\n", " "), t2.get_text()[:28].replace("\n", " ")))
    outside = [t.get_text()[:30] for t, b in texts if b.x0 < -2 or b.y0 < -2 or b.x1 > W + 2 or b.y1 > H + 2]
    if os.environ.get("MS_DUMP"):
        _rx = re.compile(os.environ.get("MS_DUMP"))
        for t, _ in texts:
            if _rx.search(t.get_text()): print("   TEXT:", repr(t.get_text()))
    print("CHECK %s | texts %d | overlaps %d | smallest text at %.1f in: %.1f pt"
          % (tag, len(texts), len(over), final_width_in, min(t.get_fontsize() for t, _ in texts) * scale))
    if outside and not eff_w: print("   outside canvas:", outside)
    if os.environ.get("MS_FONTHIST"):
        import collections
        hist = collections.Counter()
        for t, _ in texts:
            p = t.get_fontsize() * scale
            hist["<6" if p < 6 else "6-7" if p < 7 else "7-8" if p < 8 else ">=8"] += 1
        print("   sizes at %.1f in:" % final_width_in, dict(sorted(hist.items())))
        if os.environ.get("MS_FONTHIST") == "2":
            for t, _ in sorted(texts, key=lambda x: x[0].get_fontsize()):
                p = t.get_fontsize() * scale
                if p < 7: print("     %.1f pt  %r" % (p, t.get_text()[:50]))
    for o in over: print("   overlap:", o)
    return over, outside, small

def _restyle_path(p):
    # repository version: every figure is written next to the script that draws it
    d, b = os.path.split(str(p))
    d = _OUTDIR or os.getcwd()
    if os.environ.get("MS_OUTNAME"): return os.path.join(d, os.environ["MS_OUTNAME"])
    stem, ext = os.path.splitext(b)
    stem = re.sub(r"_v\d+$", "", stem)
    return os.path.join(d, stem + ("_" + VERSION if VERSION else "") + ext)

def _msr(x):
    x = float(x)
    r = ("%.0f" % x) if abs(x) >= 10 else ("%.1f" % x)
    return "0.0" if r in ("-0.0", "-0") else r

def _msp(x):
    return "%.0f" % float(x)

def _round_src(src):
    """MS_ROUND: format printed values from the raw numbers (no double rounding)."""
    src = re.sub(r"\{([^{}:'\"]+):\.\df\}%", r"{_msp(\1)}%", src)
    src = re.sub(r"\{([^{}:'\"]+):\.\df\}", r"{_msr(\1)}", src)
    src = re.sub(r"%\.\df%%", "%.0f%%", src)
    src = re.sub(r"%\.[2-9]f", "%.1f", src)
    src = re.sub(r"\{:\.[2-9]f\}", "{:.1f}", src)
    return src

def run(script):
    apply()
    orig = matplotlib.figure.Figure.savefig
    written = []
    def patched(self, fname, *a, **k):
        beautify(self)
        out = _restyle_path(fname); written.append(out)
        k.setdefault("dpi", 400)
        return orig(self, out, *a, **k)
    matplotlib.figure.Figure.savefig = patched
    _orig_rc = matplotlib.rcParams.update
    global _OUTDIR
    try:
        script = os.path.abspath(script); _OUTDIR = os.path.dirname(script)
        root = os.path.dirname(os.path.dirname(script))
        src = open(script, encoding="utf-8").read()
        for pref in ("/mnt/user-data/uploads/PDZ3_evo", "/Users/tfguclu/Desktop/PDZ3_evo"):
            src = src.replace(pref, root)          # scripts written on other machines
        cwd = os.getcwd(); os.chdir(os.path.dirname(script))
        g = {"__name__": "__main__", "__file__": script}
        if os.environ.get("MS_ROUND"):
            src = _round_src(src); g.update(_msr=_msr, _msp=_msp)
        exec(compile(src, script, "exec"), g)
    finally:
        os.chdir(cwd); matplotlib.figure.Figure.savefig = orig; plt.close("all")
    return written

if __name__ == "__main__":
    for s in sys.argv[1:]:
        print(s, "->", run(s))
