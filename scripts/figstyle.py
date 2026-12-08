"""Shared Nature-style figure toolkit for WEFT manuscript figures (Mode C, M2).

Layout is specified in millimetres from the top-left corner of the canvas so
composite figures can use free (non-grid) arrangements. Every figure ends with a
baked-in plain-language legend rendered below the panels at the same font size
as the axis labels (MANUSCRIPT_PROTOCOL.md §1.3).

Typography follows the Nature research-figure guide: sans-serif (Arial, falling
back to Liberation Sans / DejaVu Sans), 5-7 pt text, 8 pt bold lowercase panel
labels, no background gridlines, colour-blind-safe palette (Wong 2011).
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "figures"

MM = 1 / 25.4  # inches per mm
FIG_W_MM = 180.0  # Nature double-column width

# ---- typography -----------------------------------------------------------
AX_LABEL_PT = 6.5  # axis labels == legend text size (protocol rule)
TICK_PT = 5.8
ANNOT_PT = 5.6
SMALL_PT = 5.2
TITLE_PT = 6.8
PANEL_PT = 8.0

_FONT_CANDIDATES = [
    "/mnt/c/Windows/Fonts/arial.ttf",
    "/mnt/c/Windows/Fonts/arialbd.ttf",
    "/mnt/c/Windows/Fonts/ariali.ttf",
    "/mnt/c/Windows/Fonts/arialbi.ttf",
    "/usr/share/fonts/truetype/msttcorefonts/Arial.ttf",
    "/Library/Fonts/Arial.ttf",
]


def _register_fonts() -> str:
    for p in _FONT_CANDIDATES:
        if os.path.exists(p):
            font_manager.fontManager.addfont(p)
    names = {f.name for f in font_manager.fontManager.ttflist}
    for fam in ("Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"):
        if fam in names:
            return fam
    return "DejaVu Sans"


FONT = _register_fonts()

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": [FONT, "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": FONT,
        "mathtext.it": f"{FONT}:italic",
        "mathtext.bf": f"{FONT}:bold",
        "font.size": AX_LABEL_PT,
        "axes.labelsize": AX_LABEL_PT,
        "axes.titlesize": TITLE_PT,
        "xtick.labelsize": TICK_PT,
        "ytick.labelsize": TICK_PT,
        "legend.fontsize": ANNOT_PT,
        "axes.linewidth": 0.5,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "xtick.major.size": 2.2,
        "ytick.major.size": 2.2,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "xtick.minor.size": 1.3,
        "ytick.minor.size": 1.3,
        "xtick.major.pad": 1.5,
        "ytick.major.pad": 1.5,
        "axes.labelpad": 2.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "lines.linewidth": 0.9,
        "patch.linewidth": 0.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.dpi": 600,
        "figure.dpi": 150,
    }
)

# ---- palette (Wong 2011, Nat Methods 8:441) + semantic roles ----------------
WONG = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "verm": "#D55E00",
    "purple": "#CC79A7",
}
C = {
    "rc_even": WONG["blue"],
    "rc_odd": WONG["verm"],
    "sbs2": WONG["purple"],
    "sbs13": WONG["green"],
    "ctrl": "#9A9A9A",
    "ctrl_dark": "#6E6E6E",
    "ink": "#222222",
    "muted": "#666666",
    "faint": "#BDBDBD",
    "band": "#EDEDED",
    "pass": WONG["green"],
    "fail": WONG["verm"],
    "dev": "#B8B8B8",
    "val": "#7A7A7A",
    "vault": "#000000",
    "accent": WONG["orange"],
    "sky": WONG["sky"],
}
# COSMIC-like mutation-class colours, used only in schematics / class keys
MUT = {"C>A": "#1EBFF0", "C>G": "#050708", "C>T": "#E62725", "T>A": "#CBCACB", "T>C": "#A1CF64", "T>G": "#EDC8C5"}


# ---- data helpers -----------------------------------------------------------
def load(rel: str):
    with open(ROOT / rel) as fh:
        return json.load(fh)


# ---- layout -----------------------------------------------------------------
class Canvas:
    """A figure laid out in mm from the top-left corner, plus a legend block."""

    def __init__(self, panel_h_mm: float, legend: list[tuple[str, str]], title: str,
                 width_mm: float = FIG_W_MM, legend_gap_mm: float = 3.0,
                 margin_mm: float = 4.0):
        self.w = width_mm
        self.margin = margin_mm
        self.panel_h = panel_h_mm
        self.legend = legend
        self.title = title
        lines = self._wrap_legend()
        self.legend_lines = lines
        line_h = AX_LABEL_PT * 1.32 / 72 * 25.4
        self.line_h = line_h
        n_par_gaps = max(len(legend) - 1, 0)
        self.legend_h = 1.0 + len(lines) * line_h + n_par_gaps * 0.0 + 1.5
        self.legend_top = panel_h_mm + legend_gap_mm
        self.h = self.legend_top + self.legend_h + margin_mm * 0.6
        self.fig = plt.figure(figsize=(self.w * MM, self.h * MM))
        self._draw_legend()

    # -- coordinate transforms
    def fx(self, x_mm):
        return x_mm / self.w

    def fy(self, y_mm):
        return 1 - y_mm / self.h

    def ax(self, x, y, w, h, **kw):
        """Axes with top-left at (x, y) mm, size w x h mm."""
        return self.fig.add_axes([x / self.w, 1 - (y + h) / self.h, w / self.w, h / self.h], **kw)

    def blank(self, x, y, w, h):
        a = self.ax(x, y, w, h)
        a.set_xlim(0, w)
        a.set_ylim(h, 0)  # mm coordinates, y downwards
        a.axis("off")
        return a

    def label(self, letter, x, y):
        self.fig.text(self.fx(x), self.fy(y), letter, fontsize=PANEL_PT, fontweight="bold",
                      va="top", ha="left")

    def text(self, x, y, s, **kw):
        kw.setdefault("fontsize", AX_LABEL_PT)
        kw.setdefault("va", "top")
        return self.fig.text(self.fx(x), self.fy(y), s, **kw)

    # -- legend
    def _measure(self, s, bold=False):
        from matplotlib.textpath import TextPath
        from matplotlib.font_manager import FontProperties

        fp = FontProperties(family=FONT, size=AX_LABEL_PT, weight="bold" if bold else "normal")
        tp = TextPath((0, 0), s.replace("$", ""), prop=fp)
        bb = tp.get_extents()
        return (bb.x1 - bb.x0 if s.strip() else 0) / 72 * 25.4 + (0.6 if s.endswith(" ") else 0)

    def _wrap_legend(self):
        avail = self.w - 2 * self.margin
        out = []  # (bold_prefix, text, is_first_line)
        title_bold = self.title
        out.append((title_bold, "", True))
        for lead, body in self.legend:
            words = body.split(" ")
            first = True
            cur = ""
            lead_w = self._measure(lead + " ", bold=True) if lead else 0.0
            for wd in words:
                trial = (cur + " " + wd).strip()
                width = self._measure(trial) + (lead_w if first else 0.0)
                if width > avail and cur:
                    out.append((lead if first else "", cur, first))
                    first = False
                    cur = wd
                else:
                    cur = trial
            out.append((lead if first else "", cur, first))
        return out

    def _draw_legend(self):
        y = self.legend_top
        x0 = self.margin
        # hairline separator
        self.fig.add_artist(plt.Line2D([self.fx(x0), self.fx(self.w - x0)], [self.fy(y - 1.2)] * 2,
                                       color=C["faint"], lw=0.5))
        for i, (lead, body, first) in enumerate(self.legend_lines):
            yy = y + i * self.line_h
            if lead:
                self.fig.text(self.fx(x0), self.fy(yy), lead, fontsize=AX_LABEL_PT, fontweight="bold",
                              va="top", ha="left")
                off = self._measure(lead + " ", bold=True)
            else:
                off = 0.0
            if body:
                self.fig.text(self.fx(x0 + off), self.fy(yy), body, fontsize=AX_LABEL_PT,
                              va="top", ha="left")

    def save(self, stem: str):
        FIG_DIR.mkdir(exist_ok=True)
        meta = {"Creator": "weft-repair scripts/" + stem}
        self.fig.savefig(FIG_DIR / f"{stem}.pdf", metadata=meta)
        self.fig.savefig(FIG_DIR / f"{stem}.png", dpi=450, metadata={"Software": "matplotlib"})
        plt.close(self.fig)
        print(f"wrote figures/{stem}.pdf/.png  ({self.w:.0f} x {self.h:.0f} mm)")


# ---- small drawing primitives ---------------------------------------------
def box(ax, x, y, w, h, text="", fc="white", ec=C["ink"], lw=0.6, fs=ANNOT_PT, color=None,
        weight="normal", r=0.8, ha="center", style=None, zorder=2):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw,
                       zorder=zorder, linestyle=style or "-")
    ax.add_patch(p)
    if text:
        tx = x + w / 2 if ha == "center" else x + 1.0
        ax.text(tx, y + h / 2, text, ha=ha, va="center", fontsize=fs, color=color or C["ink"],
                fontweight=weight, zorder=zorder + 1)
    return p


def arrow(ax, x0, y0, x1, y1, color=C["ink"], lw=0.7, style="-|>", ms=5, ls="-", cs="arc3", z=3):
    a = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style, mutation_scale=ms, color=color, lw=lw,
                        linestyle=ls, connectionstyle=cs, zorder=z, shrinkA=0, shrinkB=0)
    ax.add_patch(a)
    return a


def base_cell(ax, x, y, s, base, fc="white", ec=C["ink"], fs=ANNOT_PT, color=None, lw=0.5, bold=False):
    ax.add_patch(Rectangle((x, y), s, s, fc=fc, ec=ec, lw=lw, zorder=2))
    ax.text(x + s / 2, y + s / 2, base, ha="center", va="center", fontsize=fs, zorder=3,
            color=color or C["ink"], fontweight="bold" if bold else "normal", family="DejaVu Sans Mono")


def stage_tag(ax_or_fig, x, y, text, color, fs=SMALL_PT, fig=None):
    """Rounded tag used to mark evidence tier (e.g. 'Stage 0 · exploratory')."""
    t = ax_or_fig.text(x, y, text, fontsize=fs, color="white", fontweight="bold", va="center", ha="left",
                       bbox=dict(boxstyle="round,pad=0.25,rounding_size=0.6", fc=color, ec="none"))
    return t


def despine(ax, left=True, bottom=True):
    ax.spines["left"].set_visible(left)
    ax.spines["bottom"].set_visible(bottom)


def fmt_p(p):
    if p == 0:
        return "0"
    if p >= 0.001:
        return f"{p:.3f}".rstrip("0").rstrip(".") if p < 0.1 else f"{p:.2f}"
    e = int(f"{p:e}".split("e")[1])
    m = p / 10 ** e
    return rf"{m:.1f}$\times$10$^{{{e}}}$"


# ---- WEFT-style DNA base tiles, annotated 4x4 tables, and pair arcs ---------
BASE = {"A": "#2E9E4F", "C": "#2F6FCC", "G": "#D9A21B", "T": "#D2413A"}
BASES = "ACGT"


def base_tile(ax, x, y, s, b, fs=ANNOT_PT, alpha=1.0, ec=None, lw=0.0, r=0.5, z=3, text_color="white"):
    """Rounded, filled base tile (WEFT draft style). (x, y) = top-left in mm-space blank axes."""
    p = FancyBboxPatch((x, y), s, s, boxstyle=f"round,pad=0,rounding_size={r}", fc=BASE.get(b, "#BBBBBB"),
                       ec=ec or "none", lw=lw, alpha=alpha, zorder=z)
    ax.add_patch(p)
    ax.text(x + s / 2, y + s / 2 + 0.05, b, ha="center", va="center", fontsize=fs, color=text_color,
            fontweight="bold", zorder=z + 1)
    return p


def lor_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("weft_lor", ["#B35806", "#F1A340", "#FEE0B6", "#F7F7F7",
                                                          "#D8DAEB", "#998EC3", "#542788"])


def tile4(ax, M, vmax, title=None, row_label=None, col_label=None, fs=4.6, title_color=None, outline=None,
          show_rows=True, show_cols=True, cmap=None, title_fs=None):
    """Annotated 4x4 interaction table in a normal axes (rows/cols ACGT)."""
    import numpy as np
    M = np.asarray(M, dtype=float)
    cm = cmap or lor_cmap()
    ax.imshow(M, cmap=cm, vmin=-vmax, vmax=vmax, aspect="equal")
    for i in range(4):
        for j in range(4):
            v = M[i, j]
            ax.text(j, i, f"{v:+.2f}".replace("-", "−"), ha="center", va="center", fontsize=fs,
                    color="white" if abs(v) > 0.62 * vmax else C["ink"])
    for (i, j) in (outline or []):
        ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc="none", ec=C["ink"], lw=0.9, zorder=4))
    ax.set_xticks(range(4))
    ax.set_yticks(range(4))
    ax.set_xticklabels(list(BASES) if show_cols else [])
    ax.set_yticklabels(list(BASES) if show_rows else [])
    for t, b in zip(ax.get_xticklabels(), BASES):
        t.set_color(BASE[b]); t.set_fontweight("bold")
    for t, b in zip(ax.get_yticklabels(), BASES):
        t.set_color(BASE[b]); t.set_fontweight("bold")
    ax.tick_params(length=0, pad=1.2, labelsize=SMALL_PT)
    for sp in ax.spines.values():
        sp.set_visible(False)
    if title:
        ax.set_title(title, fontsize=title_fs or SMALL_PT, pad=2.5, color=title_color or C["ink"], fontweight="bold")
    if row_label:
        ax.set_ylabel(row_label, fontsize=SMALL_PT, labelpad=1)
    if col_label:
        ax.set_xlabel(col_label, fontsize=SMALL_PT, labelpad=1)
    return ax


def pair_arc(ax, x0, x1, height, color, lw, above=True, alpha=1.0, ls="-", z=2, n=60):
    """Semi-elliptical arc between x0 and x1 (data coords), apex at +/-height."""
    import numpy as np
    t = np.linspace(0, np.pi, n)
    xm, r = (x0 + x1) / 2, (x1 - x0) / 2
    xs = xm - r * np.cos(t)
    ys = height * np.sin(t) * (1 if above else -1)
    ax.plot(xs, ys, color=color, lw=lw, alpha=alpha, ls=ls, solid_capstyle="round", zorder=z)
