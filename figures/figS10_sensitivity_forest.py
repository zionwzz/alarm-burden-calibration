#!/usr/bin/env python3
r"""Paired changes of the one-step estimate under alternative linkage conventions and cell schemes.

One column per alarm channel, one row per alternative. Each mark is the estimate under the
alternative minus the estimate under the default, in percentage points, with a 95% interval from
the paired patient-cluster bootstrap (the same resampled patients under both). The duration-only
specification does not use overshoot bins or joint cells, so it has no mark in the rows that change
only those. An estimate or interval end beyond the plotted range is drawn at the edge with an arrow
and, for an estimate, its value.

Reads only aggregate files written by analysis/linkage_sensitivity.py and
analysis/specification_sensitivity.py.
"""
import json
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import figpage  # noqa: E402
from alarmreplay import figstyle_lrc as st  # noqa: E402
from alarmreplay import paths  # noqa: E402

REV = os.path.join(paths.WORK, "revision")
OUT = paths.FIGOUT
CHANNEL_LABEL = figpage.typed_subscripts(st.CHANNEL_LABEL)
SHORT = {"RR low": "RR low", "SpO2 low": "SpO₂ low", "HR high": "HR high", "HR low": "HR low"}

XLIM = 8.0
SUB = {"duration": +0.19, "feature": -0.19}
COLOUR = {"duration": st.LRC_D, "feature": st.LRC_DZ}
MARK = {"duration": "s", "feature": "D"}

#: (group heading, source, [(key, row label), ...])
GROUPS = [
    ("Onset window (default 30 s)", "L",
     [("W10", "10 s"), ("W60", "60 s"), ("W120", "120 s"), ("Winf", "no window")]),
    ("Overlap and attribution", "L",
     [("touch", "single-sample contact links"), ("tol10", "10-s tolerance after crossing"),
      ("first", "earliest overlapped excursion"), ("split", "proportional split of the run")]),
    ("Merge gap (default 4 s)", "L",
     [("g2", "2 s"), ("g8", "8 s"), ("g16", "16 s"), ("g30", "30 s")]),
    ("Silencing", "L", [("silinc", "audio-paused samples retained")]),
    ("Duration cells (default 2 s)", "S",
     [("cells_4s", "4-s cells"), ("cells_10s", "10-s cells"), ("pooled_from_60s", "pooled cells from 60 s")]),
    ("Pooled tail (default 4 bins)", "S",
     [("tail_fine", "9 bins"), ("tail_coarse", "2 bins"), ("tail_single", "1 bin"),
      ("tail_count_carrier", "tails carry counts")]),
    ("Overshoot bins (default 6)", "S",
     [("over_coarse", "edges 0, 2, 8 steps"), ("over_binary", "edges 0, 2 steps"),
      ("over_fine", "10 bins"), ("over_shifted", "edges 0, 1.5, 3, 6, 12")]),
    ("Joint cells pooled (below 5)", "S",
     [("pool_below_1", "never"), ("pool_below_10", "below 10"), ("pool_below_20", "below 20"),
      ("pool_below_50", "below 50")]),
]
#: schemes that cannot change the duration-only estimate, by construction
DURATION_UNAFFECTED = {"over_coarse", "over_binary", "over_fine", "over_shifted",
                       "pool_below_1", "pool_below_10", "pool_below_20", "pool_below_50"}


def load():
    with open(os.path.join(REV, "LINKAGE_SENSITIVITY.json")) as f:
        L = json.load(f)
    with open(os.path.join(REV, "SPECIFICATION_SENSITIVITY.json")) as f:
        S = json.load(f)
    out = {}
    for key, v in L["channels"].items():
        out[v["label"]] = {"L": v["conventions"], "S": S["channels"][key]["specification"]}
    return out, L["n_bootstrap"]


def layout():
    """Row positions, top to bottom: a heading row, then the group's alternatives."""
    y = 0.0
    heads, rows = [], []
    for title, src, items in GROUPS:
        heads.append((y, title))
        y -= 1.0
        for key, label in items:
            rows.append((y, src, key, label))
            y -= 1.0
        y -= 0.35
    return heads, rows, y + 0.35


def draw(ax, rec, rows, faint):
    a = 0.55 if faint else 1.0
    ax.axvline(0.0, color=st.REPLAY, lw=0.8, zorder=1)
    for y, src, key, _ in rows:
        r = rec[src][key]
        for k in ("duration", "feature"):
            if k == "duration" and key in DURATION_UNAFFECTED:
                continue
            est = r["difference_from_default_pct"][k]
            lo, hi = r["difference_from_default_CI"][k]
            yy = y + SUB[k]
            c = COLOUR[k]
            if abs(est) > XLIM:                           # off the scale: an arrow and the value
                side = 1 if est > 0 else -1
                ax.annotate("", xy=(side * XLIM, yy), xytext=(side * (XLIM - 2.6), yy),
                            arrowprops=dict(arrowstyle="-|>", color=c, lw=1.0, mutation_scale=6,
                                            shrinkA=0, shrinkB=0, alpha=a), zorder=4)
                ax.text(side * (XLIM - 0.2), yy - 0.50, f"{est:+.1f}", ha="right" if side > 0 else "left",
                        va="center", fontsize=7.0, color=c, alpha=a, zorder=4)
                continue
            clo, chi = max(lo, -XLIM), min(hi, XLIM)
            ax.plot([clo, chi], [yy, yy], color=c, lw=1.1, alpha=0.9 * a, solid_capstyle="butt", zorder=3)
            for end, lim, mk in ((lo, -XLIM, "<"), (hi, XLIM, ">")):
                if abs(end) > XLIM:
                    ax.plot([lim], [yy], marker=mk, color=c, ms=3.0, alpha=a, zorder=4, clip_on=False)
            ax.plot([est], [yy], marker=MARK[k], color=c, ms=3.3, alpha=a, markeredgecolor="white",
                    markeredgewidth=0.4, zorder=5)
    ax.set_xlim(-XLIM, XLIM)
    ax.set_xticks([-5, 0, 5])
    st.tidy(ax, grid_axis="x")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def main():
    st.use_style()
    figpage.use_page_type(mpl)
    data, n_boot = load()
    heads, rows, ymin = layout()
    fig = figpage.page_figure(plt, 7.55)
    gs = fig.add_gridspec(1, 4, left=0.375, right=0.985, top=0.962, bottom=0.136, wspace=0.10)
    for i, ch in enumerate(st.CHANNEL_ORDER):
        ax = fig.add_subplot(gs[0, i])
        faint = ch == st.LEAST_STABLE
        draw(ax, data[ch], rows, faint)
        ax.set_ylim(ymin - 0.25, 0.55)
        ax.set_title(SHORT[ch], pad=3, fontsize=7.6, loc="center",
                     color=("#8A8F95" if faint else st.INK))
        ax.set_yticks([y for y, *_ in rows])
        if i == 0:
            ax.set_yticklabels([label for *_, label in rows], fontsize=7.0)
            for lab in ax.get_yticklabels():
                lab.set_color(st.INK)
            for y, title in heads:
                ax.annotate(title, xy=(0.0, y), xycoords=("axes fraction", "data"), xytext=(-3.5, -1.5),
                            textcoords="offset points", ha="right", va="center", fontsize=7.0,
                            fontweight="bold", color=st.MUTED, annotation_clip=False)
        else:
            ax.set_yticklabels([])
        for j, (y, _) in enumerate(heads[1:], start=1):
            ax.axhline(y + 0.62, color="#9AA0A6" if j == 4 else "#D5D8DC", lw=0.9 if j == 4 else 0.5, zorder=0)
    fig.text(0.680, 0.106, "Change from the default estimate (percentage points)", ha="center", va="top",
             fontsize=7.4, color=st.INK)
    handles = [
        Line2D([0], [0], color=st.LRC_D, marker="s", ms=3.6, lw=1.1, markeredgecolor="white",
               markeredgewidth=0.4, label="Duration-only specification"),
        Line2D([0], [0], color=st.LRC_DZ, marker="D", ms=3.6, lw=1.1, markeredgecolor="white",
               markeredgewidth=0.4, label="Feature-augmented specification"),
    ]
    fig.legend(handles=handles, loc="lower left", ncol=2, bbox_to_anchor=(0.050, 0.046), fontsize=7.0,
               handlelength=2.2, columnspacing=1.6)
    fig.text(0.058, 0.040, f"Lines: 95% intervals of the paired difference ({n_boot} patient-cluster bootstrap resamples).\n"
             "Arrows: values beyond the axis. First four groups: linkage conventions; last four: cell schemes.",
             ha="left", va="top", fontsize=7.0, color=st.MUTED, linespacing=1.25)
    figpage.save_fixed(fig, "FigureS10_sensitivity_forest", OUT, plt)


if __name__ == "__main__":
    main()
