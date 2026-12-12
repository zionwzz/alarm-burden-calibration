#!/usr/bin/env python3
r"""Sampling uncertainty and structural sensitivity of the one-step comparison, side by side.

One panel per alarm channel. The upper rows are estimates with their 95% patient-cluster bootstrap
intervals, each conditional on its own specification. The lower rows are not intervals: each bar
spans the point estimates obtained when one structural choice is changed over the alternatives the
row names (linkage conventions, cell and pooling schemes) or when reward transport is deliberately
violated (a reward multiplier, a shift of the alarm onset). The uncorrected replay estimate is the
vertical reference in every panel.

Reads only aggregate files written by analysis/linkage_sensitivity.py and
analysis/specification_sensitivity.py; no patient-level record is needed to draw it.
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

THIRD = st.INK                     # the third specification: achromatic, its own marker
SUB = {"duration": +0.19, "feature": -0.19}
COLOUR = {"duration": st.LRC_D, "feature": st.LRC_DZ}
MARK = {"duration": "s", "feature": "D"}
DASH = {"duration": "-", "feature": (0, (2.4, 1.3))}
CAP = 0.13

# A convention is left out of a channel's range only where it cannot be read as a variant of the
# default: a 10-second onset window is shorter than the respiration-rate alarm's own onset delay and
# leaves nine tenths of that channel's alarm time unlinked. The table reports it separately.
EXCLUDE = {"RR low": ("W10",)}

# y positions; the two headers are text only
Y = {"head1": 8.05, "primary": 7.15, "third": 6.20, "head2": 5.30,
     "linkage": 4.50, "cells": 3.60, "mult10": 2.70, "mult25": 1.80, "onset": 0.90}
ROW_LABEL = {
    "primary": "primary specifications",
    "third": "overshoot from limit in force",
    "linkage": "linkage convention (13)",
    "cells": "cells and pooling (15)",
    "mult10": "reward × 0.9 to × 1.1",
    "mult25": "reward × 0.8 to × 1.25",
    "onset": "alarm onset by ± 4 s",
}
HEAD = {"head1": "95% sampling interval", "head2": "Range on changing"}


def load():
    with open(os.path.join(REV, "LINKAGE_SENSITIVITY.json")) as f:
        L = json.load(f)
    with open(os.path.join(REV, "SPECIFICATION_SENSITIVITY.json")) as f:
        S = json.load(f)
    out = {}
    for key, v in L["channels"].items():
        lab = v["label"]
        conv = v["conventions"]
        d = conv["default"]
        t = S["channels"][key]["transport"]
        sp = S["channels"][key]["specification"]
        ex = EXCLUDE.get(lab, ())
        rec = {"replay": d["reduction_pct"]["replay"], "n_boot": L["n_bootstrap"]}
        for k in ("duration", "feature"):
            link = [conv[c]["reduction_pct"][k] for c in L["conventions"] if c != "default" and c not in ex]
            cell = [sp[s]["reduction_pct"][k] for s in sp if s != "default"]
            rec[k] = {
                "est": d["reduction_pct"][k], "ci": d["reduction_CI"][k],
                "linkage": (min(link + [d["reduction_pct"][k]]), max(link + [d["reduction_pct"][k]])),
                "cells": (min(cell + [d["reduction_pct"][k]]), max(cell + [d["reduction_pct"][k]])),
                "mult10": (t["uniform_multiplier"]["1.1"][k], t["uniform_multiplier"]["0.9"][k]),
                "mult25": (t["uniform_multiplier"]["1.25"][k], t["uniform_multiplier"]["0.8"][k]),
                "onset": (t["onset_shift_s"]["-4"]["reduction_pct"][k], t["onset_shift_s"]["4"]["reduction_pct"][k]),
            }
        rec["third"] = {"est": t["depth_from_limit_in_force"]["reduction_pct"],
                        "ci": t["depth_from_limit_in_force"]["reduction_CI"]}
        out[lab] = rec
    return out


def _interval(ax, lo, hi, y, colour, ls, alpha):
    ax.plot([lo, hi], [y, y], color=colour, lw=1.3, ls=ls, alpha=alpha,
            solid_capstyle="butt", dash_capstyle="butt", zorder=3)
    for x in (lo, hi):
        ax.plot([x, x], [y - CAP, y + CAP], color=colour, lw=0.9, alpha=alpha, zorder=3)


def draw(ax, rec, faint, show_labels, xlim):
    a = 0.50 if faint else 1.0
    floor = 0.014 * (xlim[1] - xlim[0])        # shortest bar that still reads as a mark
    # the replay estimate and the two primary estimates as guides down the whole panel
    ax.axvline(rec["replay"], color=st.REPLAY, lw=1.0, alpha=0.9 * a, zorder=1)
    for k in ("duration", "feature"):
        ax.plot([rec[k]["est"]] * 2, [0.45, Y["primary"] + SUB[k]], color=COLOUR[k], lw=0.6,
                alpha=0.38 * a, zorder=1)

    for k in ("duration", "feature"):
        y = Y["primary"] + SUB[k]
        _interval(ax, rec[k]["ci"][0], rec[k]["ci"][1], y, COLOUR[k], DASH[k], 0.95 * a)
        ax.plot([rec[k]["est"]], [y], marker=MARK[k], color=COLOUR[k], ms=4.0, alpha=a,
                markeredgecolor="white", markeredgewidth=0.5, zorder=4)
    _interval(ax, rec["third"]["ci"][0], rec["third"]["ci"][1], Y["third"], THIRD, "-", 0.9 * a)
    ax.plot([rec["third"]["est"]], [Y["third"]], marker="^", color=THIRD, ms=4.4, alpha=a,
            markeredgecolor="white", markeredgewidth=0.5, zorder=4)

    for row in ("linkage", "cells", "mult10", "mult25", "onset"):
        for k in ("duration", "feature"):
            lo, hi = rec[k][row]
            y = Y[row] + SUB[k]
            # a floor on the drawn length, so that a range narrower than the line is still a mark
            pad = 0.0 if (hi - lo) > floor else (floor - (hi - lo)) / 2.0
            ax.plot([lo - pad, hi + pad], [y, y], color=COLOUR[k], lw=3.4, alpha=0.72 * a,
                    solid_capstyle="butt", zorder=3)

    ax.set_ylim(0.35, 8.55)
    ax.set_yticks([Y[r] for r in ROW_LABEL])
    if show_labels:
        ax.set_yticklabels([ROW_LABEL[r] for r in ROW_LABEL], fontsize=7.0)
        for lab in ax.get_yticklabels():
            lab.set_color(st.INK)
        for h, text in HEAD.items():
            ax.annotate(text, xy=(0.0, Y[h]), xycoords=("axes fraction", "data"),
                        xytext=(-3.5, 0), textcoords="offset points", ha="right", va="center",
                        fontsize=7.0, fontweight="bold", color=st.MUTED, annotation_clip=False)
    else:
        ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)
    # a light rule separates the sampling rows from the structural rows
    ax.axhline(Y["head2"] + 0.42, color="#D5D8DC", lw=0.6, zorder=0)
    st.tidy(ax, grid_axis="x")
    ax.spines["left"].set_visible(False)


def limits(rec):
    vals = [rec["replay"], *rec["third"]["ci"]]
    for k in ("duration", "feature"):
        vals += list(rec[k]["ci"])
        for row in ("linkage", "cells", "mult10", "mult25", "onset"):
            vals += list(rec[k][row])
    lo, hi = min(vals), max(vals)
    pad = 0.06 * (hi - lo)
    return lo - pad, hi + pad


def main():
    st.use_style()
    figpage.use_page_type(mpl)
    data = load()
    fig = figpage.page_figure(plt, 4.85)
    gs = fig.add_gridspec(2, 2, left=0.318, right=0.982, top=0.947, bottom=0.297,
                          wspace=0.085, hspace=0.36)
    letters = "ABCD"
    for i, ch in enumerate(st.CHANNEL_ORDER):
        ax = fig.add_subplot(gs[i // 2, i % 2])
        rec = data[ch]
        faint = ch == st.LEAST_STABLE
        xlim = limits(rec)
        draw(ax, rec, faint, show_labels=(i % 2 == 0), xlim=xlim)
        ax.set_xlim(*xlim)
        ax.set_title(f"{letters[i]}  {CHANNEL_LABEL[ch]}", pad=3, fontsize=7.8,
                     color=("#8A8F95" if faint else st.INK))
        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=5, integer=True))
        # name the reference once per panel, beside the line it names
        ax.annotate("replay", xy=(rec["replay"], 8.55), xycoords="data", xytext=(2, -1),
                    textcoords="offset points", ha="left", va="top", fontsize=7.0,
                    color=st.REPLAY if not faint else "#9AA0A6")

    fig.text(0.650, 0.253, "Estimated reduction in linked alarm-time burden (%)", ha="center",
             va="top", fontsize=7.4, color=st.INK)
    handles = [
        Line2D([0], [0], color=st.LRC_D, marker="s", ms=4.0, ls="-", lw=1.3,
               markeredgecolor="white", markeredgewidth=0.5, label="Duration-only specification"),
        Line2D([0], [0], color=st.LRC_DZ, marker="D", ms=4.0, ls=DASH["feature"], lw=1.3,
               markeredgecolor="white", markeredgewidth=0.5, label="Feature-augmented specification"),
        Line2D([0], [0], color=THIRD, marker="^", ms=4.4, ls="-", lw=1.3,
               markeredgecolor="white", markeredgewidth=0.5,
               label="Third specification: overshoot measured from the limit in force"),
        Line2D([0], [0], color=st.REPLAY, lw=1.0, label="Uncorrected replay estimate"),
        Line2D([0], [0], color="#55595E", lw=1.3, marker="|", ms=5.5, markeredgewidth=0.9,
               label="Thin capped line: 95% sampling interval, conditional on the specification"),
        Line2D([0], [0], color="#55595E", lw=3.4, alpha=0.72, solid_capstyle="butt",
               label="Thick bar: lowest to highest point estimate over the alternatives; not an interval"),
    ]
    fig.legend(handles=handles, loc="lower left", ncol=1, bbox_to_anchor=(0.060, 0.010),
               fontsize=7.0, handlelength=2.3, labelspacing=0.42)
    figpage.save_fixed(fig, "Figure6_structural", OUT, plt)


if __name__ == "__main__":
    main()
