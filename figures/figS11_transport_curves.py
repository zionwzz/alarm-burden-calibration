#!/usr/bin/env python3
r"""The one-step estimate as reward transport is deliberately violated.

One panel per alarm channel. The transported reward of every candidate excursion is multiplied by
lambda, so the estimated reduction becomes 100 (1 - lambda * theta-hat): a straight line in lambda
for each specification, drawn with its 95% patient-cluster bootstrap band. lambda = 1 is the
transport assumption; lambda > 1 means more linked alarm time per candidate excursion than transport
assumes. The upper axis re-expresses the multiplier as the shift of the alarm onset, at the
candidate limit, that changes the duration-only estimate by the same amount. Open circles mark the
multiplier at which a calibrated estimate equals the uncorrected replay estimate, and the triangle
is the third specification (overshoot measured from the limit in force) at the multiplier of the
feature-augmented estimate it is equivalent to.

Reads only the aggregate file written by analysis/specification_sensitivity.py.
"""
import json
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import figpage  # noqa: E402
from alarmreplay import figstyle_lrc as st  # noqa: E402
from alarmreplay import paths  # noqa: E402

REV = os.path.join(paths.WORK, "revision")
OUT = paths.FIGOUT
CHANNEL_LABEL = figpage.typed_subscripts(st.CHANNEL_LABEL)
COLOUR = {"duration": st.LRC_D, "feature": st.LRC_DZ}
STYLE = {"duration": "-", "feature": (0, (4.0, 1.6))}
TICKS = [0.5, 0.67, 0.8, 1.0, 1.25, 1.5, 2.0]


def load():
    with open(os.path.join(REV, "SPECIFICATION_SENSITIVITY.json")) as f:
        S = json.load(f)
    with open(os.path.join(REV, "LINKAGE_SENSITIVITY.json")) as f:
        L = json.load(f)
    out = {}
    for key, v in S["channels"].items():
        t = v["transport"]
        lam = [float(x) for x in S["lambdas"]]
        rec = {"lam": lam,
               "replay": L["channels"][key]["conventions"]["default"]["reduction_pct"]["replay"],
               "third": (t["depth_from_limit_in_force"]["implied_multiplier"],
                         t["depth_from_limit_in_force"]["reduction_pct"]),
               "onset": {int(d): r["implied_multiplier"]["duration"] for d, r in t["onset_shift_s"].items()}}
        for k in ("duration", "feature"):
            rec[k] = {
                "est": [t["uniform_multiplier"][str(x) if str(x) in t["uniform_multiplier"] else f"{x}"][k]
                        for x in S["lambdas"]],
                "lo": [t["uniform_multiplier_CI"][str(x)][k][0] for x in S["lambdas"]],
                "hi": [t["uniform_multiplier_CI"][str(x)][k][1] for x in S["lambdas"]],
                "equal_replay": t["tipping_points"][k]["multiplier_at_which_calibration_equals_replay"],
                "zero": t["tipping_points"][k]["multiplier_at_which_reduction_is_zero"],
            }
        out[v["label"]] = rec
    return out, S["n_bootstrap"]


def draw(ax, rec, faint):
    a = 0.55 if faint else 1.0
    lam = np.array(rec["lam"])
    ax.axvline(1.0, color="#C4C8CC", lw=0.8, zorder=1)
    ax.axhline(0.0, color=st.INK, lw=0.6, alpha=0.55, zorder=1)
    ax.axhline(rec["replay"], color=st.REPLAY, lw=1.0, alpha=0.9 * a, zorder=2)
    for k in ("duration", "feature"):
        r = rec[k]
        ax.fill_between(lam, r["lo"], r["hi"], color=COLOUR[k], alpha=0.16 * a, lw=0, zorder=2)
        ax.plot(lam, r["est"], color=COLOUR[k], ls=STYLE[k], lw=1.4, alpha=a, zorder=3)
        if 0.5 <= r["equal_replay"] <= 2.0:
            ax.plot([r["equal_replay"]], [rec["replay"]], marker="o", ms=4.2, mfc="white",
                    mec=COLOUR[k], mew=1.0, alpha=a, zorder=5)
    x3, y3 = rec["third"]
    if 0.5 <= x3 <= 2.0:
        ax.plot([x3], [y3], marker="^", ms=4.6, color=st.INK, alpha=a, markeredgecolor="white",
                markeredgewidth=0.5, zorder=6)
    ax.set_xscale("log")
    ax.set_xlim(0.5, 2.0)
    ax.set_xticks(TICKS)
    ax.set_xticklabels(["0.5", "0.67", "0.8", "1", "1.25", "1.5", "2"])
    ax.minorticks_off()
    st.tidy(ax, grid_axis="y")

    # the same departures as shifts of the alarm onset, for the duration-only estimate
    top = ax.secondary_xaxis("top")
    shown = {d: m for d, m in rec["onset"].items() if 0.5 <= m <= 2.0}
    top.set_xticks(list(shown.values()))
    # the two-second shifts keep their ticks but not their labels, which would collide
    top.set_xticklabels([f"{d:+d}".replace("-", "\u2212") if abs(d) >= 4 else "" for d in shown], fontsize=7.0)
    top.minorticks_off()
    top.tick_params(axis="x", length=2.2, pad=1.0, colors=st.MUTED)
    top.spines["top"].set_visible(True)
    top.spines["top"].set_color("#9AA0A6")


def main():
    st.use_style()
    figpage.use_page_type(mpl)
    data, n_boot = load()
    fig = figpage.page_figure(plt, 5.10)
    gs = fig.add_gridspec(2, 2, left=0.105, right=0.985, top=0.905, bottom=0.262, wspace=0.20, hspace=0.62)
    letters = "ABCD"
    for i, ch in enumerate(st.CHANNEL_ORDER):
        ax = fig.add_subplot(gs[i // 2, i % 2])
        faint = ch == st.LEAST_STABLE
        draw(ax, data[ch], faint)
        ax.set_title(f"{letters[i]}  {CHANNEL_LABEL[ch]}", pad=24, fontsize=7.8,
                     color=("#8A8F95" if faint else st.INK))
        ax.text(0.5, 1.118, "Equivalent shift of alarm onset (s)", transform=ax.transAxes, ha="center",
                va="bottom", fontsize=7.0, color=st.MUTED)
        if i % 2 == 0:
            ax.set_ylabel("Estimated reduction (%)", fontsize=7.4, labelpad=2)
        if i // 2 == 1:
            ax.set_xlabel("Reward multiplier at the candidate limit, λ", fontsize=7.4, labelpad=2)
    handles = [
        Line2D([0], [0], color=st.LRC_D, ls="-", lw=1.4, label="Duration-only, with 95% sampling band"),
        Line2D([0], [0], color=st.LRC_DZ, ls=STYLE["feature"], lw=1.4,
               label="Feature-augmented, with 95% sampling band"),
        Line2D([0], [0], color=st.REPLAY, lw=1.0, label="Uncorrected replay estimate"),
        Line2D([0], [0], color="#55595E", marker="o", ms=4.2, mfc="white", mew=1.0, ls="none",
               label="Calibrated estimate equals the replay estimate"),
        Line2D([0], [0], color=st.INK, marker="^", ms=4.6, ls="none", markeredgecolor="white",
               markeredgewidth=0.5, label="Third specification: overshoot measured from the limit in force"),
    ]
    fig.legend(handles=handles, loc="lower left", ncol=1, bbox_to_anchor=(0.085, 0.010), fontsize=7.0,
               handlelength=2.4, labelspacing=0.42)
    figpage.save_fixed(fig, "FigureS11_transport_curves", OUT, plt)


if __name__ == "__main__":
    main()
