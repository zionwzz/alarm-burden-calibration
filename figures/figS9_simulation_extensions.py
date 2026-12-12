#!/usr/bin/env python3
r"""Bias of the three estimators as an assumption is relaxed by degrees (additional scenarios).

Four panels, in the order of the paper's scenario letters, each a graded departure from the
conditions under which linked-reward calibration is unbiased: alarm runs increasingly span more
than one excursion, with the linkage rule simulated (A); the baseline limit observes progressively
shorter excursions than the candidate limit needs (B, with a reward that is linear in the pooled
tail; C, with a reward per second that declines within the pooled tail); and the reward of an
excursion is multiplied by a constant at the candidate limit (D). Each mark is the mean error over
the replicates of one scenario; the vertical bar is 1.96 Monte Carlo standard errors either side
and is usually hidden by the mark.

Reads simulation/results/_ext_jobs/*.json (simulation/simulate_extensions.py) and the reference
scenario of simulation/results/SIMULATION_LINKED_REWARD.json. No patient-level record is used.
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

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(HERE, "simulation", "results")
EXT = os.path.join(RES, "_ext_jobs")
OUT = paths.FIGOUT

SERIES = [("replay", "Replay, uncorrected", st.REPLAY, "o", True),
          ("lrc_d", "Calibrated, duration-only", st.LRC_D, "s", True),
          ("lrc_dz_pre", "Calibrated, feature-augmented", st.LRC_DZ, "D", True)]
OFFSET = {"replay": -0.16, "lrc_d": 0.0, "lrc_dz_pre": +0.16}


def ext(stem):
    with open(os.path.join(EXT, stem + ".json")) as f:
        return json.load(f)


def point(ax, x, r, key, colour, marker, filled=True, dx=0.0):
    b, se = r[key]["bias"], r[key]["mcse_bias"]
    ax.plot([x + dx, x + dx], [b - 1.96 * se, b + 1.96 * se], color=colour, lw=1.0, zorder=3)
    ax.plot([x + dx], [b], marker=marker, ms=4.2, color=colour, mfc=colour if filled else "white",
            mec=colour if not filled else "white", mew=0.9 if not filled else 0.5, zorder=4)
    return b


def graded(ax, stems, ticklabels, sublabels=None):
    """One categorical axis: a scenario per position, the three estimators side by side."""
    ax.axhline(0.0, color=st.INK, lw=0.7, alpha=0.6, zorder=1)
    for key, _, colour, marker, _ in SERIES:
        xs, ys = [], []
        for i, stem in enumerate(stems):
            r = stem if isinstance(stem, dict) else ext(stem)
            ys.append(point(ax, i, r, key, colour, marker, dx=OFFSET[key]))
            xs.append(i + OFFSET[key])
        ax.plot(xs, ys, color=colour, lw=0.7, alpha=0.45, zorder=2)
    ax.set_xticks(range(len(stems)))
    labels = ticklabels if sublabels is None else [f"{a}\n{b}" for a, b in zip(ticklabels, sublabels)]
    ax.set_xticklabels(labels, fontsize=7.0, linespacing=1.15)
    ax.set_xlim(-0.55, len(stems) - 0.45)
    st.tidy(ax, grid_axis="y")


def main():
    st.use_style()
    figpage.use_page_type(mpl)
    with open(os.path.join(RES, "SIMULATION_LINKED_REWARD.json")) as f:
        reference = json.load(f)["A"]                     # transport holds: the multiplier 1.00

    fig = figpage.page_figure(plt, 5.20)
    gs = fig.add_gridspec(2, 2, left=0.105, right=0.985, top=0.938, bottom=0.232, wspace=0.24, hspace=0.80)

    # A: alarm runs spanning excursions; two attribution rules on the same simulated data
    ax = fig.add_subplot(gs[0, 0])
    ax.axhline(0.0, color=st.INK, lw=0.7, alpha=0.6, zorder=1)
    stems = ["LATCH_LO", "LATCH_MID", "LATCH_HI"]
    share = [ext(s)["_sample_diagnostics"]["share_run_seconds_spanning_baseline"] for s in stems]
    for key, colour, marker, filled, suffix, dx in [("replay", st.REPLAY, "o", True, "", -0.16),
                                                    ("lrc_d", st.LRC_D, "s", True, "", 0.0),
                                                    ("lrc_d", st.LRC_D, "s", False, "_split", +0.16)]:
        xs, ys = [], []
        for i, s_ in enumerate(stems):
            ys.append(point(ax, i, ext(s_ + suffix), key, colour, marker, filled=filled, dx=dx))
            xs.append(i + dx)
        ax.plot(xs, ys, color=colour, lw=0.7, alpha=0.45, zorder=2)
    ax.set_xticks(range(3))
    ax.set_xticklabels([f"{100 * v:.0f}%" for v in share], fontsize=7.0)
    ax.set_xlim(-0.55, 2.55)
    st.tidy(ax, grid_axis="y")
    st.panel(ax, "A", "Alarm runs spanning excursions")
    ax.set_xlabel("Alarm time in runs spanning\ntwo or more excursions", fontsize=7.2, labelpad=2)
    ax.set_ylabel("Bias (percentage points)", fontsize=7.4, labelpad=2)

    # B: graded loss of baseline support, linear tail reward
    ax = fig.add_subplot(gs[0, 1])
    caps = [60, 80, 150, 200, 300]
    beyond = [ext(f"SUP{c}")["_sample_diagnostics"]["share_candidate_seconds_beyond_baseline_range"] for c in caps]
    graded(ax, [f"SUP{c}" for c in caps], [str(c) for c in caps], [f"{100 * b:.0f}%" for b in beyond])
    st.panel(ax, "B", "Baseline support removed")
    ax.set_xlabel("Longest baseline excursion (s);\ncandidate time beyond it", fontsize=7.2, labelpad=2)

    # C: the same with a reward per second that declines within the pooled tail
    ax = fig.add_subplot(gs[1, 0])
    caps = [100, 150, 300]
    beyond = [ext(f"SUPNL{c}")["_sample_diagnostics"]["share_candidate_seconds_beyond_baseline_range"] for c in caps]
    graded(ax, [f"SUPNL{c}" for c in caps], [str(c) for c in caps], [f"{100 * b:.0f}%" for b in beyond])
    st.panel(ax, "C", "Declining tail reward")
    ax.set_xlabel("Longest baseline excursion (s);\ncandidate time beyond it", fontsize=7.2, labelpad=2)
    ax.set_ylabel("Bias (percentage points)", fontsize=7.4, labelpad=2)

    # D: reward multiplied at the candidate limit
    ax = fig.add_subplot(gs[1, 1])
    graded(ax, ["TR090", "TR095", reference, "TR105", "TR110"], ["0.90", "0.95", "1.00", "1.05", "1.10"])
    st.panel(ax, "D", "Reward transport violated")
    ax.set_xlabel("Reward multiplier at the candidate limit", fontsize=7.2, labelpad=2)

    for a in fig.axes:
        a.title.set_fontsize(7.6)

    handles = [Line2D([0], [0], color=c, marker=m, ms=4.2, ls="none", markeredgecolor="white",
                      markeredgewidth=0.5, label=lab) for _, lab, c, m, _ in SERIES]
    handles.append(Line2D([0], [0], color=st.LRC_D, marker="s", ms=4.2, ls="none", mfc="white", mew=0.9,
                          label="Panel A only: duration-only, run split in proportion to overlap"))
    fig.legend(handles=handles, loc="lower left", ncol=1, bbox_to_anchor=(0.085, 0.006), fontsize=7.0,
               labelspacing=0.40)
    figpage.save_fixed(fig, "FigureS9_simulation_extensions", OUT, plt)


if __name__ == "__main__":
    main()
