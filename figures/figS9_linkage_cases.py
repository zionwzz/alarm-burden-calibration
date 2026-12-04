#!/usr/bin/env python3
r"""Worked examples of the linkage rule on synthetic two-second sample streams.

Eight short synthetic episodes, one per panel, each holding one configuration that makes the
attribution of recorded alarm time to threshold excursions a matter of convention. Two tracks show
what a recording contains (which samples lie beyond the limit, which alarm rows are active and
which of those are audio-paused); the third shows what the algorithm constructs from them under the
default convention (the excursions and the linked reward attributed to each). The construction is
computed, not drawn by hand: `default_linkage` below restates the default convention of
scan/scan_linkage_sensitivity.py, and tests/test_linkage_schematic.py runs that scanner on the same
episodes and checks that it returns the excursions and rewards printed in the panels.

The frequencies under the panel titles are the lowest and highest values over the four alarm
channels of the analysis subsample, read from the aggregate file LINKAGE_SENSITIVITY.json, which the
clinical analysis writes; where that file is absent the panels are drawn without them. No
patient-level record is read and nothing in the panels is a recorded trace.
"""
import json
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import figpage  # noqa: E402
from alarmreplay import figstyle_lrc as st  # noqa: E402
from alarmreplay import paths  # noqa: E402
from alarmreplay.scan_common import runs_from  # noqa: E402

REV = os.path.join(paths.WORK, "revision")
OUT = paths.FIGOUT

GAP = 4          # seconds: samples no further apart belong to one excursion or one alarm run
WINDOW = 30      # seconds: an eligible excursion starts no earlier than this before the alarm onset
SILGAP = 30      # seconds: audio-paused rows no further apart form one paused interval
STEP = 2         # seconds between samples


def span(a, b):
    """Sample times a, a+2, ..., b."""
    return list(range(a, b + STEP, STEP))


#: key -> (title, crossing-sample times, active alarm-row times, audio-paused alarm-row times)
EPISODES = [
    ("A", "Alarm outlasts the crossing", span(0, 40), span(18, 46), []),
    ("B", "Excursion with no alarm", span(0, 8), [], []),
    ("C", "One alarm run, two excursions", span(0, 24) + span(34, 70), span(12, 62), []),
    ("D", "Brief return in range, bridged", span(0, 14) + span(18, 40), span(10, 42), []),
    ("E", "Alarm onset over 30 s late", span(0, 110), span(44, 96), []),
    ("F", "Single shared sample", span(0, 6), span(6, 12), []),
    ("G", "No recorded crossing", [], span(4, 10), []),
    ("H", "Audio-paused interval", span(0, 70), span(14, 30) + span(48, 70), span(32, 46)),
]


def default_linkage(cross, alarm, paused):
    """The default convention on one episode.

    Returns the excursions and alarm runs as (first sample, last sample), the index of the
    excursion each run is attached to (-1 when unlinked) and the linked reward of each excursion in
    seconds. The lines follow `link` and `scan_channel` in scan/scan_linkage_sensitivity.py.
    """
    sil = runs_from(sorted(paused), SILGAP)
    kept = [t for t in sorted(cross) if not any(s <= t <= e for s, e in sil)]
    exc = runs_from(kept, GAP)
    ann = runs_from(sorted(alarm), GAP)
    reward = [0] * len(exc)
    host = []
    for a_s, a_e in ann:
        best, best_overlap = None, 0
        for k, (s, e) in enumerate(exc):
            if s < a_s - WINDOW or s > a_e:          # not eligible
                continue
            overlap = min(a_e, e) - max(a_s, s)
            if overlap > best_overlap:
                best, best_overlap = k, overlap
        host.append(-1 if best is None else best)
        if best is not None:
            reward[best] += a_e - a_s + STEP
    return exc, ann, host, reward


def frequencies():
    """Lowest and highest value over the four channels of each configuration's frequency.

    The frequencies are results of the clinical analysis. Without its aggregate file the worked
    examples, which are computed from the linkage rule alone, are drawn without them.
    """
    path = os.path.join(REV, "LINKAGE_SENSITIVITY.json")
    if not os.path.exists(path):
        print(f"  {path} not found: drawing the worked examples without the frequencies under the panel titles")
        return {key: "" for key in "ABCDEFGH"}
    with open(path) as f:
        L = json.load(f)
    rows = {k: [] for k in "ABCDEFGH"}
    extra = {k: [] for k in "CEFG"}
    for v in L["channels"].values():
        c = v["conventions"]["default"]
        d = c["difficult_configurations"]
        rows["A"].append(d["runs_outlasting_their_excursion"] / d["linked_runs"])
        rows["B"].append(1.0 - c["linked_excursion_share"])
        rows["C"].append(d["runs_overlapping_two_or_more_excursions"] / d["linked_runs"])
        extra["C"].append(d["their_seconds"] / d["linked_run_seconds"])
        rows["D"].append(d["excursions_bridging_a_gap"] / c["n_excursions"])
        late = d["unlinked_overlapping_only_an_excursion_begun_more_than_30s_earlier"]
        rows["E"].append(late[0] / c["n_alarm_runs"])
        extra["E"].append(late[1] / c["alarm_seconds"])
        touch = d["unlinked_sharing_one_sample_only"]
        rows["F"].append(touch[0] / c["n_alarm_runs"])
        extra["F"].append(touch[1] / c["alarm_seconds"])
        none = d["unlinked_overlapping_no_excursion"]
        rows["G"].append(none[0] / c["n_alarm_runs"])
        extra["G"].append(none[1] / c["alarm_seconds"])
        rows["H"].append(c["alarm_rows"]["removed_silenced"] / c["alarm_rows"]["n_rows"])

    def rng(v):
        lo, hi = 100 * min(v), 100 * max(v)
        nd = 1 if lo < 9.5 else 0
        return f"{lo:.{nd}f}\u2013{hi:.{nd}f}%"

    return {
        "A": f"{rng(rows['A'])} of linked runs",
        "B": f"{rng(rows['B'])} of excursions",
        "C": f"{rng(rows['C'])} of linked runs,\n{rng(extra['C'])} of linked alarm time",
        "D": f"{rng(rows['D'])} of excursions",
        "E": f"{rng(rows['E'])} of runs,\n{rng(extra['E'])} of alarm time",
        "F": f"{rng(rows['F'])} of runs,\n{rng(extra['F'])} of alarm time",
        "G": f"{rng(rows['G'])} of runs,\n{rng(extra['G'])} of alarm time",
        "H": f"{rng(rows['H'])} of alarm rows",
    }


# ------------------------------------------------------------------------------------ drawing
Y_VALUE, Y_ALARM, Y_EXC = 2.0, 1.0, -0.15
H = 0.34
C_VALUE = "#9AA0A6"
C_ALARM = st.RECORDED
C_BUILT = st.LRC_D


def bar(ax, a, b, y, **kw):
    ax.add_patch(Rectangle((a, y - H / 2), b - a + STEP, H, **kw))


def draw(ax, key, title, cross, alarm, paused, note, show_tracks):
    exc, ann, host, reward = default_linkage(cross, alarm, paused)
    sil = runs_from(sorted(paused), SILGAP)

    lo = min(cross + alarm + paused + [0])
    hi = max(cross + alarm + paused) + STEP
    width = max(hi - lo, 30)                               # no panel is magnified beyond 30 s
    if any(h < 0 for h in host):                           # room for the "unlinked" label
        width = max(width, (hi - lo) + (26 if (hi - lo) < 60 else 44))
    ax.set_xlim(lo - 0.05 * width, lo + 1.05 * width)

    # what the recording contains ----------------------------------------------------------
    for a, b in runs_from(sorted(cross), STEP):
        bar(ax, a, b, Y_VALUE, facecolor=C_VALUE, edgecolor="none", zorder=2)
    for a, b in sil:                                      # crossing samples removed by the pause
        hit = [t for t in cross if a <= t <= b]
        if hit:
            bar(ax, min(hit), max(hit), Y_VALUE, facecolor="white", edgecolor=C_VALUE, hatch="////",
                linewidth=0.5, zorder=3)
    for (a, b), h in zip(ann, host):
        bar(ax, a, b, Y_ALARM, facecolor=C_ALARM if h >= 0 else "white", edgecolor=C_ALARM,
            linewidth=0.8, zorder=2)
    for a, b in sil:
        bar(ax, a, b, Y_ALARM, facecolor="white", edgecolor=C_ALARM, hatch="////", linewidth=0.5, zorder=2)

    # what the algorithm constructs ---------------------------------------------------------
    for k, ((s, e), y) in enumerate(zip(exc, reward)):
        bar(ax, s, e, Y_EXC, facecolor="#DCE6F5", edgecolor=C_BUILT, linewidth=0.9, zorder=2)
        d = e - s + STEP
        ax.text((s + e + STEP) / 2.0, Y_EXC - 0.36, f"D = {d} s\nY = {y} s", ha="center", va="top",
                fontsize=7.0, color=C_BUILT, linespacing=1.05, zorder=4)
    for (a, b), h in zip(ann, host):
        if h >= 0:
            s, e = exc[h]
            x = (max(a, s) + min(b, e) + STEP) / 2.0      # centre of the overlap
            ax.annotate("", xy=(x, Y_EXC + H / 2 + 0.03), xytext=(x, Y_ALARM - H / 2 - 0.03),
                        arrowprops=dict(arrowstyle="-|>", color=C_BUILT, lw=0.9, shrinkA=0, shrinkB=0,
                                        mutation_scale=7), zorder=4)
        else:
            ax.text(b + STEP + 0.025 * width, Y_ALARM, f"unlinked, {b - a + STEP} s", ha="left", va="center",
                    fontsize=7.0, color=st.MUTED, style="italic", zorder=4)

    ax.set_ylim(-1.45, 2.55)
    ax.set_yticks([Y_VALUE, Y_ALARM, Y_EXC])
    if show_tracks:
        ax.set_yticklabels(["value beyond limit", "alarm active", "excursion, reward"], fontsize=7.0)
        for lab, col in zip(ax.get_yticklabels(), (st.MUTED, C_ALARM, C_BUILT)):
            lab.set_color(col)
    else:
        ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)
    step = 40 if width > 110 else (20 if width > 45 else 10)
    ax.set_xticks(list(range(0, int(lo + 1.02 * width) + 1, step)))
    for s_ in ("top", "right", "left"):
        ax.spines[s_].set_visible(False)
    ax.set_title(f"{key}  {title}", pad=21.5, fontsize=7.4, loc="left")
    ax.text(0.0, 1.0, note + ("" if "\n" in note else "\n"), transform=ax.transAxes, ha="left",
            va="bottom", fontsize=7.0, color=st.MUTED, linespacing=1.12)
    # a rule between the recorded tracks and the constructed one
    ax.axhline(0.42, color="#D5D8DC", lw=0.6, zorder=0)
    return exc, ann, host, reward


def main():
    st.use_style()
    figpage.use_page_type(mpl)
    notes = frequencies()
    fig = figpage.page_figure(plt, 7.35)
    gs = fig.add_gridspec(4, 2, left=0.218, right=0.985, top=0.940, bottom=0.126,
                          wspace=0.09, hspace=0.95)
    for i, (key, title, cross, alarm, paused) in enumerate(EPISODES):
        ax = fig.add_subplot(gs[i // 2, i % 2])
        exc, ann, host, reward = draw(ax, key, title, cross, alarm, paused, notes[key],
                                      show_tracks=(i % 2 == 0))
        if i // 2 == 3:
            ax.set_xlabel("Time (s)", labelpad=1.5, fontsize=7.2)
        print(f"  {key}: excursions {[(e - s + STEP, y) for (s, e), y in zip(exc, reward)]} "
              f"runs {[(b - a + STEP, h) for (a, b), h in zip(ann, host)]}")

    handles = [
        Patch(facecolor=C_VALUE, edgecolor="none", label="Recorded: samples beyond the limit in force"),
        Patch(facecolor=C_ALARM, edgecolor=C_ALARM, label="Recorded: alarm rows active, run linked"),
        Patch(facecolor="white", edgecolor=C_ALARM, label="Recorded: alarm rows active, run unlinked"),
        Patch(facecolor="white", edgecolor=C_ALARM, hatch="////", label="Audio-paused rows and removed samples"),
        Patch(facecolor="#DCE6F5", edgecolor=C_BUILT, label="Constructed: excursion of duration D"),
        Line2D([0], [0], color=C_BUILT, lw=0.9, marker=">", ms=3.5,
               label="Constructed: run attributed, reward Y"),
    ]
    fig.legend(handles=handles, loc="lower left", ncol=2, bbox_to_anchor=(0.030, 0.006),
               fontsize=7.0, handlelength=1.9, labelspacing=0.42, columnspacing=1.4)
    figpage.save_fixed(fig, "FigureS9_linkage_cases", OUT, plt)


if __name__ == "__main__":
    main()
