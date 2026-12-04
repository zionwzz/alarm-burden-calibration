#!/usr/bin/env python3
"""Figure 4: the linked reward by duration, and by duration and overshoot, in one vector figure.

Revised for readability of the heat maps. Each channel pairs the duration-marginal ratio (upper
plot, drawn by fig4_reward.ratio_panel) with a heat map of the ratio by duration group and overshoot
bin (lower plot) in which

  * every reported cell prints its value;
  * a cell with fewer than 100 excursions carries an open circle (sparse);
  * a cell with fewer than 30 excursions is hatched and reports no ratio (the reporting floor);
  * a cell in which the prespecified map reads at least a tenth of the excursion time from the
    duration-only rate carries a corner triangle, filled when it is more than half (coarsened);
  * the pooled tail row, at or above 120 seconds, is set apart from the exact-duration rows.

The heat-map cells come from <work>/revision/REVISION_DESCRIPTIVES.json
(analysis/revision_descriptives.py); the duration panels from the plot-data export.
"""
from pathlib import Path
import json
import sys

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig4_reward as src
from alarmreplay import figstyle_lrc as st
from alarmreplay.paths import WORK

SPARSE = 100                     # a reported cell below this many excursions is marked sparse
COARSE_SOME, COARSE_MOST = 0.10, 0.50
KEY = {"RR low": "ecgResp-numLimit-respRate-low", "SpO2 low": "spO2-numLimit-satO2-low",
       "HR high": "ecg-numLimit-heartRate-high", "HR low": "ecg-numLimit-heartRate-low"}
ROWS = ["<10s", "10-20s", "20-40s", "40-120s", ">=120s"]
TAIL_GAP = 0.28                  # vertical gap, in cell heights, that sets the pooled tail row apart
EDGE = "#8C9196"


def row_y(i):
    """Lower edge of row i; the pooled tail row is lifted by the gap."""
    return i + (TAIL_GAP if i == len(ROWS) - 1 else 0.0)


def heat_panel(ax, cells, cmap, show_y):
    vmax = 1.1
    for e in cells:
        i = ROWS.index(e["duration_group"]); j = e["overshoot_bin"]; y = row_y(i)
        if e["status"] == "reported":
            v = e["ratio"]
            ax.add_patch(Rectangle((j, y), 1, 1, facecolor=cmap(min(v, vmax) / vmax), edgecolor="white", lw=0.8))
            ax.text(j + 0.5, y + 0.48, f"{v:.2f}", ha="center", va="center", fontsize=7.0,
                    color="white" if v > 0.62 else st.INK)
            if e["excursions"] < SPARSE:
                ax.plot(j + 0.86, y + 0.80, marker="o", ms=3.0, mfc="none", mec="white" if v > 0.62 else st.INK, mew=0.7)
            c = e["share_of_excursion_seconds_coarsened"]
            if c >= COARSE_SOME:
                tri = [(j + 0.04, y + 0.05), (j + 0.30, y + 0.05), (j + 0.04, y + 0.42)]
                dark = "white" if v > 0.62 else st.INK
                ax.add_patch(Polygon(tri, closed=True, facecolor=dark if c > COARSE_MOST else "none", edgecolor=dark, lw=0.7))
        elif e["status"] == "below_floor":
            ax.add_patch(Rectangle((j, y), 1, 1, facecolor="white", edgecolor=EDGE, lw=0.5, hatch="////"))
        else:
            ax.add_patch(Rectangle((j, y), 1, 1, facecolor="#ECEEEF", edgecolor="white", lw=0.8))
    top = row_y(len(ROWS) - 1)
    ax.add_patch(Rectangle((0, top), 6, 1, facecolor="none", edgecolor=st.INK, lw=0.9, clip_on=False))
    ax.set_xlim(0, 6); ax.set_ylim(0, top + 1)
    ax.set_xticks(np.arange(6) + 0.5, ["0", "1", "2", "4", "8", "16+"])
    ax.set_yticks([row_y(i) + 0.5 for i in range(len(ROWS))],
                  ["<10", "10–20", "20–40", "40–120", "≥120\npooled tail"] if show_y else [""] * len(ROWS))
    ax.set_xlabel("Overshoot, lower edge of bin (channel steps)", fontsize=7.5, labelpad=2)
    if show_y:
        ax.set_ylabel("Duration (s)", fontsize=7.5, labelpad=2)
    ax.tick_params(labelsize=7.2, length=0)
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)


# ------------------------------------------------------------------ page geometry, in inches
# The figure is placed at the full text width and must share one page with its caption, so the
# height is budgeted here and every band is set in inches; nothing is left to a tight bounding box.
W_IN = 6.5
LEFT, RIGHT, COLGAP = 0.73, 0.10, 0.52
TOP, BOTTOM = 0.04, 0.03
TITLE = 0.21                     # panel title above the duration plot
RATIO_H = 0.88                   # duration plot
RATIO_LAB = 0.30                 # its tick labels and axis label
SUBGAP = 0.10
HEAT_H = 1.05                    # heat map
HEAT_TICK, HEAT_LAB = 0.15, 0.13  # its tick labels, and the axis label carried by the lower row only
BLOCKGAP = 0.10
KEY_H = 0.62
BLOCK_UPPER = TITLE + RATIO_H + RATIO_LAB + SUBGAP + HEAT_H + HEAT_TICK
BLOCK_LOWER = BLOCK_UPPER + HEAT_LAB
H_IN = TOP + BLOCK_UPPER + BLOCKGAP + BLOCK_LOWER + KEY_H + BOTTOM
PANEL_W = (W_IN - LEFT - RIGHT - COLGAP) / 2.0


def _axes(fig, x_in, top_in, w_in, h_in):
    """Axes whose upper edge lies top_in inches below the top of the figure."""
    return fig.add_axes([x_in / W_IN, 1.0 - (top_in + h_in) / H_IN, w_in / W_IN, h_in / H_IN])


def _check_inside(fig, artists):
    """Every listed artist lies inside the figure rectangle, and no two of them overlap."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    boxes = [a.get_window_extent(r) for a in artists]
    w, h = fig.bbox.width, fig.bbox.height
    for a, b in zip(artists, boxes):
        if b.x0 < -0.5 or b.y0 < -0.5 or b.x1 > w + 0.5 or b.y1 > h + 0.5:
            raise RuntimeError(f"Figure 4: {a!r} leaves the figure rectangle")
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            if boxes[i].overlaps(boxes[j]):
                raise RuntimeError(f"Figure 4: {artists[i]!r} overlaps {artists[j]!r}")


def main():
    st.use_style()
    mpl.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.bbox": None, "hatch.linewidth": 0.5})
    cells = src.load_cells()
    D = json.loads((Path(WORK) / "revision" / "REVISION_DESCRIPTIVES.json").read_text())
    st.UNSUPPORTED = "#75808A"
    chans = st.CHANNEL_ORDER
    fig = plt.figure(figsize=(W_IN, H_IN))
    cmap = LinearSegmentedColormap.from_list("reward", ["#F6F4F0", "#DFA856", "#B87520", "#6E3405"])
    for k, ch in enumerate(chans):
        row, colm = k // 2, k % 2
        x = LEFT + colm * (PANEL_W + COLGAP)
        top = TOP + (0.0 if row == 0 else BLOCK_UPPER + BLOCKGAP)
        ax = _axes(fig, x, top + TITLE, PANEL_W, RATIO_H)
        src.ratio_panel(ax, cells[ch], ch == st.LEAST_STABLE, colm == 0)
        ax.set_title(f"{chr(65 + k)}  {src.CHANNEL_LABEL[ch]}", loc="left", fontsize=9, pad=5, fontweight="bold")
        ax.set_yticks([0, .5, 1]); ax.set_xticks([0, 40, 80, 120]); ax.tick_params(labelsize=7.5, pad=2)
        # the axis label is centred under the exact cells, which are the part of the axis it describes;
        # the pooled tail carries its own two-line label in the space the tick labels leave free
        ax.set_xlabel("Duration (s)", labelpad=1, fontsize=7.5, x=(60.0 - ax.get_xlim()[0]) / (ax.get_xlim()[1] - ax.get_xlim()[0]))
        if colm == 0:
            ax.set_ylabel("Linked alarm seconds\nper excursion second", labelpad=2, linespacing=1.3, fontsize=7.5)
        share = None
        for q in list(ax.texts):
            if "pooled" in q.get_text():
                q.remove()
            elif "crossing time" in q.get_text():
                share = q.get_text().replace("\n", " ")
                q.remove()
        for label, dy in (("pooled tail bins", -3.0), (share, -12.5)):
            ax.annotate(label, xy=(1, 0), xycoords="axes fraction", xytext=(0, dy), textcoords="offset points",
                        ha="right", va="top", fontsize=7.2, color=st.MUTED)
        hm = _axes(fig, x, top + TITLE + RATIO_H + RATIO_LAB + SUBGAP, PANEL_W, HEAT_H)
        heat_panel(hm, D["channels"][KEY[ch]]["heatmap"], cmap, colm == 0)
        hm.tick_params(pad=2)
        if row == 0:
            hm.set_xlabel("")

    # ---- the key: colour scale, then the marks of the duration plots and of the heat maps
    key_top = TOP + BLOCK_UPPER + BLOCKGAP + BLOCK_LOWER + 0.07
    cax = _axes(fig, LEFT, key_top + 0.05, 1.30, 0.075)
    sm = mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0, 1.1), cmap=cmap)
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    if cb.solids is not None:
        cb.solids.set_rasterized(False)
    cb.set_ticks([0, .5, 1.0]); cb.set_label("Linked alarm seconds\nper excursion second", fontsize=7.0, labelpad=2, linespacing=1.2)
    cb.ax.tick_params(labelsize=7.0, length=2, pad=1.5); cb.outline.set_visible(False)
    h1 = [Line2D([], [], color=st.LRC_D, marker="o", ls="", markersize=3, label="duration cell, 20 or more excursions"),
          Line2D([], [], color=st.LRC_D, marker="o", mfc="white", ls="", markersize=3, label="duration cell, fewer than 20"),
          Line2D([], [], color=st.INK, marker="o", mfc="none", ls="", markersize=3.4, mew=0.7, label=f"sparse heat-map cell, fewer than {SPARSE}"),
          Patch(facecolor="white", edgecolor=EDGE, hatch="////", lw=0.5, label="fewer than 30: ratio not reported")]
    h2 = [Patch(facecolor="#ECEEEF", edgecolor=EDGE, lw=0.5, label="no excursion in the cell"),
          Patch(facecolor="none", edgecolor=st.INK, lw=0.9, label="pooled tail row, 120 s or longer"),
          Line2D([], [], color=st.INK, marker=(3, 0, 45), mfc="none", ls="", markersize=5.5, mew=0.7, label="coarsened, 10 to 50% of cell time"),
          Line2D([], [], color=st.INK, marker=(3, 0, 45), ls="", markersize=5.5, mew=0.7, label="coarsened, more than 50%")]
    kw = dict(loc="upper left", fontsize=7.0, frameon=False, handlelength=1.5, labelspacing=0.38,
              borderpad=0.0, borderaxespad=0.0, handletextpad=0.6)
    y_key = 1.0 - key_top / H_IN
    l1 = fig.legend(handles=h1, bbox_to_anchor=(2.36 / W_IN, y_key), **kw)
    l2 = fig.legend(handles=h2, bbox_to_anchor=(4.52 / W_IN, y_key), **kw)
    _check_inside(fig, [l1, l2, cb.ax.xaxis.label])
    out = Path(src.OUT); out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "Figure4_reward.pdf", format="pdf")
    fig.savefig(out / "Figure4_reward.png", dpi=180)
    plt.close(fig)
    print(f"  wrote Figure4_reward.pdf ({W_IN:.2f} x {H_IN:.2f} in)")


if __name__ == "__main__":
    main()
