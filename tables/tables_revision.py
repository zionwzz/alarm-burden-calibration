#!/usr/bin/env python3
"""LaTeX tables of the revision, generated from the aggregate records.

Reads <work>/revision/LINKAGE_SENSITIVITY.json, SPECIFICATION_SENSITIVITY.json and
REVISION_DESCRIPTIVES.json (written by the three scripts under analysis/ of the same names) and the
saved simulation outputs under simulation/results/, and writes one fragment per table into the
generated-tables directory (ALARM_TABLES). No table is typed by hand: every number in the fragments
is formatted here from those records.

  TABLE_ABSOLUTE.tex        absolute linked alarm seconds and alarm runs (main text)
  TABLE_STRUCTURAL.tex      structural sensitivity summary (main text)
  TAB_SIMULATION_HOLD.tex   simulation scenarios A to J, in which joint transport and overlap hold (main text)
  TAB_SIMULATION_BROKEN.tex simulation scenarios K to Q, in which a condition is violated (main text)
  STAB_ALARMSTATE.tex       recorded alarm-state fields of the rows counted and removed, and their spacing
  STAB_LINKSENS.tex         linkage conventions: classification changes and estimates
  STAB_DIFFICULT.tex        configurations that make linkage difficult
  STAB_SPECSENS.tex         cell boundaries and pooling rules
  STAB_TRANSPORT.tex        deliberate departures from reward transport
  STAB_HEATMAP.tex          the cells behind the duration-by-overshoot heat maps
  STAB_AVAILABILITY.tex     recording availability and patient-level dispersion
  STAB_SIMFULL.tex          the nine scenarios of simulate_linked_reward.py, all six estimators
  STAB_SIMEXT.tex           the eight scenarios of simulate_extensions.py, complete comparisons
  REVISION_NUMBERS.json     every number the revised text quotes from these records

With --simulation-only the four simulation tables are written and nothing else is read: they need
no restricted data.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from alarmreplay.paths import TABLES, WORK  # noqa: E402
from alarmreplay.scenarios import GROUPS, PAPER_LETTER, PAPER_ORDER, SHORT_NAME, ext_paper, letters  # noqa: E402

REV = Path(WORK) / "revision"
SIM = ROOT / "simulation" / "results"
EXT = SIM / "_ext_jobs"
OUT = Path(TABLES)

CH = ["ecgResp-numLimit-respRate-low", "spO2-numLimit-satO2-low", "ecg-numLimit-heartRate-high", "ecg-numLimit-heartRate-low"]
CHTEX = {CH[0]: "Respiration rate, low", CH[1]: r"\SpO{}, low", CH[2]: "Heart rate, high", CH[3]: "Heart rate, low"}
CHSHORT = {CH[0]: "RR low", CH[1]: r"\SpO{} low", CH[2]: "HR high", CH[3]: "HR low"}

CONV_LABEL = {
    "default": "Default convention",
    "W10": "Onset window 10 s", "W60": "Onset window 60 s", "W120": "Onset window 120 s", "Winf": "No onset window",
    "touch": "Single-sample contact links", "tol10": "10-s tolerance after the crossing",
    "first": "Earliest overlapped excursion", "split": "Proportional split of the run",
    "g2": "Merge gap 2 s", "g8": "Merge gap 8 s", "g16": "Merge gap 16 s", "g30": "Merge gap 30 s",
    "silinc": "Silenced samples retained",
}
CONV_GROUPS = [("Linkage window (default 30 s)", ["W10", "W60", "W120", "Winf"]),
               ("Overlap criterion and attribution", ["touch", "tol10", "first", "split"]),
               ("Gap that merges excursions and alarm runs (default 4 s)", ["g2", "g8", "g16", "g30"]),
               ("Silencing", ["silinc"])]
SCHEME_LABEL = {
    "default": "Default cells",
    "cells_4s": "4-second duration cells below 120 s", "cells_10s": "10-second duration cells below 120 s",
    "pooled_from_60s": "Pooled cells from 60 s (60, 90, 120, 180, 300, 600 s)",
    "tail_fine": "Finer tails (120, 150, 180, 240, 300, 450, 600, 900, 1800 s)",
    "tail_coarse": "Coarser tails (120, 300 s)", "tail_single": "One pooled tail from 120 s",
    "tail_count_carrier": "Tails carry excursion counts, not seconds",
    "over_coarse": "Overshoot edges 0, 2, 8 steps", "over_binary": "Overshoot edges 0, 2 steps",
    "over_fine": "Overshoot edges 0, 1, 2, 3, 4, 6, 8, 12, 16, 24 steps", "over_shifted": "Overshoot edges 0, 1.5, 3, 6, 12 steps",
    "pool_below_1": "No pooling of sparse joint cells", "pool_below_10": "Joint cells below 10 tuning excursions pooled",
    "pool_below_20": "Joint cells below 20 tuning excursions pooled", "pool_below_50": "Joint cells below 50 tuning excursions pooled",
}
SCHEME_GROUPS = [("Duration cells", ["cells_4s", "cells_10s", "pooled_from_60s"]),
                 ("Pooled tail", ["tail_fine", "tail_coarse", "tail_single", "tail_count_carrier"]),
                 ("Overshoot bins", ["over_coarse", "over_binary", "over_fine", "over_shifted"]),
                 ("Pooling rule for sparse joint cells (default: below 5)", ["pool_below_1", "pool_below_10", "pool_below_20", "pool_below_50"])]
STRATA_LABEL = {"shorter_than_30s": "Excursions shorter than 30 s", "30_to_120s": "Excursions of 30 to 120 s",
                "120s_or_longer": "Excursions of 120 s or longer", "overshoot_below_1_step": "Overshoot below 1 step",
                "overshoot_1_to_4_steps": "Overshoot 1 to 4 steps", "overshoot_4_steps_or_more": "Overshoot 4 steps or more"}

#: scenarios of simulate_extensions.py in the paper's order, with the labels the paper uses:
#: (key, linkage rule, label). The paper letter of each row comes from alarmreplay/scenarios.py.
_EXT = [
    ("NL", "max", "Nonlinear, non-monotone reward"),
    ("DEP015", "max", "Patient effects as unequal as in the application (shape 0.15)"),
    ("DEP030", "max", "\\quad shape 0.30"),
    ("DEP015_n600", "max", "\\quad shape 0.15, 600 patients"),
    ("DEP015_n1200", "max", "\\quad shape 0.15, 1\\,200 patients"),
    ("HILL", "max", "Depth model: duration and overshoot strongly dependent"),
    ("LATCH_LO", "max", "Alarm runs span excursions, short hold; greatest overlap"),
    ("LATCH_LO", "split", "\\quad same data; proportional split"),
    ("LATCH_MID", "max", "Alarm runs span excursions, intermediate hold; greatest overlap"),
    ("LATCH_MID", "split", "\\quad same data; proportional split"),
    ("LATCH_HI", "max", "Alarm runs span excursions, long hold; greatest overlap"),
    ("LATCH_HI", "split", "\\quad same data; proportional split"),
    ("SUP60", "max", "Baseline durations capped at 60 s"),
    ("SUP80", "max", "\\quad capped at 80 s"),
    ("SUP150", "max", "\\quad capped at 150 s"),
    ("SUP200", "max", "\\quad capped at 200 s"),
    ("SUP300", "max", "\\quad capped at 300 s"),
    ("SUPNL100", "max", "Declining tail reward, baseline capped at 100 s"),
    ("SUPNL150", "max", "\\quad capped at 150 s"),
    ("SUPNL300", "max", "\\quad capped at 300 s"),
    ("TR090", "max", "Candidate reward multiplied by 0.90"),
    ("TR095", "max", "\\quad by 0.95"),
    ("TR105", "max", "\\quad by 1.05"),
    ("TR110", "max", "\\quad by 1.10"),
    ("TH06", "max", "Candidate persistence clock 6 s (baseline 8 s)"),
    ("TH10", "max", "\\quad 10 s"),
]
EXT_ROWS = [(ext_paper(key), key, rule, label) for key, rule, label in _EXT]
#: the paper letters of the scenarios of simulate_extensions.py, as 'D, E, ... and Q'
EXT_LETTERS = sorted({letter[0] for letter, _, _, _ in EXT_ROWS})
EXT_LETTERS_TEXT = ", ".join(EXT_LETTERS[:-1]) + " and " + EXT_LETTERS[-1]


#: the same rows with labels short enough for one line each in the main-text tables
MAIN_EXT_LABEL = {
    ("NL", "max"): "Nonlinear, non-monotone reward",
    ("HILL", "max"): "Duration--overshoot dependence",
    ("LATCH_LO", "max"): "Spanning runs: short hold",
    ("LATCH_LO", "split"): "\\quad proportional split",
    ("LATCH_MID", "max"): "Spanning runs: intermediate hold",
    ("LATCH_MID", "split"): "\\quad proportional split",
    ("LATCH_HI", "max"): "Spanning runs: long hold",
    ("LATCH_HI", "split"): "\\quad proportional split",
    ("DEP015", "max"): "Unequal patients (shape 0.15)",
    ("DEP030", "max"): "\\quad shape 0.30",
    ("DEP015_n600", "max"): "\\quad shape 0.15, 600 patients",
    ("DEP015_n1200", "max"): "\\quad shape 0.15, 1\\,200 patients",
    ("SUP60", "max"): "Baseline capped at 60 s",
    ("SUP80", "max"): "\\quad capped at 80 s",
    ("SUP150", "max"): "\\quad capped at 150 s",
    ("SUP200", "max"): "\\quad capped at 200 s",
    ("SUP300", "max"): "\\quad capped at 300 s",
    ("SUPNL100", "max"): "Declining tail, capped at 100 s",
    ("SUPNL150", "max"): "\\quad capped at 150 s",
    ("SUPNL300", "max"): "\\quad capped at 300 s",
    ("TR090", "max"): "Candidate reward $\\times0.90$",
    ("TR095", "max"): "\\quad $\\times0.95$",
    ("TR105", "max"): "\\quad $\\times1.05$",
    ("TR110", "max"): "\\quad $\\times1.10$",
    ("TH06", "max"): "Candidate clock 6 s (8 s in force)",
    ("TH10", "max"): "\\quad 10 s",
}


# ------------------------------------------------------------------------------------ formatting
def num(x, nd=0):
    """A number with thin-space thousands separators."""
    if x is None:
        return "---"
    s = f"{abs(x):,.{nd}f}".replace(",", r"\,")
    return ("$-$" if x < 0 else "") + s


def f(x, nd=1, plus=False):
    if x is None:
        return "---"
    s = f"{abs(x):.{nd}f}"
    if float(s) == 0.0:
        return s
    return ("$-$" if x < 0 else ("+" if plus else "")) + s


def ci(c, nd=1):
    if c is None or c[0] is None:
        return "---"
    return f"{f(c[0], nd)} to {f(c[1], nd)}"


def pc(x, nd=1):
    return "---" if x is None else f"{100 * x:.{nd}f}"


def write(name, lines):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text("\n".join(lines) + "\n")
    print(f"  wrote {name}")


def ext(stem):
    p = EXT / f"{stem}.json"
    return json.loads(p.read_text()) if p.exists() else None


# ------------------------------------------------------------------------------------- main text
#: a label column that wraps, with the continuation lines hung under the first
HANG = r">{\raggedright\arraybackslash\hangindent=1.2em\hangafter=1}"


def lt_open(cols, size=r"\footnotesize"):
    r"""Open a longtable set to the full line width.

    The slack is spread between the columns (\extracolsep), so the table is exactly as wide as the
    text block whatever its content, and a header row can span it with a p{\linewidth} cell.
    """
    # \LTright carries a first-order stretch: the second-order stretch between the columns still takes
    # all the slack, and the caption box, which is set against \LTright, is then not reported overfull.
    return ["{" + size + r"\setlength\LTleft{0pt}\setlength\LTright{0pt plus 1fil}",
            r"\begin{longtable}{@{\extracolsep{\fill}}" + cols + "@{}}"]


def span_row(text):
    """A heading line across a page-wide longtable, set outside the columns so that it widens none of them."""
    return r"\noalign{\penalty-200\vskip2pt\hbox{\parbox{\linewidth}{\raggedright\strut " + text + r"\strut}}\nobreak\vskip1pt}"


LT_CLOSE = [r"\end{longtable}", "}"]


def table_absolute(L):
    rows = []
    D = {ch: L["channels"][ch]["conventions"]["default"] for ch in CH}

    def line(label, fn, indent=False):
        rows.append(("\\quad " if indent else "") + label + " & " + " & ".join(fn(D[ch]) for ch in CH) + r"\\")

    line("Patients / admissions", lambda d: f"{num(d['n_patients'])} / {num(d['n_admissions'])}")
    line("Monitored hours", lambda d: num(d["monitored_hours_eligible"]))
    rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Recorded at the limit in force (observed alarm states)}}\\")
    line("Alarm runs", lambda d: num(d["n_alarm_runs"]), True)
    line("Alarm seconds", lambda d: num(d["alarm_seconds"]), True)
    line("Alarm seconds per 100 monitored hours", lambda d: num(d["per_100_monitored_hours"]["all_alarm_seconds"]), True)
    rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Attributed to excursions by the linkage rule (linked)}}\\")
    line("Linked runs", lambda d: num(d["linked_runs"]["observed"]), True)
    line("Linked alarm seconds", lambda d: num(d["linked_seconds"]["observed"]), True)
    line("Linked seconds per 100 monitored hours", lambda d: num(d["per_100_monitored_hours"]["linked_alarm_seconds_observed"]), True)
    line("Unlinked runs", lambda d: num(d["unlinked_runs"]), True)
    line("Unlinked alarm seconds (share of recorded)", lambda d: f"{num(d['unlinked_alarm_seconds'])} ({pc(d['unlinked_share_of_alarm_seconds'], 0)}\\%)", True)
    for key, lab in (("duration", "duration-only"), ("feature", "feature-augmented")):
        rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Standardised to one step less stringent, " + lab + r" specification}}\\")
        line("Linked alarm seconds", lambda d, k=key: num(d["linked_seconds"]["standardised_candidate"][k]), True)
        line("Linked seconds per 100 monitored hours", lambda d, k=key: num(d["per_100_monitored_hours"]["linked_alarm_seconds_candidate"][k]), True)
        line("\\quad 95\\% sampling interval", lambda d, k=key: " to ".join(num(x) for x in d["per_100_monitored_hours"]["linked_alarm_seconds_candidate_CI"][k]), True)
        line("Linked runs", lambda d, k=key: num(d["linked_runs"]["standardised_candidate"][k]), True)
        line("Reduction in linked runs (\\%)", lambda d, k=key: f(d['linked_runs']['reduction_pct'][k]), True)
        line("\\quad 95\\% sampling interval", lambda d, k=key: ci(d['linked_runs']['reduction_CI'][k]), True)
    rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Reduction in total recorded alarm seconds if unlinked seconds did not change (\%)}}\\")
    line("Duration-only / feature-augmented", lambda d: f"{f(d['total_recorded_reduction_pct']['duration']['unlinked_unchanged'])} / {f(d['total_recorded_reduction_pct']['feature']['unlinked_unchanged'])}", True)
    head = [r"\begin{table}[!htbp]\centering\small",
            r"\caption{Absolute linked alarm time and alarm runs behind the one-step comparisons, on the analysis subsample. Standardised rows are estimates conditional on the stated transport specification; intervals are 95\% patient-cluster bootstrap sampling intervals (" + str(L["n_bootstrap"]) + r" resamples) and do not cover structural uncertainty.}",
            r"\label{tab:absolute}",
            r"\begin{tabular}{@{}" + HANG + r"p{6.0cm}rrrr@{}}\toprule",
            " & " + " & ".join(CHSHORT[ch] for ch in CH) + r"\\\midrule"]
    tail = [r"\bottomrule\end{tabular}",
            r"\tightnote{RR, respiration rate; HR, heart rate. Monitored hours count two-second measurement samples with a recorded limit in force and the alarm not audio-paused, on admissions with at least one alarm record on the channel. An alarm run is a sequence of alarm records, enabled and with audio not paused, no more than four seconds apart; its alarm seconds are its last time stamp minus its first plus the nominal two seconds, not a count of records (Supplementary Table~\sref{stab:alarmstate}). Linked runs standardised to the candidate limit apply the same cell standardisation to the number of attached runs per excursion. Unlinked alarm seconds are observed only at the limit in force; their behaviour at another limit is not estimated, and the last row shows one explicit assumption about it.}",
            r"\end{table}"]
    write("TABLE_ABSOLUTE.tex", head + rows + tail)


def conv_range(L, ch, key, exclude=()):
    v = [(c, L["channels"][ch]["conventions"][c]["reduction_pct"][key]) for c in L["conventions"] if c != "default" and c not in exclude]
    return min(v, key=lambda t: t[1]), max(v, key=lambda t: t[1])


def table_structural(L, S):
    rows = []
    D = {ch: L["channels"][ch]["conventions"]["default"] for ch in CH}
    T = {ch: S["channels"][ch]["transport"] for ch in CH}
    SP = {ch: S["channels"][ch]["specification"] for ch in CH}

    def line(label, fn):
        rows.append(label + " & " + " & ".join(fn(ch) for ch in CH) + r"\\")

    def pair(a, b, nd=1):
        return f"{f(a, nd)} / {f(b, nd)}"

    line("Replayed reduction", lambda ch: f(D[ch]["reduction_pct"]["replay"]))
    line("Primary estimates", lambda ch: pair(D[ch]["reduction_pct"]["duration"], D[ch]["reduction_pct"]["feature"]))
    line("\\quad 95\\% sampling interval, duration-only", lambda ch: ci(D[ch]["reduction_CI"]["duration"]))
    line("\\quad 95\\% sampling interval, feature-augmented", lambda ch: ci(D[ch]["reduction_CI"]["feature"]))
    rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Alternative linkage conventions (13 conventions; lowest to highest estimate)}}\\")

    def crange(ch, key):
        ex = ("W10",) if ch == CH[0] else ()
        lo, hi = conv_range(L, ch, key, ex)
        return f"{f(lo[1])} to {f(hi[1])}" + ("$^{a}$" if ex else "")
    line("\\quad Duration-only", lambda ch: crange(ch, "duration"))
    line("\\quad Feature-augmented", lambda ch: crange(ch, "feature"))
    rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Alternative cell boundaries and pooling rules (15 schemes; lowest to highest estimate)}}\\")

    def srange(ch, key):
        v = [SP[ch][s]["reduction_pct"][key] for s in SP[ch] if s != "default"]
        return f"{f(min(v))} to {f(max(v))}"
    line("\\quad Duration-only", lambda ch: srange(ch, "duration"))
    line("\\quad Feature-augmented", lambda ch: srange(ch, "feature"))
    rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Deliberate departures from reward transport (duration-only / feature-augmented)}}\\")
    line("\\quad Overshoot measured from the limit in force$^{b}$", lambda ch: f(T[ch]['depth_from_limit_in_force']['reduction_pct']))
    line("\\qquad 95\\% sampling interval", lambda ch: ci(T[ch]['depth_from_limit_in_force']['reduction_CI']))
    for lam in ("0.8", "0.9", "1.1", "1.25", "1.5"):
        line(f"\\quad Candidate reward $\\times{lam}$", lambda ch, l=lam: pair(T[ch]["uniform_multiplier"][l]["duration"], T[ch]["uniform_multiplier"][l]["feature"]))
    for dl, lab in (("-4", "4 s earlier"), ("4", "4 s later")):
        line(f"\\quad Alarm onset {lab} at the candidate limit", lambda ch, d=dl: pair(T[ch]["onset_shift_s"][d]["reduction_pct"]["duration"], T[ch]["onset_shift_s"][d]["reduction_pct"]["feature"]))
    rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Reward multiplier at which the conclusion changes (duration-only / feature-augmented)}}\\")
    line("\\quad Calibrated reduction equals the replayed one", lambda ch: pair(T[ch]["tipping_points"]["duration"]["multiplier_at_which_calibration_equals_replay"], T[ch]["tipping_points"]["feature"]["multiplier_at_which_calibration_equals_replay"], 2))
    line("\\quad Reduction is halved", lambda ch: pair(T[ch]["tipping_points"]["duration"]["multiplier_at_which_reduction_is_halved"], T[ch]["tipping_points"]["feature"]["multiplier_at_which_reduction_is_halved"], 2))
    line("\\quad Reduction is zero", lambda ch: pair(T[ch]["tipping_points"]["duration"]["multiplier_at_which_reduction_is_zero"], T[ch]["tipping_points"]["feature"]["multiplier_at_which_reduction_is_zero"], 2))
    w10 = L["channels"][CH[0]]["conventions"]["W10"]
    head = [r"\begin{table}[!htbp]\centering\small",
            r"\caption{Structural sensitivity of the one-step less stringent comparison: estimated percentage reduction in linked alarm-time burden when the linkage convention, the cell specification or the transport assumption is changed. None of these rows is a confidence interval or a bound for the candidate linked alarm-time burden.}",
            r"\label{tab:structural}",
            r"\begin{tabular}{@{}" + HANG + r"p{7.2cm}rrrr@{}}\toprule",
            " & " + " & ".join(CHSHORT[ch] for ch in CH) + r"\\\midrule"]
    tail = [r"\bottomrule\end{tabular}",
            r"\tightnote{RR, respiration rate; HR, heart rate. Entries are percentage reductions unless stated; paired entries are duration-only / feature-augmented. Sampling intervals are 95\% patient-cluster bootstrap intervals (" + str(L["n_bootstrap"]) + r" resamples) conditional on the specification. The reward multiplier $\lambda$ replaces the transported reward $a_0$ by $\lambda a_0$ at the candidate limit, so the reduction becomes $100(1-\lambda\widehat\theta)$; $\lambda>1$ means more linked alarm time per candidate excursion than transport assumes. Complete results are in Supplementary Sections~\sref{s:linksens}--\sref{s:transens}. "
            + r"$^{a}$A 10-second onset window is shorter than this alarm's own onset delay (median 18 seconds) and leaves " + pc(w10["unlinked_share_of_alarm_seconds"], 0) + r"\% of its alarm time unlinked; it is excluded from the range (estimates " + f(w10["reduction_pct"]["duration"]) + r" and " + f(w10["reduction_pct"]["feature"]) + r"). "
            + r"$^{b}$A third specification: each candidate excursion keeps the overshoot it has relative to the limit in force (one step more than relative to the candidate limit); a single estimate, not a pair.}",
            r"\end{table}"]
    write("TABLE_STRUCTURAL.tex", head + rows + tail)


#: labels of the scenarios of simulate_linked_reward.py in the main-text tables, by simulation key
MAIN_BASE_LABEL = {"A": "Reference law", "G": "Stronger patient dependence", "D": "Pooled-cell heterogeneity",
                   "B": "Overshoot and composition shift", "C": "Sparse feature cells (60 patients)",
                   "I": "Duration-dependent zero inflation", "J": "Feature-dependent zero inflation",
                   "E": "Baseline capped at 100 s", "F": "Candidate reward $\\times0.80$"}


def sim_rows(R):
    """Every row of the two main-text simulation tables in the paper's order: (letter, label, record)."""
    rows = [(PAPER_LETTER[sc], MAIN_BASE_LABEL[sc], R[sc]) for sc in PAPER_ORDER]
    for letter, key, rule, label in EXT_ROWS:
        r = ext(key if rule == "max" else f"{key}_{rule}")
        if r is not None:
            rows.append((letter, MAIN_EXT_LABEL[(key, rule)], r))
    return sorted(rows, key=lambda row: row[0])      # stable: the rows of one scenario keep their order


def table_sim_groups(R):
    """The two main-text tables: the groups of the design table in which joint transport and overlap
    hold (scenarios A to J), and those in which a condition is violated (K to Q), in one layout."""
    rows = sim_rows(R)

    def body(groups):
        out = []
        for gi, (title, ls) in enumerate(groups):
            if gi:
                out.append(r"\addlinespace")
            out.append(r"\multicolumn{8}{@{}l}{\emph{" + title + r"}}\\")
            last = None
            for letter, label, r in rows:
                if letter[0] not in ls:
                    continue
                d, z = r["lrc_d"], r["lrc_dz_pre"]
                out.append((r"\addlinespace[1.5pt]" + "\n" if last is not None and letter != last else "")
                           + f"{letter if letter != last else ''} & {label} & {f(r['_truth'], 1)} & {f(r['replay']['bias'], 2)} & "
                           f"{f(d['bias'], 2)} ({d['mcse_bias']:.2f}) & {d['coverage']:.3f} ({d['mcse_coverage']:.3f}) & "
                           f"{f(z['bias'], 2)} ({z['mcse_bias']:.2f}) & {z['coverage']:.3f} ({z['mcse_coverage']:.3f})" + r"\\")
                last = letter
        return out

    def head(caption, label, place):
        return [r"\begin{table}[" + place + r"]\centering\footnotesize\setlength{\tabcolsep}{3.2pt}",
                r"\caption{" + caption + "}",
                r"\label{" + label + "}",
                r"\begin{tabular}{@{}l" + HANG + r"p{5.1cm}rrrrrr@{}}\toprule",
                r" & & & & \multicolumn{2}{c}{Duration-only} & \multicolumn{2}{c}{Feature-augmented}\\\cmidrule(lr){5-6}\cmidrule(l){7-8}",
                r" & & & Replay & Bias & Coverage & Bias & Coverage\\",
                r" & Scenario & Truth & bias & (MCSE) & (MCSE) & (MCSE) & (MCSE)\\\midrule"]

    hold, broken = GROUPS[:2], GROUPS[2:]
    # the captions and notes below name scenarios by letter: stop if the lettering has moved
    assert [ls[0] for _, ls in hold] == ["A", "F"] and hold[-1][1][-1] == "J" and broken[0][1] == ["K"] and broken[-1][1][-1] == "Q"
    assert letters(["B", "C", "J"]) == "F, G and I" and letters(["E", "F"]) == "L and O"
    assert [ext_paper(k) for k in ("HILL", "LATCH_LO", "SUP60", "SUPNL100", "TR090", "TH06")] == ["J", "K1", "M", "N", "P", "Q"]
    write("TAB_SIMULATION_HOLD.tex",
          head(r"Simulation performance in scenarios A to J of Table~\ref{tab:simdesign}, in which joint transport and overlap hold: "
               r"the true reduction, the bias of uncorrected replay, and the bias and coverage of the two calibrated estimators, "
               r"with Monte Carlo standard errors (MCSE) in parentheses.", "tab:sim", "htbp")
          + body(hold)
          + [r"\bottomrule\end{tabular}",
             r"\tightnote{Truth is the population percentage reduction in linked alarm-time burden; bias is in percentage points. "
             r"Each row uses 500 replicates, the first 400 with 200 patient bootstrap resamples, and 300 patients unless stated. "
             r"The MCSE of the bias combines the replicate and population-truth Monte Carlo errors; the MCSE of coverage is binomial. "
             r"The feature map is selected on an independent sample. Nominal coverage is 0.95; replay has no interval. "
             r"In F, G, I and J duration transport fails by construction, so the duration-only estimator is not expected to be unbiased; "
             r"in J joint transport holds up to the coarsening of a continuous depth into four classes. "
             r"Root mean squared errors and the other estimators are in Supplementary Section~\sref{s:simsupp}.}",
             r"\end{table}"])
    write("TAB_SIMULATION_BROKEN.tex",
          head(r"Simulation performance in scenarios K to Q of Table~\ref{tab:simdesign}, in which a condition for calibration is violated, "
               r"in most of them by degrees. Columns are as in Table~\ref{tab:sim}.", "tab:simext", "!htbp")
          + body(broken)
          + [r"\bottomrule\end{tabular}",
             r"\tightnote{Truth is the population percentage reduction in linked alarm-time burden (negative values are increases); "
             r"bias is in percentage points. Replicates, resamples and patient counts are as in Table~\ref{tab:sim}. "
             r"In K the alarm stream and the linkage rule are simulated, so that alarm runs span several excursions and an excursion's reward "
             r"depends on its neighbours; a run is attached to the excursion of greatest overlap unless the row says it is split in proportion to overlap. "
             r"L, M and N remove baseline support for long durations by capping baseline durations; O, P and Q change the reward, "
             r"or the persistence clock, at the candidate limit. In K, L, M (caps of 60 and 80 seconds), N (100 seconds), O, P and Q the conditions "
             r"for calibration are violated by construction and the sampling intervals are not expected to cover.}",
             r"\end{table}"])


def ext_diag(key, r):
    d = r["_sample_diagnostics"]; g = r["_diagnostics"]
    if key.startswith("LATCH"):
        return f"{pc(d['share_runs_spanning_baseline'])}\\% of runs, {pc(d['share_run_seconds_spanning_baseline'])}\\% of alarm time span $\\geq2$ excursions"
    if key.startswith("SUP"):
        return f"{pc(d['share_candidate_seconds_beyond_baseline_range'])}\\% of candidate time beyond the baseline range; {pc(g['unsupported_share'])}\\% in cells empty at baseline"
    if key.startswith("DEP"):
        return f"CV of excursions per patient {d['cv_excursions_per_patient']:.2f}; top tenth of patients {pc(d['share_excursions_from_top_tenth'], 0)}\\%"
    if key == "HILL":
        return f"rank correlation of duration and depth {d['spearman_duration_depth']:.2f}; {pc(d['share_excursions_removed'], 0)}\\% of excursions removed"
    return ""


def stab_alarmstate(L, Dsc):
    """Two panels: the recorded state fields of the alarm records, and how the kept records are spaced."""
    rows = []
    for ch in CH:
        a = L["channels"][ch]["conventions"]["default"]["alarm_rows"]
        flags = ", ".join(f"\\texttt{{{k}}} ({num(v)})" for k, v in a["by_abnormalFlags"].items())
        st = a["by_inactivationState"]
        rows.append(f"{CHTEX[ch]} & {num(a['n_rows'])} & {flags} & {num(st.get('enabled', 0))} & {num(st.get('audio-paused', 0))} & "
                    f"{pc(a['removed_silenced'] / a['n_rows'])}\\% & {num(a['by_sil'].get('True', 0))}" + r"\\")
    rows2 = []
    for ch in CH:
        z = Dsc["channels"][ch]["alarm_record_spacing"]; d0 = L["channels"][ch]["conventions"]["default"]
        a = d0["alarm_rows"]
        # the spacing scan and the linkage scan must describe the same records, runs and seconds
        assert z["records"] == a["counted_enabled_not_silenced"], (ch, "kept records")
        assert z["audio_paused_records_removed"] == a["n_rows"] - a["counted_enabled_not_silenced"], (ch, "removed records")
        assert z["alarm_runs"] == d0["n_alarm_runs"] and abs(z["alarm_seconds"] - d0["alarm_seconds"]) < 0.5, (ch, "runs and seconds")
        g = z["share_of_them_by_gap_seconds"]
        rows2.append(" & ".join([CHTEX[ch], num(z["records"]), num(z["distinct_time_stamps"]),
                                 pc(z["share_of_time_stamps_with_more_than_one_record"]), pc(g["1"]), pc(g["2"]),
                                 num(z["alarm_runs"]), num(z["alarm_seconds"]), f"{z['alarm_seconds_per_record']:.2f}"]) + r"\\")
    head = [r"\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}",
            r"\caption{Recorded alarm-state fields, and the spacing of the alarm records, on the four channels (analysis subsample). An alarm record is a row of the alarm log, written while the monitor reports the alarm condition as active; records are nominally two seconds apart. Upper panel: the analysis keeps records in the \texttt{enabled} state and removes those in the \texttt{audio-paused} state, which coincide exactly with the records flagged as silenced. Lower panel: the kept records are not all two seconds apart, so alarm-active time is measured from the runs they form and never by counting records.}",
            r"\label{stab:alarmstate}",
            r"\begin{tabular}{@{}lrlrrrr@{}}\toprule",
            r" & Alarm & & \multicolumn{2}{c}{Inactivation state} & Removed & Silence \\\cmidrule(lr){4-5}",
            r"Channel & records & Flags (records) & enabled & audio-paused & share & flag set\\\midrule"]
    mid = [r"\bottomrule\end{tabular}", "", r"\vspace{8pt}",
           r"\setlength{\tabcolsep}{3.5pt}\begin{tabular}{@{}lrrrrrrrr@{}}\toprule",
           r" & Records & Distinct & More than & \multicolumn{2}{c}{Gaps within} & Alarm & Alarm-active & Seconds\\",
           r" & kept & time & one record & \multicolumn{2}{c}{a run (\%)} & runs & seconds & per\\\cmidrule(lr){5-6}",
           r"Channel & & stamps & (\%) & 1 s & 2 s & & & record\\\midrule"]
    tail = [r"\bottomrule\end{tabular}",
            r"\tightnote{Flags are the release's \texttt{abnormalFlags} field: direction (L low, H high), priority (PN, which the data dictionary defines as no priority) and type (SP physiological). No record on these channels carries another priority code, so alarm priority cannot be analysed. The release holds no field recording whether a tone sounded, at what volume, at which station, or whether anyone responded. Lower panel: time stamps are read to the whole second. A run is a maximal sequence of kept records no more than four seconds apart, and its alarm-active time is its last time stamp minus its first plus the nominal two seconds. Gaps are between successive distinct time stamps inside a run; those not shown are of 3 or 4 seconds. Why some records are one second apart or share a time stamp is not documented.}",
            r"\end{table}"]
    write("STAB_ALARMSTATE.tex", head + rows + mid + rows2 + tail)


def stab_linksens(L):
    """Two tables: how the classification changes under each convention, and how the estimates change."""
    # ---- classification
    rows = []
    for ch in CH:
        C = L["channels"][ch]["conventions"]
        d0 = C["default"]
        rows.append(span_row(r"\textbf{" + CHTEX[ch] + r"}: " + f"{num(d0['n_excursions'])} excursions, {num(d0['n_alarm_runs'])} alarm runs and {num(d0['alarm_seconds'])} alarm seconds under the default convention"))

        def one(name, c):
            rs = c.get("runs_linked_status_changed_share"); ra = c.get("runs_attributed_differently_share")
            dash = name == "default"
            rows.append(" & ".join([CONV_LABEL[name], pc(c["linked_excursion_share"]), pc(c["unlinked_share_of_alarm_seconds"]),
                                    "---" if dash else pc(c["alarm_records_reclassified_share"]),
                                    "---" if dash else pc(c["default_excursions_with_changed_reward_share"]),
                                    "---" if (dash or rs is None) else pc(rs),
                                    "---" if (dash or ra is None) else pc(ra)]) + r"\\")
        one("default", d0)
        for _g, names in CONV_GROUPS:
            for n in names:
                one(n, C[n])
        rows.append(r"\addlinespace")
    hdr = (r"\toprule & Linked & Unlinked & Alarm records & Excursions & \multicolumn{2}{c}{Alarm runs changed}\\\cmidrule(l){6-7}" + "\n"
           r"Convention & excursions & alarm time & reclassified & changed & status & attribution\\\midrule")
    out = lt_open(HANG + "p{5.4cm}rrrrrr") + [
        r"\caption{How the classification of alarms and excursions changes under alternative linkage conventions, one component changed at a time from the default (analysis subsample). All entries are percentages. Linked excursions: share of excursions with a linked alarm. Unlinked alarm time: share of recorded alarm seconds attached to no excursion. Alarm records reclassified: share of the default convention's alarm records (enabled, not audio-paused) that lie in a linked run under one convention and in an unlinked run under the other. Excursions changed: share of the default convention's excursions that no longer exist with the same endpoints or whose reward differs. Alarm runs changed: share of alarm runs whose linked status changed, and share attached to a different excursion or divided among several; both are defined only where the runs themselves are unchanged, which excludes the merge-gap and silencing conventions.}\label{stab:linkclass}\\",
        hdr + r"\endfirsthead", hdr + r"\endhead", r"\bottomrule\endfoot"] + rows + LT_CLOSE
    # ---- estimates
    rows = []
    for ch in CH:
        C = L["channels"][ch]["conventions"]
        d0 = C["default"]
        rows.append(r"\multicolumn{6}{@{}l}{\textbf{" + CHTEX[ch] + r"}}\\")

        def est(name, c):
            dd = c.get("difference_from_default_pct"); dc = c.get("difference_from_default_CI")
            rows.append(" & ".join([CONV_LABEL[name], f(c["reduction_pct"]["replay"]),
                                    f"{f(c['reduction_pct']['duration'])} ({ci(c['reduction_CI']['duration'])})",
                                    "---" if dd is None else f"{f(dd['duration'], 2, True)} ({ci(dc['duration'], 2)})",
                                    f"{f(c['reduction_pct']['feature'])} ({ci(c['reduction_CI']['feature'])})",
                                    "---" if dd is None else f"{f(dd['feature'], 2, True)} ({ci(dc['feature'], 2)})"]) + r"\\")
        est("default", d0)
        for _g, names in CONV_GROUPS:
            for n in names:
                est(n, C[n])
        rows.append(r"\addlinespace")
    cols = r"@{}>{\raggedright\arraybackslash}p{5.6cm}rllll@{}"
    hdr = (r"\toprule & & \multicolumn{2}{c}{Duration-only} & \multicolumn{2}{c}{Feature-augmented}\\\cmidrule(lr){3-4}\cmidrule(l){5-6}" + "\n"
           r"Convention & Replay & Reduction (95\% CI) & Change (95\% CI) & Reduction (95\% CI) & Change (95\% CI)\\\midrule")
    out += ["", r"\begin{landscape}\footnotesize\setlength{\tabcolsep}{6pt}",
            r"\begin{longtable}{" + cols + "}",
            r"\caption{Estimates under alternative linkage conventions, one component changed at a time from the default. Entries are percentage reductions in linked alarm-time burden at one step less stringent, each conditional on its convention and transport specification; replay is the uncorrected reduction in threshold-crossing time under the convention's own excursions. Intervals are 95\% patient-cluster bootstrap sampling intervals (" + str(L["n_bootstrap"]) + r" resamples). The change from the default, in percentage points, uses the same resampled patients, so its interval is paired.}\label{stab:linksens}\\",
            hdr + r"\endfirsthead", hdr + r"\endhead", r"\bottomrule\endfoot"] + rows + [r"\end{longtable}", r"\end{landscape}"]
    write("STAB_LINKSENS.tex", out)



def stab_difficult(L):
    D = {ch: L["channels"][ch]["conventions"]["default"]["difficult_configurations"] for ch in CH}
    A = {ch: L["channels"][ch]["conventions"]["default"] for ch in CH}
    rows = []

    def line(label, fn):
        rows.append(label + " & " + " & ".join(fn(ch) for ch in CH) + r"\\")

    def share(a, b):
        return f"{num(a)} ({pc(a / b)}\\%)"

    rows.append(r"\multicolumn{5}{@{}l}{\emph{Linked alarm runs}}\\")
    line("\\quad All linked runs", lambda ch: num(D[ch]["linked_runs"]))
    line("\\qquad their seconds", lambda ch: num(D[ch]["linked_run_seconds"]))
    line("\\quad Overlapping two or more excursions", lambda ch: share(D[ch]["runs_overlapping_two_or_more_excursions"], D[ch]["linked_runs"]))
    line("\\qquad their seconds (share of linked seconds)", lambda ch: share(D[ch]["their_seconds"], D[ch]["linked_run_seconds"]))
    line("\\quad Continuing after their excursion's last crossing", lambda ch: share(D[ch]["runs_outlasting_their_excursion"], D[ch]["linked_runs"]))
    line("\\qquad by more than 10 s", lambda ch: share(D[ch]["runs_outlasting_by_more_than_10s"], D[ch]["linked_runs"]))
    line("\\qquad seconds recorded after the last crossing", lambda ch: share(D[ch]["seconds_recorded_after_the_last_crossing"], D[ch]["linked_run_seconds"]))
    line("\\quad Starting before their excursion's first crossing", lambda ch: share(D[ch]["runs_starting_before_their_excursion"], D[ch]["linked_runs"]))
    rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Excursions}}\\")
    line("\\quad With more than one attached run", lambda ch: share(D[ch]["excursions_with_more_than_one_run"], A[ch]["n_excursions"]))
    line("\\quad Bridging an interruption of the crossing", lambda ch: share(D[ch]["excursions_bridging_a_gap"], A[ch]["n_excursions"]))
    rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Unlinked alarm runs}}\\")
    line("\\quad All unlinked runs", lambda ch: num(D[ch]["unlinked_runs"]))
    line("\\qquad their seconds", lambda ch: num(D[ch]["unlinked_seconds"]))
    for k, lab in (("unlinked_overlapping_only_an_excursion_begun_more_than_30s_earlier", "Overlapping only an excursion begun more than 30 s before the run"),
                   ("unlinked_sharing_one_sample_only", "Sharing a single sample with an excursion"),
                   ("unlinked_overlapping_no_excursion", "Overlapping no excursion")):
        line("\\quad " + lab, lambda ch, k=k: share(D[ch][k][0], D[ch]["unlinked_runs"]))
        line("\\qquad their seconds (share of unlinked seconds)", lambda ch, k=k: share(D[ch][k][1], D[ch]["unlinked_seconds"]))
    head = [r"\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}",
            r"\caption{How often the configurations that make linkage difficult occur under the default convention (analysis subsample). Counts, with shares of the stated total in parentheses.}",
            r"\label{stab:difficult}",
            r"\begin{tabular}{@{}" + HANG + r"p{5.7cm}rrrr@{}}\toprule",
            " & " + " & ".join(CHSHORT[ch] for ch in CH) + r"\\\midrule"]
    tail = [r"\bottomrule\end{tabular}",
            r"\tightnote{RR, respiration rate; HR, heart rate. Shares of runs are of all linked, or all unlinked, runs; shares of excursions are of all excursions. A run overlapping two or more excursions is attached whole to the one of greatest overlap; the others keep whatever other runs attach to them, or zero. A run continuing after the last crossing sample contributes its whole duration to the reward, which is how an individual excursion's reward can exceed its duration. Sharing a single sample is an endpoint overlap of zero, which the default rule does not link.}",
            r"\end{table}"]
    write("STAB_DIFFICULT.tex", head + rows + tail)


def stab_specsens(S):
    rows = []
    for ch in CH:
        SP = S["channels"][ch]["specification"]
        rows.append(r"\multicolumn{7}{@{}l}{\textbf{" + CHTEX[ch] + r"}}\\")

        def one(name):
            c = SP[name]; dd = c.get("difference_from_default_pct"); dc = c.get("difference_from_default_CI")
            rows.append(" & ".join([
                SCHEME_LABEL[name], f"{c['joint_cells_retained']} / {c['joint_cells_total']}", pc(c["candidate_seconds_in_pooled_joint_cells_share"]),
                f"{f(c['reduction_pct']['duration'])} ({ci(c['reduction_CI']['duration'])})",
                "---" if dd is None else f"{f(dd['duration'], 2, True)} ({ci(dc['duration'], 2)})",
                f"{f(c['reduction_pct']['feature'])} ({ci(c['reduction_CI']['feature'])})",
                "---" if dd is None else f"{f(dd['feature'], 2, True)} ({ci(dc['feature'], 2)})"]) + r"\\")
        one("default")
        for _g, names in SCHEME_GROUPS:
            for n in names:
                one(n)
        rows.append(r"\addlinespace")
    cols = r"@{}>{\raggedright\arraybackslash}p{6.2cm}rrllll@{}"
    hdr = (r"\toprule & Joint cells & Candidate time & \multicolumn{2}{c}{Duration-only} & \multicolumn{2}{c}{Feature-augmented}\\\cmidrule(lr){4-5}\cmidrule(l){6-7}" + "\n"
           r"Cell scheme & kept / all & coarsened (\%) & Reduction (95\% CI) & Change (95\% CI) & Reduction (95\% CI) & Change (95\% CI)\\\midrule")
    head = [r"\begin{landscape}\scriptsize\setlength{\tabcolsep}{3.5pt}",
            r"\begin{longtable}{" + cols + "}",
            r"\caption{Sensitivity to cell boundaries and pooling rules, one component changed at a time from the default (two-second duration cells below 120 seconds; pooled tails from 120, 180, 300 and 600 seconds carrying seconds; overshoot edges 0, 1, 2, 4, 8 and 16 steps; joint cells with fewer than five tuning excursions read from the duration-only rate). For every scheme the joint-cell map is selected again on the tuning subsample by the same rule and held fixed. Joint cells: cells keeping their own reward over all cells. Candidate time coarsened: share of candidate replayed seconds in joint cells read from the duration-only rate. Intervals are 95\% patient-cluster bootstrap sampling intervals (" + str(S["n_bootstrap"]) + r" resamples); the change from the default is paired.}\label{stab:specsens}\\",
            hdr + r"\endfirsthead", hdr + r"\endhead", r"\bottomrule\endfoot"]
    write("STAB_SPECSENS.tex", head + rows + [r"\end{longtable}", r"\end{landscape}"])


def stab_transport(S):
    T = {ch: S["channels"][ch]["transport"] for ch in CH}
    out = []
    # panel A: uniform multiplier
    out += [r"\begin{table}[htbp]\centering\scriptsize\setlength{\tabcolsep}{3pt}",
            r"\caption{Deliberate departures from reward transport at one step less stringent. Panel A multiplies the transported reward of every candidate excursion by $\lambda$; panel B shifts the onset of every linked alarm at the candidate limit by $\delta$ seconds while its end stays where it is, a delay-type departure that weighs on short excursions most. Entries are percentage reductions in linked alarm-time burden with 95\% patient-cluster bootstrap sampling intervals (" + str(S["n_bootstrap"]) + r" resamples) conditional on the departure.}",
            r"\label{stab:transport}",
            r"\begin{tabular}{@{}lllll@{}}\toprule",
            " & " + " & ".join(CHSHORT[ch] for ch in CH) + r"\\\midrule"]
    for key, lab in (("duration", "Duration-only"), ("feature", "Feature-augmented")):
        out.append(r"\multicolumn{5}{@{}l}{\emph{A. Reward multiplier $\lambda$, " + lab.lower() + r"}}\\")
        for lam in S["lambdas"]:
            l = str(lam)
            out.append(f"$\\lambda={lam:g}$" + (" (transport)" if lam == 1.0 else "") + " & " + " & ".join(
                f"{f(T[ch]['uniform_multiplier'][l][key])} ({ci(T[ch]['uniform_multiplier_CI'][l][key])})" for ch in CH) + r"\\")
        out.append(r"\addlinespace")
    for key, lab in (("duration", "Duration-only"), ("feature", "Feature-augmented")):
        out.append(r"\multicolumn{5}{@{}l}{\emph{B. Onset shift $\delta$ at the candidate limit, " + lab.lower() + r"}}\\")
        for dl in S["delays_s"]:
            d = str(dl)
            out.append(f"$\\delta={'+' if dl > 0 else '-'}{abs(dl)}$ s ({'later' if dl > 0 else 'earlier'})" + " & " + " & ".join(
                f"{f(T[ch]['onset_shift_s'][d]['reduction_pct'][key])} ({ci(T[ch]['onset_shift_s'][d]['reduction_CI'][key])})" for ch in CH) + r"\\")
        out.append(r"\addlinespace")
    out += [r"\bottomrule\end{tabular}",
            r"\tightnote{RR, respiration rate; HR, heart rate. With $\widehat\theta$ the estimated candidate-to-baseline ratio of linked alarm-time burden, the reduction under multiplier $\lambda$ is $100(1-\lambda\widehat\theta)$ exactly. A positive $\delta$ removes up to $\delta$ seconds from every linked excursion's transported reward and a negative one adds $|\delta|$ seconds to it; the multipliers these shifts imply are in Table~\ref{stab:tipping}.}",
            r"\end{table}", ""]
    # tipping points and third specification
    out += [r"\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}",
            r"\caption{Where the conclusions change, and a third transport specification. Upper block: the reward multiplier $\lambda$ at which the calibrated reduction equals the replayed one, is halved, or is zero. Middle block: the multiplier implied by an onset shift of $\delta$ seconds. In both, entries are duration-only / feature-augmented. Lower block: the feature-augmented estimate recomputed with each candidate excursion's overshoot measured from the limit in force and not from the candidate limit.}",
            r"\label{stab:tipping}",
            r"\begin{tabular}{@{}" + HANG + r"p{6.4cm}rrrr@{}}\toprule",
            " & " + " & ".join(CHSHORT[ch] for ch in CH) + r"\\\midrule",
            r"\multicolumn{5}{@{}l}{\emph{Multiplier at which\ldots}}\\"]
    for k, lab in (("multiplier_at_which_calibration_equals_replay", "the calibrated reduction equals the replayed one"),
                   ("multiplier_at_which_reduction_is_halved", "the reduction is halved"),
                   ("multiplier_at_which_reduction_is_zero", "the reduction is zero")):
        out.append("\\quad " + lab + " & " + " & ".join(f"{T[ch]['tipping_points']['duration'][k]:.2f} / {T[ch]['tipping_points']['feature'][k]:.2f}" for ch in CH) + r"\\")
    for key, lab in (("duration", "duration-only"), ("feature", "feature-augmented")):
        out.append("\\qquad 95\\% sampling interval of the last row, " + lab + " & " + " & ".join(
            ci(T[ch]['tipping_points'][key]['CI_zero'], 2) for ch in CH) + r"\\")
    out.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Multiplier implied by an onset shift}}\\")
    for dl in S["delays_s"]:
        d = str(dl)
        out.append(f"\\quad $\\delta={'+' if dl > 0 else '-'}{abs(dl)}$ s" + " & " + " & ".join(
            f"{T[ch]['onset_shift_s'][d]['implied_multiplier']['duration']:.2f} / {T[ch]['onset_shift_s'][d]['implied_multiplier']['feature']:.2f}" for ch in CH) + r"\\")
    out.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Overshoot measured from the limit in force}}\\")
    out.append("\\quad Reduction (\\%)" + " & " + " & ".join(f(T[ch]['depth_from_limit_in_force']['reduction_pct']) for ch in CH) + r"\\")
    out.append("\\qquad 95\\% sampling interval" + " & " + " & ".join(ci(T[ch]['depth_from_limit_in_force']['reduction_CI']) for ch in CH) + r"\\")
    out.append("\\quad Change from the feature-augmented estimate (points)" + " & " + " & ".join(f(T[ch]['depth_from_limit_in_force']['difference_from_feature_pct'], 2, True) for ch in CH) + r"\\")
    out.append("\\qquad 95\\% sampling interval, paired" + " & " + " & ".join(ci(T[ch]['depth_from_limit_in_force']['difference_CI'], 2) for ch in CH) + r"\\")
    out.append("\\quad Implied multiplier" + " & " + " & ".join(f"{T[ch]['depth_from_limit_in_force']['implied_multiplier']:.2f}" for ch in CH) + r"\\")
    out += [r"\bottomrule\end{tabular}",
            r"\tightnote{RR, respiration rate; HR, heart rate. Intervals are 95\% patient-cluster bootstrap sampling intervals (" + str(S["n_bootstrap"]) + r" resamples); the change from the feature-augmented estimate is paired. The primary feature-augmented specification gives a candidate excursion the reward of baseline excursions with the same duration and the same overshoot beyond the limit each was judged against; the specification in the lower block gives it the reward of baseline excursions that reached the same physiological depth.}",
            r"\end{table}", ""]
    # targeted multipliers
    out += [r"\begin{table}[htbp]\centering\scriptsize\setlength{\tabcolsep}{3.5pt}",
            r"\caption{Departures from reward transport confined to one stratum of candidate excursions: the transported reward is multiplied by 0.67 or by 1.5 in the stratum and left unchanged elsewhere. Share is the stratum's share of the estimated candidate linked alarm-time burden under the duration-only specification. Entries are percentage reductions (duration-only / feature-augmented).}",
            r"\label{stab:targeted}",
            r"\begin{tabular}{@{}llrrr@{}}\toprule",
            r"Channel & Stratum & Share (\%) & Reward $\times0.67$ & Reward $\times1.5$\\\midrule"]
    for ch in CH:
        tm = T[ch]["targeted_multiplier"]
        for i, (k, lab) in enumerate(STRATA_LABEL.items()):
            e = tm[k]
            out.append((CHSHORT[ch] if i == 0 else "") + f" & {lab} & {pc(e['share_of_candidate_linked_burden']['duration'])} & "
                       f"{f(e['0.67']['duration'])} / {f(e['0.67']['feature'])} & {f(e['1.5']['duration'])} / {f(e['1.5']['feature'])}" + r"\\")
        out.append(r"\addlinespace")
    out += [r"\bottomrule\end{tabular}",
            r"\tightnote{RR, respiration rate; HR, heart rate. Overshoot strata use the candidate excursion's overshoot beyond the candidate limit, in channel steps. A stratum that carries little of the candidate linked alarm-time burden cannot move the estimate much whatever its reward; the strata that carry most of it are those in which a transport failure matters.}",
            r"\end{table}"]
    write("STAB_TRANSPORT.tex", out)



def stab_heatmap(Dsc, S):
    hdr = r"\toprule Duration (s) & Overshoot (steps) & Excursions & Ratio & Linked (\%) & Coarsened (\%)\\\midrule"
    out = lt_open("llrrrr", r"\small") + [
        r"\caption{The cells behind the duration-by-overshoot heat maps of Figure 4 of the main text: excursions, the ratio of linked alarm seconds to excursion seconds, the share of excursions with any linked alarm, and the share of the cell's excursion seconds that the feature-augmented estimator reads from the duration-only rate under the independently selected map (coarsened). Cells with fewer than " + str(Dsc["report_floor"]) + r" excursions are not reported, as in the primary export; cells with no excursion are omitted.}\label{stab:heatmap}\\",
        hdr + r"\endfirsthead", hdr + r"\endhead", r"\bottomrule\endfoot"]
    OB = ["0 to $<$1", "1 to $<$2", "2 to $<$4", "4 to $<$8", "8 to $<$16", "16 or more"]
    G = {"<10s": "$<$10", "10-20s": "10 to $<$20", "20-40s": "20 to $<$40", "40-120s": "40 to $<$120", ">=120s": "$\\geq$120 (pooled tail)"}
    for ch in CH:
        c = Dsc["channels"][ch]
        # candidate time read from the duration-only rate: cells the map did not retain, and retained cells
        # that hold no baseline excursion; the same quantity as the default row of the cell-scheme table
        d0 = S["channels"][ch]["specification"]["default"]
        assert (d0["joint_cells_retained"], d0["joint_cells_total"]) == (c["map_cells_retained"], c["map_cells_total"])
        assert d0["candidate_seconds_in_pooled_joint_cells_share"] >= c["share_of_candidate_seconds_in_coarsened_cells"] - 1e-4
        out.append(span_row(r"\textbf{" + CHTEX[ch] + r"}: " + f"{c['map_cells_retained']} of {c['map_cells_total']} joint cells keep their own reward; "
                            f"{pc(c['share_of_excursions_in_coarsened_cells'], 2)}\\% of excursions lie in coarsened cells, and "
                            f"{pc(d0['candidate_seconds_in_pooled_joint_cells_share'], 2)}\\% of candidate replayed seconds are read from the duration-only rate"))
        last = None
        for e in c["heatmap"]:
            if e["status"] == "empty":
                continue
            g = G[e["duration_group"]] if e["duration_group"] != last else ""
            last = e["duration_group"]
            if e["status"] == "below_floor":
                out.append(f"{g} & {OB[e['overshoot_bin']]} & $<${Dsc['report_floor']} & --- & --- & ---" + r"\\")
            else:
                out.append(f"{g} & {OB[e['overshoot_bin']]} & {num(e['excursions'])} & {e['ratio']:.2f} & {pc(e['linked_share'])} & {pc(e['share_of_excursion_seconds_coarsened'])}" + r"\\")
        out.append(r"\addlinespace")
    out += LT_CLOSE
    write("STAB_HEATMAP.tex", out)


def stab_availability(Dsc):
    rows = []
    A = {ch: Dsc["channels"][ch]["availability"] for ch in CH}
    P = {ch: Dsc["channels"][ch]["dispersion"] for ch in CH}

    def line(label, fn):
        rows.append(label + " & " + " & ".join(fn(ch) for ch in CH) + r"\\")

    def iqr(v):
        return f"{v[1]:.1f} to {v[3]:.1f}"
    rows.append(r"\multicolumn{5}{@{}l}{\emph{Recording availability, per admission with an alarm record on the channel}}\\")
    line("\\quad Admissions", lambda ch: num(A[ch]["admissions"]))
    line("\\quad Span from first to last measurement (hours): median", lambda ch: f"{A[ch]['monitored_span_hours'][2]:.1f}")
    line("\\qquad interquartile range", lambda ch: iqr(A[ch]["monitored_span_hours"]))
    line("\\qquad 10th to 90th percentile", lambda ch: f"{A[ch]['monitored_span_hours'][0]:.1f} to {A[ch]['monitored_span_hours'][4]:.1f}")
    line("\\quad Hours with a measurement: median", lambda ch: f"{A[ch]['measured_hours'][2]:.1f}")
    line("\\qquad interquartile range", lambda ch: iqr(A[ch]["measured_hours"]))
    line("\\quad Span of at most 24 hours (\\% of admissions)", lambda ch: pc(A[ch]["share_of_admissions_with_span_up_to_24h"], 1))
    line("\\quad Span of more than 72 hours (\\% of admissions)", lambda ch: pc(A[ch]["share_of_admissions_with_span_over_72h"], 1))
    line("\\quad Measured share of the span (\\%)", lambda ch: pc(A[ch]["measured_share_of_span"], 1))
    rows.append(r"\addlinespace\multicolumn{5}{@{}l}{\emph{Inequality between patients}}\\")
    line("\\quad Patients", lambda ch: num(P[ch]["excursions_per_patient"]["patients"]))
    line("\\quad Excursions per patient: mean / median", lambda ch: f"{P[ch]['excursions_per_patient']['mean']:.0f} / {P[ch]['excursions_per_patient']['median']:.0f}")
    line("\\quad Coefficient of variation of excursions per patient", lambda ch: f"{P[ch]['excursions_per_patient']['coefficient_of_variation']:.2f}")
    line("\\qquad gamma shape of a mixed Poisson count with that dispersion", lambda ch: f"{P[ch]['excursions_per_patient']['implied_gamma_shape']:.2f}")
    line("\\quad Share of excursions from the top tenth of patients (\\%)", lambda ch: pc(P[ch]["excursions_per_patient"]["share_from_top_tenth_of_patients"], 1))
    line("\\quad Coefficient of variation of linked alarm seconds per patient", lambda ch: f"{P[ch]['linked_alarm_seconds_per_patient']['coefficient_of_variation']:.2f}")
    line("\\quad Share of linked alarm seconds from the top tenth of patients (\\%)", lambda ch: pc(P[ch]["linked_alarm_seconds_per_patient"]["share_from_top_tenth_of_patients"], 1))
    a = Dsc["availability_any_channel"]
    head = [r"\begin{table}[htbp]\centering\footnotesize\setlength{\tabcolsep}{4pt}",
            r"\caption{Recording availability and inequality between patients on the analysis subsample.}",
            r"\label{stab:availability}",
            r"\begin{tabular}{@{}" + HANG + r"p{6.6cm}rrrr@{}}\toprule",
            " & " + " & ".join(CHSHORT[ch] for ch in CH) + r"\\\midrule"]
    tail = [r"\bottomrule\end{tabular}",
            r"\tightnote{RR, respiration rate; HR, heart rate. Over the " + num(a["admissions"]) + r" admissions with an alarm record on any of the four channels, the longest of the channel spans has median " + f"{a['monitored_span_hours'][2]:.1f}" + r" hours (interquartile range " + f"{a['monitored_span_hours'][1]:.1f} to {a['monitored_span_hours'][3]:.1f}" + r"; 10th to 90th percentile " + f"{a['monitored_span_hours'][0]:.1f} to {a['monitored_span_hours'][4]:.1f}" + r"); " + pc(a["share_with_span_up_to_24h"], 0) + r"\% of admissions have at most 24 hours and " + pc(a["share_with_span_over_72h"], 0) + r"\% more than 72. Hours with a measurement count each measurement sample as two seconds, the nominal interval. The simulation's patient effects are gamma with shape 4 in scenario " + PAPER_LETTER["A"] + r", 1.2 in " + PAPER_LETTER["G"] + r" and 0.15 in " + ext_paper("DEP015") + r".}",
            r"\end{table}"]
    write("STAB_AVAILABILITY.tex", head + rows + tail)



def stab_simfull(R):
    METHODS = [("replay", "Replay"), ("lrc_d", "Duration-only"), ("lrc_dz_pre", "Feature-augmented"), ("lrc_dz", "Feature map selected in sample"),
               ("baseline_oracle", "Baseline-reward oracle"), ("offset", "Fixed-offset comparator")]
    NP = {"C": 60}
    hdr = (r"\toprule & & MCSE & Empirical & & & MCSE\\" + "\n"
           r"Method & Bias & (bias) & SD & RMSE & Coverage & (coverage)\\\midrule")
    out = lt_open("lrrrrrr", r"\small") + [
        r"\caption{Simulation accuracy and Monte Carlo uncertainty of all six estimators in scenarios " + letters(PAPER_ORDER) + r" of Table 1 of the main text. MCSE, Monte Carlo standard error.}\label{stab:simfull}\\",
        hdr + r"\endfirsthead", hdr + r"\endhead", r"\bottomrule\endfoot"]
    for sc in PAPER_ORDER:
        d = R[sc]
        out.append(r"\multicolumn{7}{@{}l}{\textbf{" + f"{PAPER_LETTER[sc]}: {SHORT_NAME[sc]}" + r"}; truth " + f(d['_truth'], 3) + r"\%, $n=" + str(NP.get(sc, 300)) + r"$}\\")
        for k, lab in METHODS:
            v = d[k]
            cov = ("---", "---") if "coverage" not in v else (f"{v['coverage']:.3f}", f"{v['mcse_coverage']:.3f}")
            out.append(f"{lab} & {f(v['bias'], 2)} & {v['mcse_bias']:.3f} & {v['esd']:.2f} & {v['rmse']:.2f} & {cov[0]} & {cov[1]}" + r"\\")
        out.append(r"\addlinespace")
    out += LT_CLOSE
    write("STAB_SIMFULL.tex", out)



def stab_simext():
    METHODS = [("replay", "Replay"), ("lrc_d", "Duration-only"), ("lrc_dz_pre", "Feature-augmented"), ("lrc_dz", "Feature map selected in sample"),
               ("baseline_oracle", "Baseline-reward oracle")]
    hdr = (r"\toprule & & MCSE & Empirical & & & MCSE & Mean\\" + "\n"
           r"Method & Bias & (bias) & SD & RMSE & Coverage & (coverage) & SE/SD\\\midrule")
    out = lt_open("lrrrrrrr", r"\small") + [
        r"\caption{Simulation accuracy and Monte Carlo uncertainty in scenarios " + EXT_LETTERS_TEXT + r" of Table 1 of the main text. Bias, empirical standard deviation and root mean squared error are percentage points of the reduction in linked alarm-time burden. MCSE, Monte Carlo standard error; mean SE/SD, mean bootstrap standard error over the empirical standard deviation. The baseline-reward oracle is not defined where the reward of an excursion depends on its neighbours (" + ext_paper("LATCH_LO")[0] + r").}\label{stab:simext}\\",
        hdr + r"\endfirsthead", hdr + r"\endhead", r"\bottomrule\endfoot"]
    for letter, key, rule, label in EXT_ROWS:
        stem = key if rule == "max" else f"{key}_{rule}"
        r = ext(stem)
        if r is None:
            continue
        lab = label.replace("\\quad ", "")
        g = r["_diagnostics"]
        dg = ext_diag(key.split("_n")[0] if key.startswith("DEP") else key, r)
        out.append(span_row(r"\textbf{" + f"{letter}: {lab}" + r"}; truth " + f"{f(r['_truth'], 3)}" + r"\% (MCSE " + f"{r['_truth_mcse']:.3f}" + r"), $n=" + str(g["n_patients"]) + r"$" + (f"; {dg}" if dg else "")))
        for k, mlab in METHODS:
            v = r[k]
            if not v.get("n"):
                continue
            cov = ("---", "---", "---") if "coverage" not in v else (f"{v['coverage']:.3f}", f"{v['mcse_coverage']:.3f}", f"{v['se_over_sd']:.2f}")
            out.append(f"{mlab} & {f(v['bias'], 2)} & {v['mcse_bias']:.3f} & {v['esd']:.2f} & {v['rmse']:.2f} & {cov[0]} & {cov[1]} & {cov[2]}" + r"\\")
        out.append(r"\addlinespace")
    out += LT_CLOSE
    write("STAB_SIMEXT.tex", out)


def numbers(L, S, Dsc, R):
    """Every number the revised text quotes, in one record, so the prose can be checked against it."""
    N = {"linkage": {}, "specification": {}, "simulation": {}, "descriptives": {}}
    for ch in CH:
        C = L["channels"][ch]["conventions"]; d = C["default"]
        N["linkage"][CHSHORT[ch]] = {
            "default": d["reduction_pct"], "default_CI": d["reduction_CI"],
            "range_duration": [conv_range(L, ch, "duration", ("W10",) if ch == CH[0] else ())[i] for i in (0, 1)],
            "range_feature": [conv_range(L, ch, "feature", ("W10",) if ch == CH[0] else ())[i] for i in (0, 1)],
            "max_abs_change_duration": max((abs(C[c]["difference_from_default_pct"]["duration"]), c) for c in C if c != "default" and not (ch == CH[0] and c == "W10")),
            "max_abs_change_feature": max((abs(C[c]["difference_from_default_pct"]["feature"]), c) for c in C if c != "default" and not (ch == CH[0] and c == "W10")),
            "reclassified_range": [min(C[c]["alarm_records_reclassified_share"] for c in C if c != "default"), max(C[c]["alarm_records_reclassified_share"] for c in C if c != "default")],
            "span2_runs_share": d["difficult_configurations"]["runs_overlapping_two_or_more_excursions"] / d["difficult_configurations"]["linked_runs"],
            "span2_seconds_share": d["difficult_configurations"]["their_seconds"] / d["difficult_configurations"]["linked_run_seconds"],
            "outlast_share": d["difficult_configurations"]["runs_outlasting_their_excursion"] / d["difficult_configurations"]["linked_runs"],
            "outlast10_share": d["difficult_configurations"]["runs_outlasting_by_more_than_10s"] / d["difficult_configurations"]["linked_runs"],
            "after_end_seconds_share": d["difficult_configurations"]["seconds_recorded_after_the_last_crossing"] / d["difficult_configurations"]["linked_run_seconds"],
        }
        SP = S["channels"][ch]["specification"]
        N["specification"][CHSHORT[ch]] = {
            "range_duration": [min(SP[s]["reduction_pct"]["duration"] for s in SP if s != "default"), max(SP[s]["reduction_pct"]["duration"] for s in SP if s != "default")],
            "range_feature": [min(SP[s]["reduction_pct"]["feature"] for s in SP if s != "default"), max(SP[s]["reduction_pct"]["feature"] for s in SP if s != "default")],
            "max_abs_change_duration": max((abs(SP[s]["difference_from_default_pct"]["duration"]), s) for s in SP if s != "default"),
            "max_abs_change_feature": max((abs(SP[s]["difference_from_default_pct"]["feature"]), s) for s in SP if s != "default"),
            "tipping": S["channels"][ch]["transport"]["tipping_points"],
            "depth": S["channels"][ch]["transport"]["depth_from_limit_in_force"],
        }
    for letter, key, rule, label in EXT_ROWS:
        stem = key if rule == "max" else f"{key}_{rule}"
        r = ext(stem)
        if r is not None:
            N["simulation"][stem] = {"truth": r["_truth"], "replay_bias": r["replay"]["bias"],
                                     "d": {k: r["lrc_d"].get(k) for k in ("bias", "mcse_bias", "coverage", "mcse_coverage", "esd")},
                                     "dz": {k: r["lrc_dz_pre"].get(k) for k in ("bias", "mcse_bias", "coverage", "mcse_coverage", "esd")},
                                     "oracle_bias": r["baseline_oracle"]["bias"], "diag": r["_sample_diagnostics"], "unsupported": r["_diagnostics"]["unsupported_share"]}
    N["descriptives"] = {CHSHORT[ch]: {"dispersion": Dsc["channels"][ch]["dispersion"], "availability": Dsc["channels"][ch]["availability"],
                                       "alarm_record_spacing": Dsc["channels"][ch]["alarm_record_spacing"]} for ch in CH}
    N["descriptives"]["any_channel"] = Dsc["availability_any_channel"]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "REVISION_NUMBERS.json").write_text(json.dumps(N, indent=1))
    print("  wrote REVISION_NUMBERS.json")


def main():
    # the simulation tables need no restricted data: they are written first, and alone with --simulation-only
    R = json.loads((SIM / "SIMULATION_LINKED_REWARD.json").read_text())
    table_sim_groups(R); stab_simfull(R); stab_simext()
    if "--simulation-only" in sys.argv[1:]:
        print("  simulation tables only; the other tables need the records under <work>/revision")
        return
    L = json.loads((REV / "LINKAGE_SENSITIVITY.json").read_text())
    S = json.loads((REV / "SPECIFICATION_SENSITIVITY.json").read_text())
    Dsc = json.loads((REV / "REVISION_DESCRIPTIVES.json").read_text())
    table_absolute(L); table_structural(L, S)
    stab_alarmstate(L, Dsc); stab_linksens(L); stab_difficult(L); stab_specsens(S); stab_transport(S)
    stab_heatmap(Dsc, S); stab_availability(Dsc)
    numbers(L, S, Dsc, R)


if __name__ == "__main__":
    main()
