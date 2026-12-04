#!/usr/bin/env python3
"""Linkage-convention sensitivity scan.

Re-derives the excursions, the recorded alarm runs and their linkage on the analysis subsample
under alternative conventions, one at a time from the fixed defaults, and replays the one-step
less stringent limit under each excursion convention. The defaults are those of
`scan_linkage.py`: excursions and alarm runs merged at a 4-second gap, silenced and inactivated
samples removed from both streams, and every run attached to the eligible excursion of greatest
positive endpoint overlap, where eligible excursions start no earlier than 30 seconds before the
run's onset and no later than its final active timestamp.

Conventions (name: what differs from the default):

  default   nothing
  W10, W60, W120, Winf   the onset-search window (seconds; `inf` drops the restriction)
  touch     a run that shares only one sample with an excursion (zero endpoint overlap) links
  tol10     a run with no positive overlap links to the eligible excursion it overlaps most once
            every excursion is extended by 10 s, so a run that begins up to 10 s after the last
            crossing sample can link; runs with a positive overlap keep the default attribution
  first     the run is attached to the earliest eligible excursion it overlaps, not the greatest
  split     the run's seconds are divided among all eligible overlapped excursions in proportion
            to their overlaps
  g2, g8, g16, g30   the merge gap of excursions and of alarm runs (seconds)
  silinc    silenced and inactivated samples are retained in both streams

Four row files per stripe under <work>/sensitivity:

  ls_rows_*   one row per admission, channel and convention: totals, the comparison with the
              default convention, the baseline joint cells with their linked seconds and attached
              run counts, and the candidate joint cells
  ls_cases_*  one row per admission and channel at the default convention: how often the
              configurations that make linkage difficult occur, and the monitored time
  ls_exc_*    one row per excursion at the default convention, at the limit in force and at the
              one-step less stringent limit: duration, overshoot (unrounded) and, at the limit
              in force, linked seconds and attached runs
  ls_flags_*  one row per admission, channel and combination of the three recorded alarm-state
              fields (abnormalFlags, inactivationState, sil): the number of alarm rows

Usage: scan_linkage_sensitivity.py <stripe> <n_stripes> <seconds_budget>
"""
from alarmreplay.paths import WORK as R, TELEMETRY as TD, COHORT as SAMP
from alarmreplay.scan_common import parse_time, runs_from, in_any, limit_lookup, crossings, run_overshoots, ReadLog, Resumable
import csv, gzip, os, sys, time, bisect, collections

stripe, nstr, budget = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
SPLIT = "FIT"; SUB = int(os.environ.get("LS_SUB", "4")); SILGAP = 30      # LS_SUB=1 scans every fitting admission (tests)
NB = 60; TAILB = [120, 180, 300, 600]; OBE = [0, 1, 2, 4, 8, 16]
INF = float("inf"); CHECK = bool(os.environ.get("LS_CHECK"))     # LS_CHECK=1 asserts the one-pass crossings (tests)
#: name -> (merge gap, silencing mode, onset window, attribution rule)
CONV = collections.OrderedDict([
    ("default", (4, "exclude", 30, "max")),
    ("W10", (4, "exclude", 10, "max")), ("W60", (4, "exclude", 60, "max")),
    ("W120", (4, "exclude", 120, "max")), ("Winf", (4, "exclude", INF, "max")),
    ("touch", (4, "exclude", 30, "touch")), ("tol10", (4, "exclude", 30, "tol10")),
    ("first", (4, "exclude", 30, "first")), ("split", (4, "exclude", 30, "split")),
    ("g2", (2, "exclude", 30, "max")), ("g8", (8, "exclude", 30, "max")), ("g16", (16, "exclude", 30, "max")),
    ("g30", (30, "exclude", 30, "max")),
    ("silinc", (4, "include", 30, "max")),
])
os.makedirs(f"{R}/sensitivity", exist_ok=True); os.makedirs(f"{R}/cache", exist_ok=True)
ST = f"{R}/cache/ls_state_{stripe}.json"
OUT = f"{R}/sensitivity/ls_rows_{stripe}.csv"; OUTC = f"{R}/sensitivity/ls_cases_{stripe}.csv"
OUTE = f"{R}/sensitivity/ls_exc_{stripe}.csv"; OUTF = f"{R}/sensitivity/ls_flags_{stripe}.csv"
RL = ReadLog(ST.replace("_state_", "_readlog_").replace(".json", ".csv"))
CH = {"ecg-numLimit-heartRate-high": ("ecg-heartRate#1", "high"), "ecg-numLimit-heartRate-low": ("ecg-heartRate#1", "low"),
      "spO2-numLimit-satO2-low": ("spO2-satO2#1", "low"), "ecgResp-numLimit-respRate-low": ("ecgResp-respRate#1", "low")}
MEAS = {v[0] for v in CH.values()}
RANGE = {"ecg-heartRate#1": (20, 250), "spO2-satO2#1": (50, 100), "ecgResp-respRate#1": (4, 60)}
STEP = {"ecg-numLimit-heartRate-high": 5.0, "ecg-numLimit-heartRate-low": 5.0,
        "spO2-numLimit-satO2-low": 1.0, "ecgResp-numLimit-respRate-low": 1.0}
splitmap = {r["aMRN"]: r["split"] for r in csv.DictReader(open(f"{R}/design/SPLIT_ASSIGNMENT.csv"))}
adms = [(r["aMRN"], r["aCSN"]) for r in csv.DictReader(open(SAMP)) if splitmap.get(r["aMRN"]) == SPLIT]
adms = [a for i, a in enumerate(adms) if i % SUB == 0]
adms = [a for i, a in enumerate(adms) if i % nstr == stripe]
RS = Resumable(ST, OUT, OUTC, OUTE, OUTF); st = RS.state
t0 = time.time(); i = st["i"]; new = RS.is_new(OUT)
w = csv.writer(RS.files[OUT]); wc = csv.writer(RS.files[OUTC]); we = csv.writer(RS.files[OUTE]); wf = csv.writer(RS.files[OUTF])
CASEKEYS = ("n_span2", "secs_span2", "n_ext_pos", "n_ext_gt10", "secs_after_end", "n_lead_neg",
            "n_unl", "secs_unl", "n_unl_window", "secs_unl_window", "n_unl_touch", "secs_unl_touch",
            "n_unl_none", "secs_unl_none")
if new:
    w.writerow(["aMRN", "aCSN", "channel", "conv", "n_exc", "exc_secs", "n_exc_linked", "n_runs", "ann_secs", "n_runs_unl",
                "unl_secs", "alarm_samples", "alarm_reclass", "n_exc_default", "exc_changed",
                "runs_status_changed", "runs_host_changed", "base_joint", "cand_n_exc", "cand_secs", "cand_joint"])
    wc.writerow(["aMRN", "aCSN", "channel", "n_exc", "n_exc_linked", "n_exc_multi", "n_exc_bridged", "n_runs", "run_secs"]
                + list(CASEKEYS) + ["meas_n", "meas_span", "limit_n", "elig_n"])
    we.writerow(["aMRN", "aCSN", "channel", "off", "D_s", "over", "S_s", "K"])
    wf.writerow(["aMRN", "aCSN", "channel", "abnormalFlags", "inactivationState", "sil", "n_rows"])


def save():
    RS.save(i)


def cellof(d):
    return d // 2 if d < 120 else NB + bisect.bisect_right(TAILB, d) - 1


def crossings_all(vv, sil, silidx, lim_at, dirn, shift1):
    """One pass that returns what four calls of `scan_common.crossings` return.

    The eligible crossing samples and their directed excess at the limit in force (offset 0) and
    at the limit shifted by `shift1` (offset 1), with the silenced samples removed (`exclude`) and
    retained (`include`). The arithmetic of every excess is that of `crossings`, so each of the
    four results is identical to the corresponding call; `tests/test_linkage_sensitivity.py`
    checks the identity. Also returns the number of samples with a limit in force and the number
    of those that are not silenced.
    """
    out = {(sm, off): ([], []) for sm in ("exclude", "include") for off in (0, 1)}
    e0t, e0x = out[("exclude", 0)]; e1t, e1x = out[("exclude", 1)]
    i0t, i0x = out[("include", 0)]; i1t, i1x = out[("include", 1)]
    high = dirn == "high"; n_lim = 0; n_elig = 0
    for t, v in vv:
        th = lim_at(t)
        if th is None:
            continue
        n_lim += 1
        quiet = in_any(t, sil, silidx)
        if not quiet: n_elig += 1
        th0 = th + 0.0; th1 = th + shift1
        ex0 = (v - th0) if high else (th0 - v)
        ex1 = (v - th1) if high else (th1 - v)
        if ex0 >= 0:
            i0t.append(t); i0x.append(ex0)
            if not quiet: e0t.append(t); e0x.append(ex0)
        if ex1 >= 0:
            i1t.append(t); i1x.append(ex1)
            if not quiet: e1t.append(t); e1x.append(ex1)
    return out, n_lim, n_elig


def link(exc, ann, W, rule):
    """Attribute every alarm run. Returns the linked seconds and attached-run count of each excursion,
    the index of the excursion each run is attached to (-1 unlinked; for `split` the first share),
    the number of excursions each run's seconds go to, and the unlinked seconds."""
    Y = [0.0] * len(exc); K = [0] * len(exc); host = []; nshare = []; unl = 0
    estart = [s for s, _ in exc]; eend = [e for _, e in exc]
    ext = 10 if rule == "tol10" else 0
    for As, Ae in ann:
        k = bisect.bisect_left(eend, As - ext) if W == INF else bisect.bisect_left(estart, As - W)
        best = None; bov = 0; shares = []; fb = None; fov = 0
        while k < len(exc) and exc[k][0] <= Ae:
            ov = min(Ae, exc[k][1]) - max(As, exc[k][0])
            if rule == "split":
                if ov > 0: shares.append((k, ov))
            elif rule == "first":
                if ov > 0 and best is None: best = k; bov = ov
            elif rule == "touch":
                if ov > bov or (best is None and ov >= 0): bov = ov; best = k
            else:
                if ov > bov: bov = ov; best = k
                if ext:                                   # tolerance: used only if no positive true overlap exists
                    ov2 = min(Ae, exc[k][1] + ext) - max(As, exc[k][0])
                    if ov2 > fov: fov = ov2; fb = k
            k += 1
        if ext and best is None and fb is not None: best = fb; bov = fov
        L = Ae - As + 2
        if rule == "split":
            if not shares: unl += L; host.append(-1); nshare.append(0); continue
            tot = float(sum(o for _, o in shares))
            for kk, o in shares:
                Y[kk] += L * o / tot; K[kk] += 1
            host.append(shares[0][0]); nshare.append(len(shares))
        elif best is None or (bov <= 0 and rule != "touch"):
            unl += L; host.append(-1); nshare.append(0)
        else:
            Y[best] += L; K[best] += 1; host.append(best); nshare.append(1)
    return Y, K, host, nshare, unl


def joint_cells(runs, overs, step, Y=None, K=None):
    cells = collections.defaultdict(lambda: [0, 0, 0.0, 0])
    for j, ((s, e), mx) in enumerate(zip(runs, overs)):
        d = e - s + 2
        c = cells[(cellof(d), bisect.bisect_right(OBE, mx / step) - 1)]
        c[0] += 1; c[1] += d
        if Y is not None: c[2] += Y[j]; c[3] += K[j]
    return cells


def linked_mask(ts, intervals):
    m = bytearray(len(ts))
    for s, e in intervals:
        a = bisect.bisect_left(ts, s); b = bisect.bisect_right(ts, e)
        m[a:b] = b"\x01" * (b - a)
    return m


def scan_channel(m, a, base, mch, dirn, vals, rec, silt, lims, flags):
    vv = sorted(vals[mch]); step = STEP[base]
    sil = runs_from(sorted(silt[base]), SILGAP); silidx = [s for s, _ in sil]
    L = sorted(lims[base]); lim_at = limit_lookup(L, 2 if dirn == "high" else 1)
    shift1 = step * (1.0 if dirn == "high" else -1.0)                    # one step less stringent
    rt = {"exclude": sorted(rec.get(base, [])), "include": sorted(rec.get(base, []) + silt.get(base, []))}
    cr, n_lim, n_elig = crossings_all(vv, sil, silidx, lim_at, dirn, shift1)
    if CHECK:                                              # the one-pass routine against the shared one
        for sm, (ss, si) in (("exclude", (sil, silidx)), ("include", ([], []))):
            for off, sh in ((0, 0.0), (1, shift1)):
                assert cr[(sm, off)] == crossings(vv, ss, si, lim_at, dirn, sh), (m, a, base, sm, off)
    ecache = {}

    def excursions(gap, smode, off):
        key = (gap, smode, off)
        if key not in ecache:
            cross, excv = cr[(smode, off)]
            runs = runs_from(cross, gap)
            ecache[key] = (runs, run_overshoots(cross, excv, runs) if runs else [])
        return ecache[key]

    res = {}
    for name, (gap, smode, W, rule) in CONV.items():
        exc, overs = excursions(gap, smode, 0)
        ann = runs_from(rt[smode], gap)
        Y, K, host, nshare, unl = link(exc, ann, W, rule)
        res[name] = (exc, overs, ann, Y, K, host, nshare, unl)
    # the default convention: the reference every comparison is made against
    exc0, overs0, ann0, Y0, K0, host0, _, unl0 = res["default"]
    ts0 = rt["exclude"]
    mask0 = linked_mask(ts0, [r for r, h in zip(ann0, host0) if h >= 0])
    ref = {(s, e): y for (s, e), y in zip(exc0, Y0)}
    for name, (gap, smode, W, rule) in CONV.items():
        exc, overs, ann, Y, K, host, nshare, unl = res[name]
        rs_changed = rh_changed = ""
        if name == "default":
            reclass = 0; changed = 0; rs_changed = rh_changed = 0
        else:
            mk = linked_mask(ts0, [r for r, h in zip(ann, host) if h >= 0])
            reclass = sum(1 for x, y in zip(mask0, mk) if x != y)
            alt = {(s, e): y for (s, e), y in zip(exc, Y)}
            changed = sum(1 for k_, y in ref.items() if k_ not in alt or abs(alt[k_] - y) > 1e-9)
            if gap == 4 and smode == "exclude":                # the same runs and the same excursions
                rs_changed = sum(1 for h0, h in zip(host0, host) if (h0 >= 0) != (h >= 0))
                rh_changed = sum(1 for h0, h, ns in zip(host0, host, nshare) if h0 != h or ns > 1)
        bj = joint_cells(exc, overs, step, Y, K)
        exc1, overs1 = excursions(gap, smode, 1)
        cj = joint_cells(exc1, overs1, step)
        w.writerow([m, a, base, name, len(exc), sum(e - s + 2 for s, e in exc), sum(1 for k_ in K if k_ > 0),
                    len(ann), sum(e - s + 2 for s, e in ann), sum(1 for h in host if h < 0), unl,
                    len(ts0), reclass, len(exc0), changed, rs_changed, rh_changed,
                    ";".join(f"{k_}:{ob}:{c[0]}:{c[1]}:{c[2]:.3f}:{c[3]}" for (k_, ob), c in sorted(bj.items())),
                    len(exc1), sum(e - s + 2 for s, e in exc1),
                    ";".join(f"{k_}:{ob}:{c[0]}:{c[1]}" for (k_, ob), c in sorted(cj.items()))])
    # difficult configurations at the default convention
    eend = [e for _, e in exc0]
    cross0 = cr[("exclude", 0)][0]
    n_bridged = 0; j0 = 0
    for s, e in exc0:
        j1 = bisect.bisect_right(cross0, e, j0)
        if any(cross0[q + 1] - cross0[q] > 2 for q in range(j0, j1 - 1)): n_bridged += 1
        j0 = j1
    c = collections.Counter()
    for (As, Ae), h in zip(ann0, host0):
        Lr = Ae - As + 2
        # every excursion the run overlaps, with no restriction on when it started
        k = bisect.bisect_left(eend, As); npos = 0; ntouch = 0
        while k < len(exc0) and exc0[k][0] <= Ae:
            ov = min(Ae, exc0[k][1]) - max(As, exc0[k][0])
            if ov > 0: npos += 1
            elif ov == 0: ntouch += 1
            k += 1
        if h >= 0:
            s, e = exc0[h]
            if npos >= 2: c["n_span2"] += 1; c["secs_span2"] += Lr
            if Ae > e:
                c["n_ext_pos"] += 1; c["secs_after_end"] += Ae - e
                if Ae - e > 10: c["n_ext_gt10"] += 1
            if As < s: c["n_lead_neg"] += 1
        else:
            c["n_unl"] += 1; c["secs_unl"] += Lr
            if npos > 0: c["n_unl_window"] += 1; c["secs_unl_window"] += Lr
            elif ntouch > 0: c["n_unl_touch"] += 1; c["secs_unl_touch"] += Lr
            else: c["n_unl_none"] += 1; c["secs_unl_none"] += Lr
    wc.writerow([m, a, base, len(exc0), sum(1 for k_ in K0 if k_ > 0), sum(1 for k_ in K0 if k_ > 1), n_bridged,
                 len(ann0), sum(e - s + 2 for s, e in ann0)] + [c[k_] for k_ in CASEKEYS]
                + [len(vv), (vv[-1][0] - vv[0][0] + 2) if vv else 0, n_lim, n_elig])
    for (s, e), mx, y, k_ in zip(exc0, overs0, Y0, K0):
        we.writerow([m, a, base, 0, e - s + 2, mx, int(y), k_])
    exc1, overs1 = excursions(4, "exclude", 1)
    for (s, e), mx in zip(exc1, overs1):
        we.writerow([m, a, base, 1, e - s + 2, mx, "", ""])
    for (fl, ina, sl), cnt in sorted(flags[base].items()):
        wf.writerow([m, a, base, fl, ina, sl, cnt])


if __name__ == "__main__":
    while i < len(adms) and time.time() - t0 < budget:
        m, a = adms[i]; i += 1
        ap = f"{TD}/{m}/{a}/ALARMp{m}e{a}.csv.gz"; mp = f"{TD}/{m}/{a}/MEASUREMENTp{m}e{a}.csv.gz"
        if not (os.path.exists(ap) and os.path.exists(mp)): RL.note(m, a, "missing_file"); continue
        rec = collections.defaultdict(list); silt = collections.defaultdict(list); lims = collections.defaultdict(list)
        flags = collections.defaultdict(collections.Counter)
        try:
            with gzip.open(ap, "rt") as f:
                r0 = csv.reader(f); next(r0, None)
                for row in r0:
                    if len(row) < 8: continue
                    base = row[1].split("#")[0]
                    if base not in CH: continue
                    t = parse_time(row[0])
                    sil = (row[4] == "True" or row[3] != "enabled")
                    if sil: silt[base].append(t)
                    else: rec[base].append(t)
                    flags[base][(row[2], row[3], row[4])] += 1
                    lv = row[5] if row[5] not in ("None", "") else None
                    hv = row[6] if row[6] not in ("None", "") else None
                    lims[base].append((t, lv, hv))
        except Exception as ex: RL.note(m, a, "alarm_read_error:" + type(ex).__name__); continue
        if not rec and not silt:
            if i % 10 == 0: save()
            continue
        vals = collections.defaultdict(list)
        try:
            with gzip.open(mp, "rt") as f:
                next(f, None)
                for line in f:
                    p = line.rstrip("\n").split(",")
                    if len(p) < 5 or p[1] not in MEAS: continue
                    try: v = float(p[4])
                    except ValueError: continue
                    lo, hi = RANGE[p[1]]
                    if lo <= v <= hi: vals[p[1]].append((parse_time(p[0]), v))
        except Exception as ex: RL.note(m, a, "measurement_read_error:" + type(ex).__name__); continue
        for base, (mch, dirn) in CH.items():
            if mch not in vals or (base not in rec and base not in silt): continue
            scan_channel(m, a, base, mch, dirn, vals, rec, silt, lims, flags)
        if i % 5 == 0: save()
    save()
    for fh in RS.files.values(): fh.close()
    print(f"{'DONE' if i >= len(adms) else 'PARTIAL'} {SPLIT} stripe={stripe}/{nstr} {i}/{len(adms)} elapsed={time.time() - t0:.0f}s")
