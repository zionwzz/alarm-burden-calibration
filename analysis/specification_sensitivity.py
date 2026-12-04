#!/usr/bin/env python3
"""Sensitivity of the one-step contrasts to the cell specification and to violations of reward transport.

Two families of analyses on the per-excursion rows of `scan/scan_linkage_sensitivity.py`
(default linkage convention), both evaluated with the estimator of `alarmreplay.linked_reward`
generalised to an arbitrary cell scheme:

  cell specification   alternative duration cells, pooled-tail boundaries, tail carriers, overshoot
                       bin edges, and thresholds of the rule that pools sparse joint cells into
                       the duration-only reward. For every alternative the joint-cell map is
                       re-selected on the independent tuning subsample under that alternative's
                       own cells, so no analysis-sample outcome enters the choice of cells.

  transport violation  the reward applied to the candidate limit's excursions is deliberately
                       made different from the reward estimated at the limit in force: a uniform
                       multiplier over a wide range, multipliers confined to short, long,
                       shallow or deep excursions, alarms that start a fixed number of seconds
                       later or earlier, and a reward that follows the excursion's depth
                       measured from the limit in force rather than from the candidate limit.
                       Each returns the reduction that would then be the true one, so the table
                       reads as: if transport failed in this way and by this much, the linked
                       alarm-time reduction would be this.

The patient resampling is that of `analysis/link_analysis.py` (seed 20260902, same order), so the
default specification returns the primary estimates and intervals. Needs numpy only. Writes
<work>/revision/SPECIFICATION_SENSITIVITY.json, which holds no identifier and no patient- or
admission-level value.

Environment: ALARM_ORIG_WORK (required: the working tree of the primary analysis, for the tuning
subsample's rows and the primary record); ALARM_FEATURE_MAP (required: checked against the map
re-selected here under the default cells); NBOOT (default 400).
"""
from alarmreplay.paths import WORK as R
import collections, csv, glob, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linkage_sensitivity import ratio, pct, bootstrap_weights, estimates, CH, NAME, SEED  # noqa: E402

STEP = {"ecg-numLimit-heartRate-high": 5.0, "ecg-numLimit-heartRate-low": 5.0,
        "spO2-numLimit-satO2-low": 1.0, "ecgResp-numLimit-respRate-low": 1.0}
EXACT2 = [2.0 * k for k in range(60)]
TAIL = [120.0, 180.0, 300.0, 600.0]
OBE = [0, 1, 2, 4, 8, 16]


def scheme(count_edges, secs_edges, over_edges=OBE, nmin=5, tail_count=False):
    """A cell scheme: left edges of the count-carrier cells, then of the seconds-carrier cells."""
    edges = np.array(list(count_edges) + list(secs_edges), dtype=float)
    assert np.all(np.diff(edges) > 0)
    is_count = np.array([True] * len(count_edges) + [bool(tail_count)] * len(secs_edges))
    return {"edges": edges, "is_count": is_count, "over": np.array(over_edges, dtype=float), "nmin": nmin}


#: name -> (description, scheme). `default` is the published specification.
SCHEMES = collections.OrderedDict([
    ("default", ("2-s cells to 120 s; tails 120/180/300/600 s; overshoot edges 0,1,2,4,8,16 steps; pooling below 5", scheme(EXACT2, TAIL))),
    ("cells_4s", ("4-second duration cells below 120 s", scheme([4.0 * k for k in range(30)], TAIL))),
    ("cells_10s", ("10-second duration cells below 120 s", scheme([10.0 * k for k in range(12)], TAIL))),
    ("pooled_from_60s", ("pooled seconds-carrier cells from 60 s (60/90/120/180/300/600 s)", scheme(EXACT2[:30], [60.0, 90.0] + TAIL))),
    ("tail_fine", ("finer tails: 120/150/180/240/300/450/600/900/1800 s",
                   scheme(EXACT2, [120.0, 150.0, 180.0, 240.0, 300.0, 450.0, 600.0, 900.0, 1800.0]))),
    ("tail_coarse", ("coarser tails: 120/300 s", scheme(EXACT2, [120.0, 300.0]))),
    ("tail_single", ("one pooled tail from 120 s", scheme(EXACT2, [120.0]))),
    ("tail_count_carrier", ("default cells; pooled tails carry excursion counts, not seconds", scheme(EXACT2, TAIL, tail_count=True))),
    ("over_coarse", ("overshoot edges 0,2,8 steps", scheme(EXACT2, TAIL, over_edges=[0, 2, 8]))),
    ("over_binary", ("overshoot edges 0,2 steps", scheme(EXACT2, TAIL, over_edges=[0, 2]))),
    ("over_fine", ("overshoot edges 0,1,2,3,4,6,8,12,16,24 steps", scheme(EXACT2, TAIL, over_edges=[0, 1, 2, 3, 4, 6, 8, 12, 16, 24]))),
    ("over_shifted", ("overshoot edges 0,1.5,3,6,12 steps", scheme(EXACT2, TAIL, over_edges=[0, 1.5, 3, 6, 12]))),
    ("pool_below_1", ("no pooling of sparse joint cells (every nonempty tuning cell keeps its reward)", scheme(EXACT2, TAIL, nmin=1))),
    ("pool_below_10", ("joint cells with fewer than 10 tuning excursions pooled", scheme(EXACT2, TAIL, nmin=10))),
    ("pool_below_20", ("joint cells with fewer than 20 tuning excursions pooled", scheme(EXACT2, TAIL, nmin=20))),
    ("pool_below_50", ("joint cells with fewer than 50 tuning excursions pooled", scheme(EXACT2, TAIL, nmin=50))),
])

LAMBDAS = [0.5, 0.67, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0]
DELAYS = [-8, -4, -2, 2, 4, 8]


def cell_index(sc, d, ov_steps):
    c = np.clip(np.searchsorted(sc["edges"], d, side="right") - 1, 0, len(sc["edges"]) - 1)
    o = np.clip(np.searchsorted(sc["over"], ov_steps, side="right") - 1, 0, len(sc["over"]) - 1)
    return c, o


def patient_cells(sc, n, pid, d, ov, y=None):
    """Per-patient joint arrays (n, C, O): counts, seconds and, if given, the reward."""
    C = len(sc["edges"]); O = len(sc["over"])
    c, o = cell_index(sc, d, ov)
    flat = (pid * C + c) * O + o
    cnt = np.bincount(flat, minlength=n * C * O).reshape(n, C, O).astype(float)
    sec = np.bincount(flat, weights=d, minlength=n * C * O).reshape(n, C, O)
    if y is None:
        return cnt, sec
    return cnt, sec, np.bincount(flat, weights=y, minlength=n * C * O).reshape(n, C, O)


def rates(n2, d2, y2, okmap, is_count):
    """Reward per carrier unit: duration-only (..., C) and joint with fallback (..., C, O)."""
    car0 = np.where(is_count[:, None], n2, d2)
    b1 = ratio(y2.sum(-1), car0.sum(-1))
    ok = okmap & (n2 > 0)
    b2 = np.where(ok, ratio(y2, car0), b1[..., None])
    return b1, b2, car0


def contrasts(n2, d2, y2, jn, js, okmap, is_count, y2_cand=None, lam=None):
    """One-step contrasts on arrays (..., C, O) under an arbitrary scheme.

    `y2_cand`, if given, is the reward used to form the rates applied to the candidate limit (a
    deliberate transport violation); `lam`, if given, multiplies the candidate rates cell by cell.
    The baseline burden always uses the rates estimated at the limit in force.
    """
    b1, b2, car0 = rates(n2, d2, y2, okmap, is_count)
    car1 = np.where(is_count[:, None], jn, js)
    c1, c2 = (b1, b2) if y2_cand is None else rates(n2, d2, y2_cand, okmap, is_count)[:2]
    if lam is not None:
        c2 = c2 * lam; c1e = c1[..., None] * lam
    else:
        c1e = c1[..., None]
    dur0 = (car0 * b1[..., None]).sum((-1, -2)); dur1 = (car1 * c1e).sum((-1, -2))
    f0 = (car0 * b2).sum((-1, -2)); f1 = (car1 * c2).sum((-1, -2))
    r0 = d2.sum((-1, -2)); r1 = js.sum((-1, -2))
    return {"replay": 100 * (1 - r1 / r0), "duration": 100 * (1 - dur1 / dur0), "feature": 100 * (1 - f1 / f0),
            "theta_duration": dur1 / dur0, "theta_feature": f1 / f0, "theta_replay": r1 / r0,
            "fallback_share": (js * (~(okmap & (n2 > 0)))).sum((-1, -2)) / r1}


def main():
    t0 = time.time()
    B = int(os.environ.get("NBOOT", "400"))
    ORIG = os.environ.get("ALARM_ORIG_WORK", ""); MAPFILE = os.environ.get("ALARM_FEATURE_MAP", "")
    if not ORIG or not MAPFILE:
        sys.exit("ALARM_ORIG_WORK and ALARM_FEATURE_MAP are both required")
    PRIMARY = json.load(open(f"{ORIG}/policy/LINK_ANALYSIS.json"))
    REFMAP = {ch: np.asarray(v, dtype=bool) for ch, v in json.load(open(MAPFILE)).items()}
    np.seterr(divide="ignore", invalid="ignore")
    # ------------------------------------------------------------------ rows
    base = collections.defaultdict(lambda: [[], [], [], [], []]); cand = collections.defaultdict(lambda: [[], [], []])
    pats = collections.defaultdict(set)
    for fp in sorted(glob.glob(f"{R}/sensitivity/ls_cases_[0-9]*.csv")):         # every admission-channel of the scan
        with open(fp) as f:
            for r in csv.DictReader(f): pats[r["channel"]].add(r["aMRN"])
    for fp in sorted(glob.glob(f"{R}/sensitivity/ls_exc_[0-9]*.csv")):
        with open(fp) as f:
            for r in csv.DictReader(f):
                ch = r["channel"]
                if r["off"] == "0":
                    b = base[ch]; b[0].append(r["aMRN"]); b[1].append(float(r["D_s"])); b[2].append(float(r["over"]) / STEP[ch])
                    b[3].append(float(r["S_s"])); b[4].append(float(r["K"]))
                else:
                    c = cand[ch]; c[0].append(r["aMRN"]); c[1].append(float(r["D_s"])); c[2].append(float(r["over"]) / STEP[ch])
    tune = collections.defaultdict(lambda: [[], []])
    for fp in sorted(glob.glob(f"{ORIG}/policy/lk2_rows_TUNE2p0_[0-9]*.csv")):
        with open(fp) as f:
            for r in csv.DictReader(f):
                if r["channel"] in STEP:
                    t = tune[r["channel"]]; t[0].append(float(r["D_s"])); t[1].append((float(r["over"]) if r["over"] != "" else 0.0) / STEP[r["channel"]])
    if not base or not tune:
        sys.exit("excursion rows or tuning rows are missing")
    rng = np.random.default_rng(SEED)
    out = {"n_bootstrap": B, "seed": SEED, "lambdas": LAMBDAS, "delays_s": DELAYS,
           "schemes": {k: v[0] for k, v in SCHEMES.items()}, "channels": {}}
    for ch in CH:
        P = sorted(pats[ch]); pidx = {p: i for i, p in enumerate(P)}; n = len(P)
        W = bootstrap_weights(rng, n, B)
        rng.uniform(-0.5, 0.5, int(PRIMARY[ch]["n_linked"]))                     # keeps the stream aligned with link_analysis.py
        bp = np.array([pidx[p] for p in base[ch][0]]); bd = np.array(base[ch][1]); bo = np.array(base[ch][2])
        by = np.array(base[ch][3]); bk = np.array(base[ch][4])
        cp = np.array([pidx[p] for p in cand[ch][0]]); cd = np.array(cand[ch][1]); co = np.array(cand[ch][2])
        td = np.array(tune[ch][0]); to = np.array(tune[ch][1])
        flat = lambda x: x.reshape(n, -1)
        boot = lambda x: (W @ flat(x)).reshape((B,) + x.shape[1:])
        res = {"label": NAME[ch], "n_patients": n, "n_excursions": int(bd.size), "n_candidate_excursions": int(cd.size),
               "n_tuning_excursions": int(td.size), "specification": {}, "transport": {}}
        ref = None
        for name, (desc, sc) in SCHEMES.items():
            C = len(sc["edges"]); O = len(sc["over"])
            tc, to_ = cell_index(sc, td, to)
            okmap = np.bincount(tc * O + to_, minlength=C * O).reshape(C, O) >= sc["nmin"]
            n2, d2, y2 = patient_cells(sc, n, bp, bd, bo, by)
            jn, js = patient_cells(sc, n, cp, cd, co)
            pt = contrasts(n2.sum(0), d2.sum(0), y2.sum(0), jn.sum(0), js.sum(0), okmap, sc["is_count"])
            arrs = [boot(x) for x in (n2, d2, y2, jn, js)]
            bt = contrasts(*arrs, okmap, sc["is_count"])
            if name == "default":
                assert np.array_equal(okmap, REFMAP[ch]), f"{ch}: the map re-selected on the tuning rows is not the prespecified map"
                chk = estimates(n2.sum(0), d2.sum(0), y2.sum(0), jn.sum(0), js.sum(0), okmap)
                # the two calibrated contrasts are those of the module estimator exactly; the replayed contrast is taken
                # here on recorded excursion seconds, where the module counts each exact cell at its nominal duration
                # (the two differ only through excursions whose recorded duration is not a multiple of 2 s)
                assert all(abs(float(chk[k]) - float(pt[k])) < 1e-9 for k in ("duration", "feature")), "generic scheme != module estimator"
                res["replay_on_recorded_seconds_minus_nominal_pct"] = round(float(pt["replay"] - chk["replay"]), 4)
                res["share_of_excursions_with_odd_duration"] = round(float(np.mean(bd % 2 != 0)), 5)
                k1 = PRIMARY[ch]["kappa"]["1"]; z1 = PRIMARY[ch]["transport_feature"]["by_offset"]["1"]
                res["matches_primary_record"] = bool(
                    abs(k1["corrected_reduction_pct"] - pt["duration"]) < 0.006 and abs(z1["corrected_reduction_z_pct"] - pt["feature"]) < 0.006
                    and all(abs(a - b) < 0.006 for a, b in zip(k1["corrected_CI"], pct(bt["duration"])))
                    and all(abs(a - b) < 0.006 for a, b in zip(z1["corrected_z_CI"], pct(bt["feature"]))))
                ref = (pt, bt, sc, okmap, (n2, d2, y2, jn, js), arrs)
            res["specification"][name] = {
                "description": desc, "duration_cells": C, "overshoot_bins": O,
                "joint_cells_retained": int(okmap.sum()), "joint_cells_total": int(okmap.size),
                "candidate_seconds_in_pooled_joint_cells_share": round(float(pt["fallback_share"]), 5),
                "reduction_pct": {k: round(float(pt[k]), 3) for k in ("replay", "duration", "feature")},
                "reduction_CI": {k: pct(bt[k]) for k in ("duration", "feature")},
                "difference_from_default_pct": None if name == "default" else {k: round(float(pt[k] - ref[0][k]), 3) for k in ("duration", "feature")},
                "difference_from_default_CI": None if name == "default" else {k: pct(bt[k] - ref[1][k]) for k in ("duration", "feature")}}
        # ------------------------------------------------------------ deliberate violations of reward transport
        pt, bt, sc, okmap, (n2, d2, y2, jn, js), arrs = ref
        C = len(sc["edges"]); O = len(sc["over"]); edges = sc["edges"]
        T = res["transport"]
        th = {k: float(pt["theta_" + k]) for k in ("duration", "feature", "replay")}
        T["uniform_multiplier"] = {str(l): {k: round(100 * (1 - l * th[k]), 3) for k in ("duration", "feature")} for l in LAMBDAS}
        T["uniform_multiplier_CI"] = {str(l): {k: pct(100 * (1 - l * bt["theta_" + k])) for k in ("duration", "feature")} for l in LAMBDAS}
        T["tipping_points"] = {k: {"multiplier_at_which_calibration_equals_replay": round(th["replay"] / th[k], 4),
                                   "multiplier_at_which_reduction_is_zero": round(1.0 / th[k], 4),
                                   "multiplier_at_which_reduction_is_halved": round((1 - 0.5 * (1 - th[k])) / th[k], 4),
                                   "CI_zero": pct(1.0 / bt["theta_" + k])} for k in ("duration", "feature")}
        lo = lambda a, b: ((edges >= a) & (edges < b))[:, None] & np.ones((1, O), bool)
        strata = {"shorter_than_30s": lo(0, 30), "30_to_120s": lo(30, 120), "120s_or_longer": lo(120, np.inf),
                  "overshoot_below_1_step": np.ones((C, 1), bool) & (np.arange(O) == 0)[None, :],
                  "overshoot_1_to_4_steps": np.ones((C, 1), bool) & ((np.arange(O) == 1) | (np.arange(O) == 2))[None, :],
                  "overshoot_4_steps_or_more": np.ones((C, 1), bool) & (np.arange(O) >= 3)[None, :]}
        T["targeted_multiplier"] = {}
        for sname, mask in strata.items():
            T["targeted_multiplier"][sname] = {}
            base_c = contrasts(n2.sum(0), d2.sum(0), y2.sum(0), jn.sum(0), js.sum(0), okmap, sc["is_count"], lam=mask.astype(float))
            share = {k: float(base_c["theta_" + k] / th[k]) for k in ("duration", "feature")}           # share of the candidate burden in the stratum
            T["targeted_multiplier"][sname]["share_of_candidate_linked_burden"] = {k: round(v, 5) for k, v in share.items()}
            for l in (0.5, 0.67, 1.5, 2.0):
                lam = np.where(mask, l, 1.0)
                x = contrasts(n2.sum(0), d2.sum(0), y2.sum(0), jn.sum(0), js.sum(0), okmap, sc["is_count"], lam=lam)
                xb = contrasts(*arrs, okmap, sc["is_count"], lam=lam)
                T["targeted_multiplier"][sname][str(l)] = {k: round(float(x[k]), 3) for k in ("duration", "feature")}
                T["targeted_multiplier"][sname][str(l) + "_CI"] = {k: pct(xb[k]) for k in ("duration", "feature")}
        # alarms that start `delta` seconds later (delta > 0) or earlier (delta < 0) at the candidate limit
        T["onset_shift_s"] = {}
        for delta in DELAYS:
            y_alt = np.maximum(by - delta, 0.0) if delta > 0 else np.where(by > 0, by - delta, 0.0)
            y2c = patient_cells(sc, n, bp, bd, bo, y_alt)[2]
            x = contrasts(n2.sum(0), d2.sum(0), y2.sum(0), jn.sum(0), js.sum(0), okmap, sc["is_count"], y2_cand=y2c.sum(0))
            xb = contrasts(*arrs, okmap, sc["is_count"], y2_cand=boot(y2c))
            T["onset_shift_s"][str(delta)] = {"reduction_pct": {k: round(float(x[k]), 3) for k in ("duration", "feature")},
                                              "reduction_CI": {k: pct(xb[k]) for k in ("duration", "feature")},
                                              "implied_multiplier": {k: round(float(x["theta_" + k] / th[k]), 4) for k in ("duration", "feature")}}
        # reward that follows the depth measured from the limit in force: candidate overshoot + 1 step
        jn_l, js_l = patient_cells(sc, n, cp, cd, co + 1.0)
        x = contrasts(n2.sum(0), d2.sum(0), y2.sum(0), jn_l.sum(0), js_l.sum(0), okmap, sc["is_count"])
        xb = contrasts(arrs[0], arrs[1], arrs[2], boot(jn_l), boot(js_l), okmap, sc["is_count"])
        T["depth_from_limit_in_force"] = {"reduction_pct": round(float(x["feature"]), 3), "reduction_CI": pct(xb["feature"]),
                                          "difference_from_feature_pct": round(float(x["feature"] - pt["feature"]), 3),
                                          "difference_CI": pct(xb["feature"] - bt["feature"]),
                                          "implied_multiplier": round(float(x["theta_feature"] / th["feature"]), 4)}
        # the attached-run count as the reward (alarm counts beside alarm seconds), default scheme
        k2 = patient_cells(sc, n, bp, bd, bo, bk)[2]
        xk = contrasts(n2.sum(0), d2.sum(0), k2.sum(0), jn.sum(0), js.sum(0), okmap, sc["is_count"])
        res["run_count_reward"] = {"reduction_pct": {k: round(float(xk[k]), 3) for k in ("duration", "feature")}}
        out["channels"][ch] = res
        d = res["specification"]
        print(f"{NAME[ch]:8s} n={n} default dur={d['default']['reduction_pct']['duration']:.2f} feat={d['default']['reduction_pct']['feature']:.2f} "
              f"primary-match={res['matches_primary_record']} replay(recorded - nominal)={res['replay_on_recorded_seconds_minus_nominal_pct']:+.4f} "
              f"odd-duration share={res['share_of_excursions_with_odd_duration']:.5f}")
        for name in list(SCHEMES)[1:]:
            x = d[name]
            print(f"    {name:20s} cells={x['duration_cells']:3d}x{x['overshoot_bins']:2d} kept={x['joint_cells_retained']:4d} "
                  f"dur={x['reduction_pct']['duration']:6.2f} ({x['difference_from_default_pct']['duration']:+.2f} {x['difference_from_default_CI']['duration']}) "
                  f"feat={x['reduction_pct']['feature']:6.2f} ({x['difference_from_default_pct']['feature']:+.2f} {x['difference_from_default_CI']['feature']})")
        print("    uniform:", {l: (v["duration"], v["feature"]) for l, v in T["uniform_multiplier"].items()})
        print("    tipping:", {k: (v["multiplier_at_which_calibration_equals_replay"], v["multiplier_at_which_reduction_is_zero"]) for k, v in T["tipping_points"].items()})
        print("    targeted x1.5:", {s: (v["1.5"]["duration"], v["1.5"]["feature"], v["share_of_candidate_linked_burden"]["feature"]) for s, v in T["targeted_multiplier"].items()})
        print("    onset shift:", {dl: (v["reduction_pct"]["duration"], v["reduction_pct"]["feature"], v["implied_multiplier"]["feature"]) for dl, v in T["onset_shift_s"].items()})
        print("    depth from limit in force:", T["depth_from_limit_in_force"])
    os.makedirs(f"{R}/revision", exist_ok=True)
    with open(f"{R}/revision/SPECIFICATION_SENSITIVITY.json", "w") as f:
        json.dump(out, f, indent=1)
    print(f"wrote {R}/revision/SPECIFICATION_SENSITIVITY.json [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
