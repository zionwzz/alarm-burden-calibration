#!/usr/bin/env python3
"""Sensitivity of the application to the linkage convention, with absolute seconds and counts.

Reads the rows written by `scan/scan_linkage_sensitivity.py` and, for every channel and every
linkage convention, reports

  * how much of the recorded alarm time, how many alarm runs and how many excursions are
    classified differently from the default convention;
  * the replayed, duration-only and duration-by-overshoot one-step reductions, with the
    patient-cluster bootstrap interval of each and of its difference from the default convention
    (the same resampled patients are used for every convention, so the difference is paired);
  * linked alarm seconds and attached alarm runs at the limit in force and as standardised to
    the candidate limit, in absolute units and per 100 monitored hours;
  * how often the configurations that make linkage difficult occur at the default convention;
  * the recorded alarm-state fields of the rows the analysis counts and of those it removes.

The estimator is the one in `alarmreplay.linked_reward`, evaluated here on patient-level sums for
all bootstrap replicates at once. The duration-by-overshoot cell map is the prespecified one
(ALARM_FEATURE_MAP) and is held fixed across conventions and replicates. The resampling follows
`analysis/link_analysis.py` draw for draw (one generator, seed 20260902, channels in the same
order), so the default convention returns the primary intervals of that script.

Needs numpy only. Writes <work>/revision/LINKAGE_SENSITIVITY.json, which holds no identifier and
no patient- or admission-level value.

Environment: NBOOT (default 400); ALARM_FEATURE_MAP (required); ALARM_ORIG_WORK (optional: the
working tree of the primary analysis, whose LINK_ANALYSIS.json supplies the number of linked
excursions that keeps the random stream aligned, and is compared with the default convention).
"""
from alarmreplay.paths import WORK as R
import collections, csv, glob, json, os, sys, time
import numpy as np

CH = ["ecgResp-numLimit-respRate-low", "spO2-numLimit-satO2-low", "ecg-numLimit-heartRate-high", "ecg-numLimit-heartRate-low"]
NAME = {CH[0]: "RR low", CH[1]: "SpO2 low", CH[2]: "HR high", CH[3]: "HR low"}
NB = 60; NT = 4; NC = NB + NT; NO = 6
DUR = np.array([2.0 * k for k in range(NB)])
SEED = 20260902
S = f"{R}/sensitivity"


def read(stem):
    for fp in sorted(glob.glob(f"{S}/{stem}_[0-9]*.csv")):
        with open(fp) as f:
            yield from csv.DictReader(f)


def bootstrap_weights(rng, n, B):
    """B patient resamples as a (B, n) matrix of multiplicities, drawn as `cluster_bootstrap` draws them."""
    W = np.zeros((B, n))
    for b in range(B):
        W[b] = np.bincount(rng.integers(0, n, n), minlength=n)
    return W


def ratio(a, b):
    """a / b where b > 0, else 0, broadcasting; the convention of `reward_rates`."""
    a = np.asarray(a, dtype=float); b = np.asarray(b, dtype=float)
    return np.divide(a, np.where(b > 0, b, 1.0), out=np.zeros(np.broadcast(a, b).shape), where=b > 0)


def estimates(n2, d2, y2, jn, js, okmap):
    """The three one-step contrasts and the standardised burdens on arrays (..., NC, NO).

    n2, d2, y2: baseline excursion counts, replayed seconds and reward (linked seconds or attached
    runs) by joint cell; jn, js: candidate counts and seconds by joint cell. Exact cells carry
    counts, pooled tail cells carry seconds; a joint cell outside the map, or empty, takes the
    duration-only rate.
    """
    n1 = n2.sum(-1); d1 = d2.sum(-1); y1 = y2.sum(-1)
    psi1 = ratio(y1, n1); h1 = ratio(y1, d1)                       # duration-only reward per excursion / per second
    ok = okmap & (n2 > 0)
    a2 = np.where(ok, ratio(y2, n2), psi1[..., None]); h2 = np.where(ok, ratio(y2, d2), h1[..., None])

    def feat(JN, JS):
        return (JN[..., :NB, :] * a2[..., :NB, :]).sum((-1, -2)) + (JS[..., NB:, :] * h2[..., NB:, :]).sum((-1, -2))

    def dur(JN, JS):
        return (JN[..., :NB, :] * psi1[..., :NB, None]).sum((-1, -2)) + (JS[..., NB:, :] * h1[..., NB:, None]).sum((-1, -2))

    def rep(JN, JS):
        return JN[..., :NB, :].sum(-1) @ DUR + JS[..., NB:, :].sum((-1, -2))

    r0 = rep(n2, d2); r1 = rep(jn, js)
    d0 = dur(n2, d2); dd1 = dur(jn, js); f0 = feat(n2, d2); f1 = feat(jn, js)
    with np.errstate(divide="ignore", invalid="ignore"):
        return {"replay": 100 * (1 - r1 / r0), "duration": 100 * (1 - dd1 / d0), "feature": 100 * (1 - f1 / f0),
                "rep0": r0, "rep1": r1, "dur0": d0, "dur1": dd1, "feat0": f0, "feat1": f1}


def pct(v, lo=2.5, hi=97.5):
    v = np.asarray(v, dtype=float)
    if np.isfinite(v).sum() < 20: return [None, None]
    return [round(float(np.nanpercentile(v, lo)), 3), round(float(np.nanpercentile(v, hi)), 3)]


def main():
    t0 = time.time()
    B = int(os.environ.get("NBOOT", "400"))
    MAPFILE = os.environ.get("ALARM_FEATURE_MAP", "")
    if not MAPFILE:
        sys.exit("ALARM_FEATURE_MAP is not set: the prespecified duration-by-overshoot cell map is required")
    OKMAP = {ch: np.asarray(v, dtype=bool) for ch, v in json.load(open(MAPFILE)).items()}
    ORIG = os.environ.get("ALARM_ORIG_WORK", "")
    PRIMARY = json.load(open(f"{ORIG}/policy/LINK_ANALYSIS.json")) if ORIG and os.path.exists(f"{ORIG}/policy/LINK_ANALYSIS.json") else None
    # ------------------------------------------------------------------ read the scan rows
    rows = collections.defaultdict(list)                               # channel -> rows
    seen = set()
    for r in read("ls_rows"):
        k = (r["aMRN"], r["aCSN"], r["channel"], r["conv"])
        if k in seen: raise SystemExit(f"duplicate scan row for one admission, channel and convention")
        seen.add(k); rows[r["channel"]].append(r)
    if not rows: raise SystemExit(f"no rows under {S}: run scan/scan_linkage_sensitivity.py first")
    cases = collections.defaultdict(list)
    for r in read("ls_cases"): cases[r["channel"]].append(r)
    flags = collections.defaultdict(collections.Counter)
    for r in read("ls_flags"): flags[r["channel"]][(r["abnormalFlags"], r["inactivationState"], r["sil"])] += int(r["n_rows"])
    convs = []
    for r in rows[CH[0]]:
        if r["conv"] not in convs: convs.append(r["conv"])
    rng = np.random.default_rng(SEED)
    out = {"n_bootstrap": B, "seed": SEED, "conventions": convs, "feature_map": os.path.basename(MAPFILE), "channels": {}}
    np.seterr(divide="ignore", invalid="ignore")                       # an empty channel gives nan, not a warning
    for ch in CH:
        Rw = rows[ch]
        pats = sorted({r["aMRN"] for r in Rw}); pidx = {p: i for i, p in enumerate(pats)}; n = len(pats)
        adm = {(r["aMRN"], r["aCSN"]) for r in Rw}
        # the resampling of analysis/link_analysis.py: B draws of n patients, then the jitter draw
        W = bootstrap_weights(rng, n, B)
        if PRIMARY is not None:
            rng.uniform(-0.5, 0.5, int(PRIMARY[ch]["n_linked"]))
        # monitored time (eligible samples: a limit in force and not silenced), per patient
        elig = np.zeros(n); meas = np.zeros(n); nadm_c = 0
        cs = collections.Counter()
        for r in cases[ch]:
            i = pidx[r["aMRN"]]; elig[i] += 2.0 * float(r["elig_n"]); meas[i] += 2.0 * float(r["meas_n"]); nadm_c += 1
            for k, v in r.items():
                if k not in ("aMRN", "aCSN", "channel"): cs[k] += float(v)
        hours = elig.sum() / 3600.0
        res = {}
        base_est = None
        for cv in convs:
            n2 = np.zeros((n, NC, NO)); d2 = np.zeros((n, NC, NO)); s2 = np.zeros((n, NC, NO)); k2 = np.zeros((n, NC, NO))
            jn = np.zeros((n, NC, NO)); js = np.zeros((n, NC, NO))
            tot = collections.Counter(); nrun_cmp = 0; unl_p = np.zeros(n)
            for r in Rw:
                if r["conv"] != cv: continue
                i = pidx[r["aMRN"]]; unl_p[i] += float(r["unl_secs"])
                for key in ("n_exc", "exc_secs", "n_exc_linked", "n_runs", "ann_secs", "n_runs_unl", "unl_secs", "alarm_samples",
                            "alarm_reclass", "n_exc_default", "exc_changed", "cand_n_exc", "cand_secs"):
                    tot[key] += float(r[key])
                if r["runs_status_changed"] != "":
                    tot["runs_status_changed"] += float(r["runs_status_changed"]); tot["runs_host_changed"] += float(r["runs_host_changed"])
                    nrun_cmp += int(r["n_runs"])
                if r["base_joint"]:
                    for e in r["base_joint"].split(";"):
                        c, ob, cnt, sec, y, k = e.split(":"); c = int(c); ob = int(ob)
                        n2[i, c, ob] += int(cnt); d2[i, c, ob] += int(sec); s2[i, c, ob] += float(y); k2[i, c, ob] += int(k)
                if r["cand_joint"]:
                    for e in r["cand_joint"].split(";"):
                        c, ob, cnt, sec = e.split(":"); jn[i, int(c), int(ob)] += int(cnt); js[i, int(c), int(ob)] += int(sec)
            assert abs(n2.sum() - tot["n_exc"]) < 1e-6 and abs(d2.sum() - tot["exc_secs"]) < 1e-6, (ch, cv, "baseline cells")
            assert abs(jn.sum() - tot["cand_n_exc"]) < 1e-6 and abs(js.sum() - tot["cand_secs"]) < 1e-6, (ch, cv, "candidate cells")
            assert abs(s2.sum() + tot["unl_secs"] - tot["ann_secs"]) < 0.5, (ch, cv, "linked + unlinked = recorded")
            ok = OKMAP[ch]
            flat = lambda x: x.reshape(n, -1)
            pt = estimates(n2.sum(0), d2.sum(0), s2.sum(0), jn.sum(0), js.sum(0), ok)
            ptk = estimates(n2.sum(0), d2.sum(0), k2.sum(0), jn.sum(0), js.sum(0), ok)
            bs = [(W @ flat(x)).reshape(B, NC, NO) for x in (n2, d2, s2, k2, jn, js)]
            bt = estimates(bs[0], bs[1], bs[2], bs[4], bs[5], ok)
            btk = estimates(bs[0], bs[1], bs[3], bs[4], bs[5], ok)
            eb = W @ elig                                                    # eligible seconds in each replicate
            unl_b = W @ unl_p
            if cv == "default": base_est = (pt, bt)
            linked = float(s2.sum()); unl = tot["unl_secs"]; ann = tot["ann_secs"]
            q0 = unl / ann
            rec = {
                "n_patients": n, "n_admissions": len(adm), "n_excursions": int(tot["n_exc"]), "excursion_seconds": tot["exc_secs"],
                "linked_excursion_share": round(tot["n_exc_linked"] / tot["n_exc"], 5),
                "n_alarm_runs": int(tot["n_runs"]), "alarm_seconds": ann, "linked_alarm_seconds": round(linked, 1),
                "unlinked_alarm_seconds": unl, "unlinked_share_of_alarm_seconds": round(q0, 5),
                "unlinked_runs": int(tot["n_runs_unl"]), "unlinked_share_of_runs": round(tot["n_runs_unl"] / max(tot["n_runs"], 1), 5),
                "alarm_records_reclassified_share": round(tot["alarm_reclass"] / max(tot["alarm_samples"], 1), 5),
                "default_excursions_with_changed_reward_share": round(tot["exc_changed"] / max(tot["n_exc_default"], 1), 5),
                "default_excursions_with_changed_reward": int(tot["exc_changed"]),
                "runs_linked_status_changed_share": (round(tot["runs_status_changed"] / nrun_cmp, 5) if nrun_cmp else None),
                "runs_attributed_differently_share": (round(tot["runs_host_changed"] / nrun_cmp, 5) if nrun_cmp else None),
                "runs_linked_status_changed": (int(tot["runs_status_changed"]) if nrun_cmp else None),
                "runs_attributed_differently": (int(tot["runs_host_changed"]) if nrun_cmp else None),
                "reduction_pct": {k: round(float(pt[k]), 3) for k in ("replay", "duration", "feature")},
                "reduction_CI": {k: pct(bt[k]) for k in ("replay", "duration", "feature")},
                "difference_from_default_pct": None if cv == "default" else
                    {k: round(float(pt[k] - base_est[0][k]), 3) for k in ("replay", "duration", "feature")},
                "difference_from_default_CI": None if cv == "default" else
                    {k: pct(bt[k] - base_est[1][k]) for k in ("replay", "duration", "feature")},
                "calibration_minus_replay_pct": {k: round(float(pt[k] - pt["replay"]), 3) for k in ("duration", "feature")},
                "calibration_minus_replay_CI": {k: pct(bt[k] - bt["replay"]) for k in ("duration", "feature")},
                # absolute linked burden: seconds and attached alarm runs, at the limit in force and standardised
                "linked_seconds": {"observed": round(linked, 1),
                                   "standardised_baseline": {"duration": round(float(pt["dur0"]), 1), "feature": round(float(pt["feat0"]), 1)},
                                   "standardised_candidate": {"duration": round(float(pt["dur1"]), 1), "feature": round(float(pt["feat1"]), 1)},
                                   "candidate_CI": {"duration": pct(bt["dur1"]), "feature": pct(bt["feat1"])}},
                "linked_runs": {"observed": int(k2.sum()),
                                "standardised_baseline": {"duration": round(float(ptk["dur0"]), 1), "feature": round(float(ptk["feat0"]), 1)},
                                "standardised_candidate": {"duration": round(float(ptk["dur1"]), 1), "feature": round(float(ptk["feat1"]), 1)},
                                "reduction_pct": {k: round(float(ptk[k]), 3) for k in ("duration", "feature")},
                                "reduction_CI": {k: pct(btk[k]) for k in ("duration", "feature")}},
                "replayed_seconds": {"baseline": float(pt["rep0"]), "candidate": float(pt["rep1"])},
                "replayed_excursions": {"baseline": int(tot["n_exc"]), "candidate": int(tot["cand_n_exc"])},
            }
            if cv == "default":
                per100 = lambda x: round(float(x) / hours * 100.0, 3)
                rec["monitored_hours_eligible"] = round(hours, 1)
                rec["measurement_hours"] = round(meas.sum() / 3600.0, 1)
                rec["per_100_monitored_hours"] = {
                    "linked_alarm_seconds_observed": per100(linked),
                    "linked_alarm_seconds_candidate": {"duration": per100(pt["dur1"]), "feature": per100(pt["feat1"])},
                    "linked_alarm_seconds_candidate_CI": {"duration": pct(bt["dur1"] / eb * 360000.0), "feature": pct(bt["feat1"] / eb * 360000.0)},
                    "linked_alarm_seconds_observed_CI": pct(bt["dur0"] / eb * 360000.0),
                    "linked_runs_observed": per100(k2.sum()),
                    "linked_runs_candidate": {"duration": per100(ptk["dur1"]), "feature": per100(ptk["feat1"])},
                    "linked_runs_candidate_CI": {"duration": pct(btk["dur1"] / eb * 360000.0), "feature": pct(btk["feat1"] / eb * 360000.0)},
                    "unlinked_alarm_seconds": per100(unl), "unlinked_runs": per100(tot["n_runs_unl"]),
                    "all_alarm_seconds": per100(ann), "all_alarm_runs": per100(tot["n_runs"]),
                    "excursions": per100(tot["n_exc"]), "excursion_seconds": per100(tot["exc_secs"])}
                # total recorded alarm seconds under two scenarios for the unlinked component (theorem, part iii):
                # unlinked seconds unchanged by the candidate limit, or scaling with the replayed reduction
                th = {"duration": pt["dur1"] / pt["dur0"], "feature": pt["feat1"] / pt["feat0"]}       # candidate / baseline linked burden
                thb = {"duration": bt["dur1"] / bt["dur0"], "feature": bt["feat1"] / bt["feat0"]}
                lb = bt["dur0"]                                                 # observed linked seconds in each replicate
                rec["total_recorded_reduction_pct"] = {
                    spec: {"unlinked_unchanged": round(float(100 * (1 - (th[spec] * linked + unl) / ann)), 3),
                           "unlinked_scales_with_replay": round(float(100 * (1 - (th[spec] * linked + unl * pt["rep1"] / pt["rep0"]) / ann)), 3),
                           "unlinked_scales_with_calibration": round(float(pt[spec]), 3)}
                    for spec in ("duration", "feature")}
                rec["total_recorded_reduction_CI"] = {
                    spec: {"unlinked_unchanged": pct(100 * (1 - (thb[spec] * lb + unl_b) / (lb + unl_b))),
                           "unlinked_scales_with_replay": pct(100 * (1 - (thb[spec] * lb + unl_b * bt["rep1"] / bt["rep0"]) / (lb + unl_b)))}
                    for spec in ("duration", "feature")}
                rec["difficult_configurations"] = {
                    "linked_runs": int(cs["n_runs"] - cs["n_unl"]),
                    "linked_run_seconds": cs["run_secs"] - cs["secs_unl"],
                    "runs_overlapping_two_or_more_excursions": int(cs["n_span2"]), "their_seconds": cs["secs_span2"],
                    "runs_outlasting_their_excursion": int(cs["n_ext_pos"]), "runs_outlasting_by_more_than_10s": int(cs["n_ext_gt10"]),
                    "seconds_recorded_after_the_last_crossing": cs["secs_after_end"],
                    "runs_starting_before_their_excursion": int(cs["n_lead_neg"]),
                    "excursions_with_more_than_one_run": int(cs["n_exc_multi"]), "excursions_bridging_a_gap": int(cs["n_exc_bridged"]),
                    "unlinked_runs": int(cs["n_unl"]), "unlinked_seconds": cs["secs_unl"],
                    "unlinked_overlapping_only_an_excursion_begun_more_than_30s_earlier": [int(cs["n_unl_window"]), cs["secs_unl_window"]],
                    "unlinked_sharing_one_sample_only": [int(cs["n_unl_touch"]), cs["secs_unl_touch"]],
                    "unlinked_overlapping_no_excursion": [int(cs["n_unl_none"]), cs["secs_unl_none"]]}
                fl = flags[ch]; nrows = sum(fl.values())
                counted = sum(v for (a_, ina, sl), v in fl.items() if ina == "enabled" and sl != "True")
                rec["alarm_rows"] = {
                    "n_rows": nrows, "counted_enabled_not_silenced": counted,
                    "removed_silenced": sum(v for (a_, ina, sl), v in fl.items() if sl == "True"),
                    "removed_not_enabled": sum(v for (a_, ina, sl), v in fl.items() if ina != "enabled"),
                    "by_abnormalFlags": dict(sorted(collections.Counter({a_: sum(v for (a2_, _, _), v in fl.items() if a2_ == a_)
                                                                         for a_ in {k[0] for k in fl}}).items(), key=lambda kv: -kv[1])[:12]),
                    "by_inactivationState": dict(collections.Counter({s_: sum(v for (_, s2_, _), v in fl.items() if s2_ == s_) for s_ in {k[1] for k in fl}})),
                    "by_sil": dict(collections.Counter({s_: sum(v for (_, _, s2_), v in fl.items() if s2_ == s_) for s_ in {k[2] for k in fl}}))}
                # contributions to the candidate burden by duration band and overshoot bin (for the transport sensitivity)
                n2s, d2s, s2s, jns, jss = n2.sum(0), d2.sum(0), s2.sum(0), jn.sum(0), js.sum(0)
                n1 = n2s.sum(-1); d1 = d2s.sum(-1); y1 = s2s.sum(-1); psi1 = ratio(y1, n1); h1 = ratio(y1, d1)
                okc = ok & (n2s > 0)
                a2 = np.where(okc, ratio(s2s, n2s), psi1[:, None]); h2 = np.where(okc, ratio(s2s, d2s), h1[:, None])
                cf = np.concatenate([jns[:NB] * a2[:NB], jss[NB:] * h2[NB:]])            # candidate linked seconds by joint cell, feature
                cd = np.concatenate([jns[:NB] * psi1[:NB, None], jss[NB:] * h1[NB:, None]])
                bands = {"lt10s": (0, 5), "10to30s": (5, 15), "30to60s": (15, 30), "60to120s": (30, 60), "120to600s": (60, 63), "ge600s": (63, 64)}
                rec["candidate_burden_shares"] = {
                    "by_duration_band": {k: {"duration": round(float(cd[a:b].sum() / cd.sum()), 5), "feature": round(float(cf[a:b].sum() / cf.sum()), 5),
                                             "candidate_replayed_seconds": round(float((np.concatenate([jns[:NB] * DUR[:, None], jss[NB:]])[a:b]).sum()
                                                                                       / pt["rep1"]), 5)} for k, (a, b) in bands.items()},
                    "by_overshoot_bin": {str(o): {"duration": round(float(cd[:, o].sum() / cd.sum()), 5), "feature": round(float(cf[:, o].sum() / cf.sum()), 5)}
                                         for o in range(NO)},
                    "baseline_by_duration_band": {k: round(float(s2s[a:b].sum() / s2s.sum()), 5) for k, (a, b) in bands.items()},
                    "baseline_by_overshoot_bin": {str(o): round(float(s2s[:, o].sum() / s2s.sum()), 5) for o in range(NO)}}
                if PRIMARY is not None:
                    P = PRIMARY[ch]; k1 = P["kappa"]["1"]; z1 = P["transport_feature"]["by_offset"]["1"]
                    rec["primary_record"] = {
                        "n_patients": P["n_patients"], "n_excursions": P["n_excursions"], "link_share": round(P["link_share"], 5),
                        "replay": k1["replayed_reduction_pct"], "duration": k1["corrected_reduction_pct"], "duration_CI": k1["corrected_CI"],
                        "feature": z1["corrected_reduction_z_pct"], "feature_CI": z1["corrected_z_CI"],
                        "unlinked_share": P["level"]["unl4_share"]}
                    rec["matches_primary_record"] = bool(
                        P["n_patients"] == n and P["n_excursions"] == int(tot["n_exc"])
                        and abs(k1["replayed_reduction_pct"] - pt["replay"]) < 0.006 and abs(k1["corrected_reduction_pct"] - pt["duration"]) < 0.006
                        and abs(z1["corrected_reduction_z_pct"] - pt["feature"]) < 0.006
                        and all(abs(a_ - b_) < 0.006 for a_, b_ in zip(k1["corrected_CI"], pct(bt["duration"])))
                        and all(abs(a_ - b_) < 0.006 for a_, b_ in zip(z1["corrected_z_CI"], pct(bt["feature"]))))
            res[cv] = rec
        out["channels"][ch] = {"label": NAME[ch], "conventions": res}
        d = res["default"]
        print(f"{NAME[ch]:8s} n={n} exc={d['n_excursions']} linked={d['linked_excursion_share']:.3f} unl={d['unlinked_share_of_alarm_seconds']:.3f} "
              f"replay={d['reduction_pct']['replay']:.2f} dur={d['reduction_pct']['duration']:.2f} {d['reduction_CI']['duration']} "
              f"feat={d['reduction_pct']['feature']:.2f} {d['reduction_CI']['feature']} primary-match={d.get('matches_primary_record')}")
        for cv in convs[1:]:
            x = res[cv]
            print(f"    {cv:8s} reclass={100 * x['alarm_records_reclassified_share']:6.2f}% exc-changed={100 * x['default_excursions_with_changed_reward_share']:6.2f}% "
                  f"unl={100 * x['unlinked_share_of_alarm_seconds']:5.1f}% replay={x['reduction_pct']['replay']:6.2f} dur={x['reduction_pct']['duration']:6.2f} "
                  f"feat={x['reduction_pct']['feature']:6.2f} d-dur={x['difference_from_default_pct']['duration']:+.2f} {x['difference_from_default_CI']['duration']} "
                  f"d-feat={x['difference_from_default_pct']['feature']:+.2f} {x['difference_from_default_CI']['feature']}")
    os.makedirs(f"{R}/revision", exist_ok=True)
    with open(f"{R}/revision/LINKAGE_SENSITIVITY.json", "w") as f:
        json.dump(out, f, indent=1)
    print(f"wrote {R}/revision/LINKAGE_SENSITIVITY.json [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
