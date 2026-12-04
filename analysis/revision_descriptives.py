#!/usr/bin/env python3
"""Aggregate descriptions the revision reports beside the estimates.

Reads the default-convention rows of `scan/scan_linkage_sensitivity.py` and the rows of
`scan/scan_alarm_spacing.py`, and writes <work>/revision/REVISION_DESCRIPTIVES.json with

  heatmap       per channel, the duration-group by overshoot-bin cells of Figure 4: the excursion
                count, the ratio of linked alarm seconds to excursion seconds, the share of excursions
                with any linked alarm, and how much of the cell the feature-augmented estimator
                reads from the duration-only rate because the prespecified map coarsens it. A cell
                with fewer than 30 excursions reports its status only, as the primary export does;
  duration      per channel and duration cell, the same coarsening shares along the duration axis;
  dispersion    per channel, how unequal patients are in excursion counts and in linked alarm
                seconds (coefficient of variation, the gamma-mixing shape a mixed-Poisson count with
                that dispersion would have, and the share contributed by the top tenth of patients);
  availability  per channel, the distribution over admissions of the monitored span and of the
                measured time within it;
  alarm_record_spacing  per channel, how the kept alarm records are spaced: records per distinct
                time stamp, the share of time stamps that carry more than one record, and the
                shares of successive time stamps inside a run that are 1, 2, 3 and 4 seconds apart
                (from the rows of `scan/scan_alarm_spacing.py`, which must reproduce the alarm
                runs and alarm-active seconds of the linkage scan row by row).

Every value is a count, a share or a quantile over a channel; no identifier and no patient- or
admission-level value is written. Needs numpy only.

Environment: ALARM_FEATURE_MAP (required).
"""
from alarmreplay.paths import WORK as R
import collections, csv, glob, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linkage_sensitivity import CH, NAME  # noqa: E402

STEP = {"ecg-numLimit-heartRate-high": 5.0, "ecg-numLimit-heartRate-low": 5.0,
        "spO2-numLimit-satO2-low": 1.0, "ecgResp-numLimit-respRate-low": 1.0}
OBE = [0, 1, 2, 4, 8, 16]
NB, NT, NO = 60, 4, 6
NC = NB + NT
TAIL = [120.0, 180.0, 300.0, 600.0]
GROUPS = [("<10s", 0, 5), ("10-20s", 5, 10), ("20-40s", 10, 20), ("40-120s", 20, NB), (">=120s", NB, NC)]
REPORT_FLOOR = 30                # the reporting floor of the primary export for a duration-by-overshoot cell
QS = [0.10, 0.25, 0.50, 0.75, 0.90]


def cell(d):
    """Duration cell: 2-second cells below 120 s, then the pooled tails at 120, 180, 300 and 600 s."""
    d = np.asarray(d, dtype=float)
    return np.where(d < 120.0, np.minimum((d // 2).astype(int), NB - 1), NB + np.searchsorted(TAIL, d, side="right") - 1)


def obin(over_steps):
    return np.clip(np.searchsorted(OBE, over_steps, side="right") - 1, 0, NO - 1)


def rnd(x, k=4):
    return None if x is None or not np.isfinite(x) else round(float(x), k)


def dispersion(v):
    """How unequal the patient totals `v` are."""
    v = np.asarray(v, dtype=float)
    m = v.mean(); var = v.var(ddof=1)
    top = np.sort(v)[::-1][: max(1, int(round(0.10 * v.size)))].sum() / v.sum() if v.sum() > 0 else float("nan")
    return {"patients": int(v.size), "patients_with_none": int((v == 0).sum()), "mean": rnd(m, 2), "median": rnd(np.median(v), 1),
            "coefficient_of_variation": rnd(np.sqrt(var) / m, 3),
            "implied_gamma_shape": rnd(m * m / (var - m), 3) if var > m else None,
            "share_from_top_tenth_of_patients": rnd(top, 3)}


def main():
    MAPFILE = os.environ.get("ALARM_FEATURE_MAP", "")
    if not MAPFILE:
        sys.exit("ALARM_FEATURE_MAP is not set")
    OKMAP = {ch: np.asarray(v, dtype=bool) for ch, v in json.load(open(MAPFILE)).items()}
    S = f"{R}/sensitivity"
    pats = collections.defaultdict(set); span = collections.defaultdict(list); meas = collections.defaultdict(list)
    elig = collections.defaultdict(list); adm_span = collections.defaultdict(float); case_runs = {}
    for fp in sorted(glob.glob(f"{S}/ls_cases_[0-9]*.csv")):
        with open(fp) as f:
            for r in csv.DictReader(f):
                ch = r["channel"]; pats[ch].add(r["aMRN"])
                case_runs[(r["aMRN"], r["aCSN"], ch)] = (int(r["n_runs"]), int(float(r["run_secs"])))
                span[ch].append(float(r["meas_span"]) / 3600.0); meas[ch].append(2.0 * float(r["meas_n"]) / 3600.0)
                elig[ch].append(2.0 * float(r["elig_n"]) / 3600.0)
                k = (r["aMRN"], r["aCSN"]); adm_span[k] = max(adm_span[k], float(r["meas_span"]) / 3600.0)
    base = collections.defaultdict(lambda: [[], [], [], []]); cand = collections.defaultdict(lambda: [[], []])
    for fp in sorted(glob.glob(f"{S}/ls_exc_[0-9]*.csv")):
        with open(fp) as f:
            for r in csv.DictReader(f):
                ch = r["channel"]
                if r["off"] == "0":
                    b = base[ch]; b[0].append(r["aMRN"]); b[1].append(float(r["D_s"])); b[2].append(float(r["over"]) / STEP[ch]); b[3].append(float(r["S_s"]))
                else:
                    c = cand[ch]; c[0].append(float(r["D_s"])); c[1].append(float(r["over"]) / STEP[ch])
    if not base:
        sys.exit(f"no excursion rows under {S}")
    SPK = ("records", "times", "times_multi", "gap1", "gap2", "gap3", "gap4", "n_runs", "run_secs", "paused")
    spc = collections.defaultdict(lambda: dict.fromkeys(SPK, 0)); seen = set()
    for fp in sorted(glob.glob(f"{S}/as_rows_[0-9]*.csv")):
        with open(fp) as f:
            for r in csv.DictReader(f):
                k = (r["aMRN"], r["aCSN"], r["channel"])
                if k in seen:
                    sys.exit(f"alarm-spacing rows repeat an admission and channel in {fp}")
                seen.add(k)
                # the spacing scan must have formed the runs the linkage scan formed
                if case_runs.get(k) != (int(r["n_runs"]), int(r["run_secs"])):
                    sys.exit(f"alarm-spacing row and linkage row disagree on the runs of one admission ({r['channel']})")
                for q in SPK:
                    spc[r["channel"]][q] += int(r[q])
    if seen != set(case_runs):
        sys.exit(f"alarm-spacing rows cover {len(seen)} admission-channel pairs, the linkage scan {len(case_runs)}: "
                 "run scan/scan_alarm_spacing.py to completion")
    out = {"report_floor": REPORT_FLOOR, "duration_groups": [g[0] for g in GROUPS], "overshoot_bin_edges_in_steps": OBE,
           "feature_map": os.path.basename(MAPFILE), "channels": {}}
    for ch in CH:
        P = sorted(pats[ch]); pidx = {p: i for i, p in enumerate(P)}; n = len(P)
        pid = np.array([pidx[p] for p in base[ch][0]]); D = np.array(base[ch][1]); OV = np.array(base[ch][2]); Y = np.array(base[ch][3])
        C = cell(D); OB = obin(OV); ok = OKMAP[ch]
        coarse = ~ok[C, OB]                                            # this excursion's joint cell is read from the duration rate
        cD = np.array(cand[ch][0]); cC = cell(cD); cOB = obin(np.array(cand[ch][1])); ccoarse = ~ok[cC, cOB]
        hm = []
        for g, lo, hi in GROUPS:
            for b in range(NO):
                m = (C >= lo) & (C < hi) & (OB == b); k = int(m.sum())
                mc = (cC >= lo) & (cC < hi) & (cOB == b); kc = int(mc.sum())
                cells_in = [(c, b) for c in range(lo, hi)]
                e = {"duration_group": g, "overshoot_bin": b,
                     "status": "empty" if k == 0 else ("below_floor" if k < REPORT_FLOOR else "reported"),
                     "fine_cells": len(cells_in), "fine_cells_coarsened_in_map": int(sum(not ok[c, b] for c, b in cells_in)),
                     "candidate_status": "empty" if kc == 0 else ("below_floor" if kc < REPORT_FLOOR else "reported")}
                if k >= REPORT_FLOOR:
                    e.update(excursions=k, ratio=rnd(Y[m].sum() / D[m].sum()), linked_share=rnd((Y[m] > 0).mean()),
                             share_of_excursions_coarsened=rnd(coarse[m].mean()),
                             share_of_excursion_seconds_coarsened=rnd(D[m][coarse[m]].sum() / D[m].sum()),
                             share_of_channel_excursion_seconds=rnd(D[m].sum() / D.sum()),
                             share_of_channel_linked_seconds=rnd(Y[m].sum() / Y.sum()))
                if kc >= REPORT_FLOOR:
                    e.update(candidate_excursions=kc, candidate_share_of_seconds_coarsened=rnd(cD[mc][ccoarse[mc]].sum() / cD[mc].sum()),
                             candidate_share_of_channel_seconds=rnd(cD[mc].sum() / cD.sum()))
                hm.append(e)
        dur = []
        for g, lo, hi in GROUPS:
            m = (C >= lo) & (C < hi); mc = (cC >= lo) & (cC < hi)
            dur.append({"duration_group": g, "excursions": int(m.sum()), "ratio": rnd(Y[m].sum() / D[m].sum()) if m.sum() >= REPORT_FLOOR else None,
                        "share_of_excursions_coarsened": rnd(coarse[m].mean()) if m.sum() >= REPORT_FLOOR else None,
                        "candidate_excursions": int(mc.sum()),
                        "candidate_share_of_seconds_coarsened": rnd(cD[mc][ccoarse[mc]].sum() / cD[mc].sum()) if mc.sum() >= REPORT_FLOOR else None})
        nexc = np.bincount(pid, minlength=n); ysum = np.bincount(pid, weights=Y, minlength=n); dsum = np.bincount(pid, weights=D, minlength=n)
        q = lambda v: [rnd(x, 2) for x in np.quantile(np.asarray(v), QS)]
        out["channels"][ch] = {
            "label": NAME[ch], "n_excursions": int(D.size), "n_candidate_excursions": int(cD.size),
            "map_cells_retained": int(ok.sum()), "map_cells_total": int(ok.size),
            "share_of_excursions_in_coarsened_cells": rnd(coarse.mean()),
            "share_of_candidate_seconds_in_coarsened_cells": rnd(cD[ccoarse].sum() / cD.sum()),
            "heatmap": hm, "duration": dur,
            "dispersion": {"excursions_per_patient": dispersion(nexc), "excursion_seconds_per_patient": dispersion(dsum),
                           "linked_alarm_seconds_per_patient": dispersion(ysum),
                           "excursions_per_patient_quantiles": dict(zip(map(str, QS), q(nexc)))},
            "availability": {"admissions": len(span[ch]), "quantiles": QS,
                             "monitored_span_hours": q(span[ch]), "measured_hours": q(meas[ch]), "eligible_hours": q(elig[ch]),
                             "mean_monitored_span_hours": rnd(np.mean(span[ch]), 2),
                             "share_of_admissions_with_span_up_to_24h": rnd(np.mean(np.asarray(span[ch]) <= 24.0), 3),
                             "share_of_admissions_with_span_over_72h": rnd(np.mean(np.asarray(span[ch]) > 72.0), 3),
                             "measured_share_of_span": rnd(np.sum(meas[ch]) / np.sum(span[ch]), 3)}}
        z = spc[ch]; ng = z["gap1"] + z["gap2"] + z["gap3"] + z["gap4"]
        out["channels"][ch]["alarm_record_spacing"] = {
            "records": z["records"], "distinct_time_stamps": z["times"], "audio_paused_records_removed": z["paused"],
            "records_per_time_stamp": rnd(z["records"] / z["times"]),
            "share_of_time_stamps_with_more_than_one_record": rnd(z["times_multi"] / z["times"], 5),
            "successive_time_stamps_within_a_run": ng,
            "share_of_them_by_gap_seconds": {str(g): rnd(z[f"gap{g}"] / ng, 5) for g in (1, 2, 3, 4)},
            "alarm_runs": z["n_runs"], "alarm_seconds": z["run_secs"],
            "alarm_seconds_per_record": rnd(z["run_secs"] / z["records"])}
    a = np.array(list(adm_span.values()))
    out["availability_any_channel"] = {"admissions": int(a.size), "quantiles": QS, "monitored_span_hours": [rnd(x, 2) for x in np.quantile(a, QS)],
                                       "mean_monitored_span_hours": rnd(a.mean(), 2),
                                       "share_with_span_up_to_24h": rnd(np.mean(a <= 24.0), 3), "share_with_span_over_72h": rnd(np.mean(a > 72.0), 3)}
    os.makedirs(f"{R}/revision", exist_ok=True)
    with open(f"{R}/revision/REVISION_DESCRIPTIVES.json", "w") as f:
        json.dump(out, f, indent=1)
    for ch in CH:
        c = out["channels"][ch]; d = c["dispersion"]["excursions_per_patient"]
        print(f"{c['label']:9s} excursions {c['n_excursions']:6d}  coarsened share {c['share_of_excursions_in_coarsened_cells']}"
              f"  CV(excursions/patient) {d['coefficient_of_variation']}  shape {d['implied_gamma_shape']}"
              f"  span q50 {c['availability']['monitored_span_hours'][2]} h")
        z = c["alarm_record_spacing"]
        print(f"{'':9s} alarm records {z['records']:7d}  per time stamp {z['records_per_time_stamp']}"
              f"  time stamps with more than one {z['share_of_time_stamps_with_more_than_one_record']}"
              f"  gaps of 1 s {z['share_of_them_by_gap_seconds']['1']}  seconds per record {z['alarm_seconds_per_record']}")
    print("wrote", f"{R}/revision/REVISION_DESCRIPTIVES.json")


if __name__ == "__main__":
    main()
