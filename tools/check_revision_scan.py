#!/usr/bin/env python3
"""Check the linkage-sensitivity scan against the scans behind the primary analysis.

At its default convention `scan/scan_linkage_sensitivity.py` re-derives what three primary
scanners derived: the linked excursions (`scan_linkage.py`), their overshoot
(`scan_linkage_features.py`) and the joint replay at the limit in force and one step beyond it
(`scan_counterfactual_joint.py`). This script compares the two, admission by admission and
channel by channel, and prints counts only.

  ALARM_WORK        the working tree holding the sensitivity scan (<work>/sensitivity/ls_*)
  ALARM_ORIG_WORK   the working tree of the primary analysis (<orig>/policy/lk_rows_* and so on)

Exit status 0 if every comparison holds, 1 otherwise.
"""
import collections, csv, glob, os, sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from alarmreplay.paths import WORK as R  # noqa: E402

ORIG = os.environ.get("ALARM_ORIG_WORK", "")
if not ORIG:
    sys.exit("ALARM_ORIG_WORK is not set")


def read(pattern):
    for fp in sorted(glob.glob(pattern)):
        with open(fp) as f:
            yield from csv.DictReader(f)


def key(r):
    return (r["aMRN"], r["aCSN"], r["channel"])


def main():
    bad = 0
    # 1. excursion rows: duration, linked seconds, attached runs, in order
    mine = collections.defaultdict(list); over_mine = collections.defaultdict(list); cand = collections.defaultdict(list)
    for r in read(f"{R}/sensitivity/ls_exc_[0-9]*.csv"):
        if r["off"] == "0":
            mine[key(r)].append((r["D_s"], r["S_s"], r["K"])); over_mine[key(r)].append(float(r["over"]))
        else:
            cand[key(r)].append((int(r["D_s"]), float(r["over"])))
    ref = collections.defaultdict(list)
    for r in read(f"{ORIG}/policy/lk_rows_[0-9]*.csv"):
        ref[key(r)].append((r["D_s"], (r["S_s"] if r["A"] == "1" else "0"), r["K"]))
    n_exc = sum(len(v) for v in ref.values())
    same = sum(1 for k in set(ref) | set(mine) if ref.get(k) == mine.get(k))
    print(f"excursion rows: {n_exc} primary, {sum(len(v) for v in mine.values())} here; "
          f"{same} of {len(set(ref) | set(mine))} admission-channels identical")
    bad += same != len(set(ref) | set(mine))
    # 2. overshoot, unrounded
    ref_over = collections.defaultdict(list)
    for r in read(f"{ORIG}/policy/lk2_rows_FIT4p0_[0-9]*.csv"):
        ref_over[key(r)].append(float(r["over"]) if r["over"] != "" else None)
    same = sum(1 for k in set(ref_over) | set(over_mine) if ref_over.get(k) == over_mine.get(k))
    print(f"overshoot of each excursion: {same} of {len(set(ref_over) | set(over_mine))} admission-channels identical")
    bad += same != len(set(ref_over) | set(over_mine))
    # 3. totals at the 4-second and 30-second merge gaps
    tot = {key(r): r for r in read(f"{ORIG}/policy/lk_tot_[0-9]*.csv")}
    d = {}; g = {}; base = {}; cj = {}
    for r in read(f"{R}/sensitivity/ls_rows_[0-9]*.csv"):
        if r["conv"] == "default":
            d[key(r)] = r
            base[key(r)] = ";".join(":".join(e.split(":")[:4]) for e in r["base_joint"].split(";")) if r["base_joint"] else None
            cj[key(r)] = r["cand_joint"] or None
        elif r["conv"] == "g30":
            g[key(r)] = r
    ok4 = sum(1 for k, r in tot.items() if k in d and
              tuple(int(float(d[k][c])) for c in ("exc_secs", "ann_secs", "unl_secs", "n_exc", "n_runs")) ==
              tuple(int(float(r[c])) for c in ("exc4", "ann4", "unl4", "nexc4", "nann4")))
    ok30 = sum(1 for k, r in tot.items() if k in g and
               tuple(int(float(g[k][c])) for c in ("exc_secs", "ann_secs", "unl_secs")) ==
               tuple(int(float(r[c])) for c in ("exc30", "ann30", "unl30")))
    print(f"totals: {len(tot)} primary admission-channels, {len(d)} here; identical at the 4-second gap {ok4}, at the 30-second gap {ok30}")
    bad += not (ok4 == ok30 == len(tot) == len(d))
    # 4. joint cells at the limit in force and one step beyond (last complete primary row wins, as in link_analysis.py)
    pd3 = {}
    for r in read(f"{ORIG}/policy/pd3_rows_[0-9].csv"):
        try:
            if r["offset_step"] not in ("0", "1"): continue
            ent = [tuple(int(x) for x in e.split(":")) for e in r["joint"].split(";")]
            if sum(e[2] for e in ent) != int(r["n_exc"]) or sum(e[3] for e in ent) != int(r["sum_secs"]): continue
        except Exception:
            continue
        pd3[(key(r), r["offset_step"])] = r["joint"]
    ok0 = sum(1 for k in d if base[k] == pd3.get((k, "0")))
    ok1 = sum(1 for k in d if cj[k] == pd3.get((k, "1")))
    print(f"joint cells: identical at the limit in force {ok0} of {len(d)}, one step beyond {ok1} of {len(d)}")
    bad += not (ok0 == ok1 == len(d))
    # 5. the candidate excursion rows rebin to the candidate joint cells
    import bisect
    step = {"ecg-numLimit-heartRate-high": 5.0, "ecg-numLimit-heartRate-low": 5.0, "spO2-numLimit-satO2-low": 1.0, "ecgResp-numLimit-respRate-low": 1.0}
    okc = 0
    for k in d:
        cells = collections.Counter()
        for dur, ov in cand.get(k, []):
            c = dur // 2 if dur < 120 else 60 + bisect.bisect_right([120, 180, 300, 600], dur) - 1
            cells[(c, bisect.bisect_right([0, 1, 2, 4, 8, 16], ov / step[k[2]]) - 1)] += 1
        want = collections.Counter()
        if cj[k]:
            for e in cj[k].split(";"):
                c, ob, cnt, _ = e.split(":"); want[(int(c), int(ob))] += int(cnt)
        okc += cells == want
    print(f"candidate excursion rows rebin to the candidate joint cells: {okc} of {len(d)}")
    bad += okc != len(d)
    print("ALL IDENTICAL" if not bad else f"{bad} COMPARISONS FAILED")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
