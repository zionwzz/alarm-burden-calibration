#!/usr/bin/env python3
"""How the alarm records of the four channels are spaced in time (analysis subsample).

The alarm log is nominally sampled every two seconds, but its records are not all two seconds
apart: successive records of one alarm type can be one second apart, and one time stamp can carry
more than one record. Alarm-active time is therefore never obtained by counting records. This
scan counts how often each happens, so that the paper can say so.

For every admission and channel that `scan_linkage_sensitivity.py` analysed (the pairs in its
ls_cases rows), the alarm file is read again and, among the records that are enabled and not
audio-paused -- the records the analysis keeps -- the scan counts

  records       the records
  times         their distinct time stamps (whole seconds, as everywhere in the analysis)
  times_multi   the time stamps that carry more than one record
  gap1..gap4    successive distinct time stamps 1, 2, 3 and 4 seconds apart (every such pair lies
                inside one alarm run, because a run is broken only by a gap of more than 4 seconds)
  n_runs        the alarm runs, formed as the analysis forms them
  run_secs      their alarm-active seconds: last minus first time stamp plus the nominal 2 seconds
  paused        the audio-paused or inactivated records, which the analysis removes

One row per admission and channel under <work>/sensitivity/as_rows_<stripe>.csv. `n_runs` and
`run_secs` must equal the `n_runs` and `run_secs` of the ls_cases row; `analysis/
revision_descriptives.py` checks that they do, row by row.

Usage: scan_alarm_spacing.py <stripe> <n_stripes> <seconds_budget>
"""
from alarmreplay.paths import WORK as R, TELEMETRY as TD, COHORT as SAMP
from alarmreplay.scan_common import parse_time, runs_from, ReadLog, Resumable
import csv, glob, gzip, os, sys, time, collections

stripe, nstr, budget = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
SPLIT = "FIT"; SUB = int(os.environ.get("LS_SUB", "4"))                   # as in scan_linkage_sensitivity.py
GAP = 4
CH = ("ecg-numLimit-heartRate-high", "ecg-numLimit-heartRate-low", "spO2-numLimit-satO2-low", "ecgResp-numLimit-respRate-low")
os.makedirs(f"{R}/sensitivity", exist_ok=True); os.makedirs(f"{R}/cache", exist_ok=True)
ST = f"{R}/cache/as_state_{stripe}.json"
OUT = f"{R}/sensitivity/as_rows_{stripe}.csv"
RL = ReadLog(ST.replace("_state_", "_readlog_").replace(".json", ".csv"))

pairs = collections.defaultdict(set)                                    # (aMRN, aCSN) -> channels analysed
for fp in sorted(glob.glob(f"{R}/sensitivity/ls_cases_[0-9]*.csv")):
    with open(fp) as f:
        for r in csv.DictReader(f):
            pairs[(r["aMRN"], r["aCSN"])].add(r["channel"])
if not pairs:
    sys.exit(f"no ls_cases rows under {R}/sensitivity: run scan_linkage_sensitivity.py first")

splitmap = {r["aMRN"]: r["split"] for r in csv.DictReader(open(f"{R}/design/SPLIT_ASSIGNMENT.csv"))}
adms = [(r["aMRN"], r["aCSN"]) for r in csv.DictReader(open(SAMP)) if splitmap.get(r["aMRN"]) == SPLIT]
adms = [a for i, a in enumerate(adms) if i % SUB == 0]
adms = [a for i, a in enumerate(adms) if i % nstr == stripe]
RS = Resumable(ST, OUT); st = RS.state
t0 = time.time(); i = st["i"]
w = csv.writer(RS.files[OUT])
if RS.is_new(OUT):
    w.writerow(["aMRN", "aCSN", "channel", "records", "times", "times_multi", "gap1", "gap2", "gap3", "gap4",
                "n_runs", "run_secs", "paused"])


def spacing(ts):
    """Counts for one channel of one admission from the time stamps `ts` of its kept records."""
    c = collections.Counter(ts)
    u = sorted(c)
    gaps = collections.Counter(b - a for a, b in zip(u, u[1:]) if b - a <= GAP)
    runs = runs_from(u, GAP)
    return [len(ts), len(u), sum(1 for k in c.values() if k > 1), gaps[1], gaps[2], gaps[3], gaps[4],
            len(runs), sum(e - s + 2 for s, e in runs)]


if __name__ == "__main__":
    while i < len(adms) and time.time() - t0 < budget:
        m, a = adms[i]; i += 1
        want = pairs.get((m, a))
        if not want:
            continue
        ap = f"{TD}/{m}/{a}/ALARMp{m}e{a}.csv.gz"
        if not os.path.exists(ap): RL.note(m, a, "missing_file"); continue
        rec = collections.defaultdict(list); paused = collections.Counter()
        try:
            with gzip.open(ap, "rt") as f:
                r0 = csv.reader(f); next(r0, None)
                for row in r0:
                    if len(row) < 8: continue
                    base = row[1].split("#")[0]
                    if base not in want: continue
                    if row[4] == "True" or row[3] != "enabled": paused[base] += 1
                    else: rec[base].append(parse_time(row[0]))
        except Exception as ex: RL.note(m, a, "alarm_read_error:" + type(ex).__name__); continue
        for base in CH:
            if base in want:
                w.writerow([m, a, base] + (spacing(rec[base]) if rec[base] else [0] * 9) + [paused[base]])
        if i % 20 == 0: RS.save(i)
    RS.save(i)
    RS.close(); RL.close()
    print(f"{'DONE' if i >= len(adms) else 'PARTIAL'} {SPLIT} stripe={stripe}/{nstr} {i}/{len(adms)} elapsed={time.time() - t0:.0f}s")
