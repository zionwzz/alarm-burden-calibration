"""The linkage-convention sensitivity scanner on a synthetic admission.

One SpO2-low admission (limit 90, one step = 1 point) holds every configuration that makes
linkage difficult, so each alternative convention changes something that can be counted by hand:

  A  t=0..20 and t=28..36   two excursions 8 s apart; one alarm run t=10..34 spans both
  B  t=100..110             alarm t=108..124 persists 14 s after the last crossing sample
  C  t=200..206             alarm t=206..212 shares only its first sample with the excursion
  D  t=300..400             alarm t=350..360 begins 50 s after the excursion starts
  E  (no excursion)         alarm t=500..504 with the signal within range
  F  t=600..604             alarm t=610..616 begins 6 s after the last crossing sample
  G  t=700,702,706,708      a non-crossing sample bridged by the 4-second gap; alarm t=704..708
  H  t=800..820             alarm t=806..820 with the rows at 812 and 814 silenced

Crossing samples are 88 (two steps beyond the limit) except the second excursion of A, at 89.5,
which no longer crosses a limit of 89.
"""
import csv, glob, os, shutil, subprocess, sys, tempfile, unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from tests import synth  # noqa: E402

DAY = "2019-11-19"; T0 = 36000


def build(root):
    tel = os.path.join(root, "telemetry-data")
    cross = {}
    for t in range(0, 22, 2): cross[t] = 88
    for t in range(28, 38, 2): cross[t] = 89.5
    for t in range(100, 112, 2): cross[t] = 88
    for t in range(200, 208, 2): cross[t] = 88
    for t in range(300, 402, 2): cross[t] = 88
    for t in range(600, 606, 2): cross[t] = 88
    for t in (700, 702, 706, 708): cross[t] = 88
    for t in range(800, 822, 2): cross[t] = 88
    alarm = {}
    for a, b in ((10, 34), (108, 124), (206, 212), (350, 360), (500, 504), (610, 616), (704, 708), (806, 820)):
        for t in range(a, b + 2, 2): alarm[t] = False
    alarm[812] = alarm[814] = True                                  # silenced rows
    M = []; A = []
    for t in range(-20, 900, 2):
        v = cross.get(t, 95)
        ts = synth.stamp(DAY, synth.hms(T0 + t))
        M.append(synth.mrow(ts, synth.SP, v))
        if t in alarm: A.append(synth.arow(ts, synth.SP, 90, 100, v, sil=alarm[t]))
    synth.write_admission(tel, "p0", "1", A, M)
    cohort = os.path.join(root, "cohort.csv")
    with open(cohort, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["aMRN", "aCSN", "tier"]); w.writerow(["p0", "1", "none"])
    work = os.path.join(root, "work"); os.makedirs(os.path.join(work, "design"), exist_ok=True)
    with open(os.path.join(work, "design", "SPLIT_ASSIGNMENT.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["aMRN", "split"]); w.writerow(["p0", "FIT"])
    return tel, cohort, work


def read_all(work, stem):
    out = []
    for fp in sorted(glob.glob(os.path.join(work, "sensitivity", stem + "_*.csv"))):
        with open(fp) as f:
            out.extend(csv.DictReader(f))
    return out


class LinkageSensitivity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="linksens_")
        tel, cohort, cls.work = build(cls.tmp)
        env = dict(os.environ, ALARM_WORK=cls.work, ALARM_TELEMETRY=tel, ALARM_COHORT=cohort, PYTHONPATH=REPO,
                   LS_SUB="1", LS_CHECK="1")
        p = subprocess.run([sys.executable, os.path.join(REPO, "scan", "scan_linkage_sensitivity.py"), "0", "1", "60"],
                           env=env, capture_output=True, text=True, cwd=REPO)
        assert p.returncode == 0 and p.stdout.startswith("DONE"), p.stdout + p.stderr
        cls.rows = {r["conv"]: r for r in read_all(cls.work, "ls_rows")}
        cls.cases = read_all(cls.work, "ls_cases")[0]
        cls.exc = read_all(cls.work, "ls_exc")
        cls.flags = read_all(cls.work, "ls_flags")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def val(self, conv, *keys):
        return tuple(float(self.rows[conv][k]) for k in keys)

    def linked_seconds(self, conv):
        return sum(float(e.split(":")[4]) for e in self.rows[conv]["base_joint"].split(";"))

    def test_default_convention(self):
        self.assertEqual(self.val("default", "n_exc", "exc_secs", "n_exc_linked", "n_runs", "ann_secs", "n_runs_unl", "unl_secs"),
                         (9, 22 + 10 + 12 + 8 + 102 + 6 + 10 + 12 + 6, 5, 9, 96, 4, 34))
        self.assertEqual(self.val("default", "alarm_samples", "alarm_reclass", "exc_changed"), (48, 0, 0))
        self.assertEqual(self.linked_seconds("default"), 96 - 34)
        self.assertEqual(self.val("default", "runs_status_changed", "runs_host_changed"), (0, 0))

    def test_linked_plus_unlinked_is_recorded(self):
        for conv, r in self.rows.items():
            self.assertAlmostEqual(self.linked_seconds(conv) + float(r["unl_secs"]), float(r["ann_secs"]), places=6, msg=conv)

    def test_onset_window(self):
        self.assertEqual(self.val("W10", "alarm_reclass", "exc_changed", "unl_secs"), (0, 0, 34))
        self.assertEqual(self.val("W10", "runs_status_changed", "runs_host_changed"), (0, 0))
        for conv in ("W60", "W120", "Winf"):                        # the late alarm of D now links
            self.assertEqual(self.val(conv, "alarm_reclass", "exc_changed", "unl_secs"), (6, 1, 22), conv)
            self.assertEqual(self.val(conv, "runs_status_changed", "runs_host_changed"), (1, 1), conv)

    def test_overlap_criteria(self):
        self.assertEqual(self.val("touch", "alarm_reclass", "exc_changed", "unl_secs"), (4, 1, 26))     # C links
        self.assertEqual(self.val("tol10", "alarm_reclass", "exc_changed", "unl_secs"), (8, 2, 18))     # C and F link
        self.assertEqual(self.val("first", "alarm_reclass", "exc_changed", "unl_secs"), (0, 0, 34))
        self.assertEqual(self.val("split", "alarm_reclass", "exc_changed", "unl_secs"), (0, 2, 34))     # A is shared
        shares = sorted(float(e.split(":")[4]) for e in self.rows["split"]["base_joint"].split(";"))
        self.assertIn(9.75, shares)                                   # 26 s x 6/16 to the second excursion of A
        for conv, want in (("touch", (1, 1)), ("tol10", (2, 2)), ("first", (0, 0)), ("split", (0, 1))):
            self.assertEqual(self.val(conv, "runs_status_changed", "runs_host_changed"), want, conv)

    def test_run_comparison_is_blank_when_the_runs_differ(self):
        for conv in ("g2", "g8", "g16", "g30", "silinc"):
            self.assertEqual((self.rows[conv]["runs_status_changed"], self.rows[conv]["runs_host_changed"]), ("", ""), conv)

    def test_merge_gap(self):
        self.assertEqual(self.val("g2", "n_exc", "exc_changed", "alarm_reclass"), (10, 1, 0))           # G splits
        self.assertEqual(self.val("g8", "n_exc", "n_runs", "ann_secs", "exc_changed", "alarm_reclass"), (7, 8, 100, 4, 0))
        self.assertEqual(self.val("g16", "n_exc", "n_runs", "exc_changed"), (7, 8, 4))
        self.assertEqual(self.val("g30", "n_exc", "n_runs", "exc_changed"), (7, 8, 4))

    def test_silencing_retained(self):
        self.assertEqual(self.val("silinc", "n_exc", "n_runs", "ann_secs", "exc_changed", "alarm_reclass"), (8, 8, 100, 2, 0))

    def test_candidate_replay(self):
        # the second excursion of A no longer crosses a limit of 89; the rest keep their durations
        self.assertEqual(self.val("default", "cand_n_exc", "cand_secs"), (8, 188 - 10))
        self.assertEqual(self.val("g8", "cand_n_exc"), (7,))          # H still merges, A has one piece left

    def test_difficult_configurations(self):
        c = {k: float(v) for k, v in self.cases.items() if k not in ("aMRN", "aCSN", "channel")}
        self.assertEqual((c["n_span2"], c["secs_span2"]), (1, 26))
        self.assertEqual((c["n_ext_pos"], c["n_ext_gt10"], c["secs_after_end"]), (2, 2, 28))
        self.assertEqual((c["n_unl"], c["secs_unl"]), (4, 34))
        self.assertEqual((c["n_unl_window"], c["n_unl_touch"], c["n_unl_none"]), (1, 1, 2))
        self.assertEqual((c["n_exc_bridged"], c["n_exc_multi"], c["n_lead_neg"]), (1, 0, 0))

    def test_monitored_time_and_alarm_states(self):
        c = {k: float(v) for k, v in self.cases.items() if k not in ("aMRN", "aCSN", "channel")}
        # 460 samples on the 2-second grid, a limit in force at every one, two of them silenced
        self.assertEqual((c["meas_n"], c["meas_span"], c["limit_n"], c["elig_n"]), (460, 920, 460, 458))
        got = {(r["abnormalFlags"], r["inactivationState"], r["sil"]): int(r["n_rows"]) for r in self.flags}
        self.assertEqual(got, {("L,PN,SP", "enabled", "None"): 48, ("L,PN,SP", "enabled", "True"): 2})

    def test_excursion_rows(self):
        base = [r for r in self.exc if r["off"] == "0"]; cand = [r for r in self.exc if r["off"] == "1"]
        self.assertEqual((len(base), len(cand)), (9, 8))
        self.assertEqual(sorted(float(r["over"]) for r in base)[0], 0.5)
        self.assertEqual({float(r["over"]) for r in cand}, {1.0})
        self.assertEqual(sum(int(r["S_s"]) for r in base), 62)


# ------------------------------------------------- the default convention against the primary scanners
def build_random(root, n_adm=32, seed=20261204):
    """Admissions with random-walk signals around their limits, alarm rows that start late, end
    late, span neighbouring excursions or stand alone, silenced and inactivated rows, and a limit
    change, on all four channels. Every fourth one is scanned by the primary scanners."""
    import random
    rng = random.Random(seed)
    tel = os.path.join(root, "telemetry-data")
    spec = [(synth.RR, "low", 8, 35, 12.0, 1.2), (synth.SP, "low", 90, 100, 93.0, 1.0),
            (synth.HRH, "high", 50, 120, 112.0, 4.0), (synth.HRL, "low", 50, 120, 58.0, 4.0)]
    adms = []
    for j in range(n_adm):
        A = []; M = []
        hr = None
        for ch, dirn, lo, hi, centre, sd in spec:
            n = 900
            if ch[1] == "ecg-heartRate#1" and hr is not None:
                x = hr                                               # the two heart-rate alarms read one signal
            else:
                x = []; v = centre
                for _ in range(n):
                    v += rng.gauss(0, sd) + 0.02 * (centre - v)
                    x.append(round(v, 1) if rng.random() < 0.2 else float(round(v)))
                if ch[1] == "ecg-heartRate#1": hr = x
                for k in range(n):
                    if rng.random() < 0.01: continue                 # a dropped sample
                    M.append(synth.mrow(synth.stamp(DAY, synth.hms(T0 + 2 * k)), ch, x[k]))
            lim = hi if dirn == "high" else lo
            change_at = rng.randrange(200, 700) if rng.random() < 0.4 else None
            new_lim = lim + rng.choice([-1, 1]) * (5 if "heartRate" in ch[0] else 1)
            k = 0
            while k < n:
                cur = new_lim if (change_at is not None and k >= change_at) else lim
                beyond = (x[k] >= cur) if dirn == "high" else (x[k] <= cur)
                start = None
                if beyond and rng.random() < 0.25: start = k + rng.randrange(0, 6)       # an alarm on an excursion
                elif not beyond and rng.random() < 0.004: start = k                      # an alarm on nothing
                if start is None: k += 1; continue
                length = rng.choice([1, 2, 3, 5, 8, 15, 40])
                for q in range(start, min(start + length, n)):
                    cur = new_lim if (change_at is not None and q >= change_at) else lim
                    lo_q, hi_q = (lo, cur) if dirn == "high" else (cur, hi)
                    r = rng.random()
                    A.append(synth.arow(synth.stamp(DAY, synth.hms(T0 + 2 * q)), ch, lo_q, hi_q, x[q],
                                        sil=(r < 0.05), state=("disabled" if 0.05 <= r < 0.08 else "enabled")))
                k = start + length + rng.randrange(0, 4)
        synth.write_admission(tel, f"r{j:02d}", str(100 + j), A, M)
        adms.append((f"r{j:02d}", str(100 + j)))
    cohort = os.path.join(root, "cohort.csv")
    with open(cohort, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["aMRN", "aCSN", "tier"]); w.writerows([(m, c, "none") for m, c in adms])
    work = os.path.join(root, "work")
    for sub in ("design", "policy", "cache", "sensitivity"): os.makedirs(os.path.join(work, sub), exist_ok=True)
    with open(os.path.join(work, "design", "SPLIT_ASSIGNMENT.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["aMRN", "split"]); w.writerows([(m, "FIT") for m, _ in adms])
    return tel, cohort, work


class DefaultConventionIsThePrimaryScan(unittest.TestCase):
    """At the default convention the sensitivity scanner must return, excursion for excursion and
    cell for cell, what `scan_linkage.py` and `scan_counterfactual_joint.py` return."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="linksens_rand_")
        tel, cohort, cls.work = build_random(cls.tmp)
        env = dict(os.environ, ALARM_WORK=cls.work, ALARM_TELEMETRY=tel, ALARM_COHORT=cohort, PYTHONPATH=REPO, LS_CHECK="1")
        for k in ("LS_SUB", "PD3_SPLIT", "PD3_SUB", "PD3_PHASE", "ALARM_TRIAL"): env.pop(k, None)
        for script in ("scan_linkage.py", "scan_counterfactual_joint.py", "scan_linkage_sensitivity.py"):
            p = subprocess.run([sys.executable, os.path.join(REPO, "scan", script), "0", "1", "120"],
                               env=env, capture_output=True, text=True, cwd=REPO)
            assert p.returncode == 0 and p.stdout.startswith("DONE"), script + p.stdout + p.stderr

        def read(pattern):
            out = []
            for fp in sorted(glob.glob(os.path.join(cls.work, pattern))):
                with open(fp) as f: out.extend(csv.DictReader(f))
            return out
        cls.lk = read("policy/lk_rows_*.csv"); cls.tot = read("policy/lk_tot_*.csv"); cls.pd3 = read("policy/pd3_rows_[0-9].csv")
        cls.rows = read_all(cls.work, "ls_rows"); cls.exc = read_all(cls.work, "ls_exc")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_the_sample_is_not_trivial(self):
        self.assertEqual(len({(r["aMRN"], r["aCSN"]) for r in self.tot}), 8)
        self.assertGreater(len(self.lk), 300)
        self.assertGreater(sum(int(r["A"]) for r in self.lk), 60)
        self.assertEqual({r["channel"] for r in self.tot}, {c[0].split("#")[0] for c in (synth.RR, synth.SP, synth.HRH, synth.HRL)})

    def test_excursion_rows_match_the_linkage_scan(self):
        mine = [(r["aMRN"], r["aCSN"], r["channel"], r["D_s"], r["S_s"], r["K"]) for r in self.exc if r["off"] == "0"]
        ref = [(r["aMRN"], r["aCSN"], r["channel"], r["D_s"], (r["S_s"] if r["A"] == "1" else "0"), r["K"]) for r in self.lk]
        self.assertEqual(mine, ref)

    def test_totals_match_at_both_merge_gaps(self):
        key = lambda r: (r["aMRN"], r["aCSN"], r["channel"])
        ref = {key(r): r for r in self.tot}
        d = {key(r): r for r in self.rows if r["conv"] == "default"}; g = {key(r): r for r in self.rows if r["conv"] == "g30"}
        self.assertEqual(set(d), set(ref))
        for k, r in ref.items():
            self.assertEqual((int(d[k]["exc_secs"]), int(d[k]["ann_secs"]), int(d[k]["unl_secs"]), int(d[k]["n_exc"]), int(d[k]["n_runs"])),
                             tuple(int(r[c]) for c in ("exc4", "ann4", "unl4", "nexc4", "nann4")), k)
            self.assertEqual((int(g[k]["exc_secs"]), int(g[k]["ann_secs"]), int(g[k]["unl_secs"])),
                             tuple(int(r[c]) for c in ("exc30", "ann30", "unl30")), k)

    def test_joint_cells_match_the_joint_replay(self):
        key = lambda r: (r["aMRN"], r["aCSN"], r["channel"])
        ref = {(key(r), r["offset_step"]): r["joint"] for r in self.pd3}
        n = 0
        for r in self.rows:
            if r["conv"] != "default": continue
            base = ";".join(":".join(e.split(":")[:4]) for e in r["base_joint"].split(";")) if r["base_joint"] else None
            self.assertEqual(base, ref.get((key(r), "0")), key(r))
            self.assertEqual(r["cand_joint"] or None, ref.get((key(r), "1")), key(r))
            n += 1
        self.assertGreater(n, 20)

    def test_overshoot_rows_rebin_to_the_joint_cells(self):
        import bisect, collections
        step = {"ecg-numLimit-heartRate-high": 5.0, "ecg-numLimit-heartRate-low": 5.0,
                "spO2-numLimit-satO2-low": 1.0, "ecgResp-numLimit-respRate-low": 1.0}
        cells = collections.Counter()
        for r in self.exc:
            d = int(r["D_s"]); c = d // 2 if d < 120 else 60 + bisect.bisect_right([120, 180, 300, 600], d) - 1
            ob = bisect.bisect_right([0, 1, 2, 4, 8, 16], float(r["over"]) / step[r["channel"]]) - 1
            cells[(r["aMRN"], r["aCSN"], r["channel"], r["off"], c, ob)] += 1
        ref = collections.Counter()
        for r in self.pd3:
            if r["offset_step"] not in ("0", "1"): continue
            for e in r["joint"].split(";"):
                c, ob, cnt, _ = e.split(":"); ref[(r["aMRN"], r["aCSN"], r["channel"], r["offset_step"], int(c), int(ob))] += int(cnt)
        self.assertEqual(cells, ref)


if __name__ == "__main__":
    unittest.main()
