"""The alarm-record spacing scan on synthetic admissions.

The alarm log is nominally sampled every two seconds, but records can be one second apart and a
time stamp can carry more than one record. One SpO2-low admission holds each case, so every count
can be made by hand:

  t=10,12,14,16           four records two seconds apart                 8 s of alarm-active time
  t=100,101,102,103,104   five records one second apart                  6 s
  t=200,200,202,202,204   five records on three time stamps              6 s
  t=300,303,307           gaps of three and of four seconds              9 s
  t=400 (silenced), t=402 (inactivated)   removed, and they form no run

The scan must also form exactly the alarm runs that the linkage scan forms, on this admission and
on random ones; `analysis/revision_descriptives.py` refuses to run when it does not.
"""
import csv, glob, json, os, shutil, subprocess, sys, tempfile, unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from tests import synth  # noqa: E402
from tests.test_linkage_sensitivity import build_random  # noqa: E402

DAY = "2019-11-19"; T0 = 36000
KEPT = [10, 12, 14, 16, 100, 101, 102, 103, 104, 200, 200, 202, 202, 204, 300, 303, 307]


def build(root):
    tel = os.path.join(root, "telemetry-data")
    M = [synth.mrow(synth.stamp(DAY, synth.hms(T0 + t)), synth.SP, 88 if 10 <= t <= 16 else 95) for t in range(-20, 500, 2)]
    A = [synth.arow(synth.stamp(DAY, synth.hms(T0 + t)), synth.SP, 90, 100, 88) for t in KEPT]
    A.append(synth.arow(synth.stamp(DAY, synth.hms(T0 + 400)), synth.SP, 90, 100, 95, sil=True))
    A.append(synth.arow(synth.stamp(DAY, synth.hms(T0 + 402)), synth.SP, 90, 100, 95, state="disabled"))
    synth.write_admission(tel, "p0", "1", A, M)
    cohort = os.path.join(root, "cohort.csv")
    with open(cohort, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["aMRN", "aCSN", "tier"]); w.writerow(["p0", "1", "none"])
    work = os.path.join(root, "work"); os.makedirs(os.path.join(work, "design"), exist_ok=True)
    with open(os.path.join(work, "design", "SPLIT_ASSIGNMENT.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["aMRN", "split"]); w.writerow(["p0", "FIT"])
    return tel, cohort, work


def run(script, env, *args):
    p = subprocess.run([sys.executable, os.path.join(REPO, script), *args], env=env, capture_output=True, text=True, cwd=REPO)
    return p


def read_all(work, stem):
    out = []
    for fp in sorted(glob.glob(os.path.join(work, "sensitivity", stem + "_[0-9]*.csv"))):
        with open(fp) as f:
            out.extend(csv.DictReader(f))
    return out


class HandCounted(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="spacing_")
        tel, cohort, cls.work = build(cls.tmp)
        cls.env = dict(os.environ, ALARM_WORK=cls.work, ALARM_TELEMETRY=tel, ALARM_COHORT=cohort, PYTHONPATH=REPO, LS_SUB="1")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_1_the_scan_needs_the_linkage_rows(self):
        p = run("scan/scan_alarm_spacing.py", self.env, "0", "1", "60")
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("scan_linkage_sensitivity.py first", p.stderr)

    def test_2_counts(self):
        p = run("scan/scan_linkage_sensitivity.py", self.env, "0", "1", "60")
        self.assertTrue(p.returncode == 0 and p.stdout.startswith("DONE"), p.stdout + p.stderr)
        p = run("scan/scan_alarm_spacing.py", self.env, "0", "1", "60")
        self.assertTrue(p.returncode == 0 and p.stdout.startswith("DONE"), p.stdout + p.stderr)
        rows = read_all(self.work, "as_rows")
        self.assertEqual(len(rows), 1)
        r = {k: int(v) for k, v in rows[0].items() if k not in ("aMRN", "aCSN", "channel")}
        self.assertEqual(r, {"records": 17, "times": 15, "times_multi": 2, "gap1": 4, "gap2": 5, "gap3": 1, "gap4": 1,
                             "n_runs": 4, "run_secs": 8 + 6 + 6 + 9, "paused": 2})
        # the linkage scan forms the same runs from the same records
        case = read_all(self.work, "ls_cases")[0]
        self.assertEqual((int(case["n_runs"]), int(float(case["run_secs"]))), (4, 29))
        # counting each record as two seconds would give 34 seconds, not 29
        self.assertNotEqual(2 * r["records"], r["run_secs"])

    def test_3_a_second_pass_appends_nothing(self):
        p = run("scan/scan_alarm_spacing.py", self.env, "0", "1", "60")
        self.assertTrue(p.returncode == 0 and p.stdout.startswith("DONE"), p.stdout + p.stderr)
        self.assertEqual(len(read_all(self.work, "as_rows")), 1)


class AgainstTheLinkageScan(unittest.TestCase):
    """On random admissions the two scans must agree row by row, and the descriptives must say so."""

    @classmethod
    def setUpClass(cls):
        import numpy as np
        cls.tmp = tempfile.mkdtemp(prefix="spacing_rand_")
        tel, cohort, cls.work = build_random(cls.tmp, n_adm=48, seed=7)
        cls.env = dict(os.environ, ALARM_WORK=cls.work, ALARM_TELEMETRY=tel, ALARM_COHORT=cohort, PYTHONPATH=REPO)
        for k in ("LS_SUB", "ALARM_ORIG_WORK"): cls.env.pop(k, None)
        for script in ("scan/scan_linkage_sensitivity.py", "scan/scan_alarm_spacing.py"):
            p = run(script, cls.env, "0", "1", "300")
            assert p.returncode == 0 and p.stdout.startswith("DONE"), script + p.stdout + p.stderr
        cls.map = os.path.join(cls.work, "design", "FEATURE_MAP_TUNE.json")
        rng = np.random.default_rng(3)
        with open(cls.map, "w") as f:
            json.dump({c: (rng.random((64, 6)) < 0.8).tolist() for c in
                       ("ecgResp-numLimit-respRate-low", "spO2-numLimit-satO2-low", "ecg-numLimit-heartRate-high", "ecg-numLimit-heartRate-low")}, f)
        cls.env["ALARM_FEATURE_MAP"] = cls.map

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_1_rows_agree(self):
        key = lambda r: (r["aMRN"], r["aCSN"], r["channel"])
        sp = {key(r): r for r in read_all(self.work, "as_rows")}
        cs = {key(r): r for r in read_all(self.work, "ls_cases")}
        self.assertEqual(set(sp), set(cs))
        self.assertGreater(len(sp), 30)
        for k, r in sp.items():
            self.assertEqual((int(r["n_runs"]), int(r["run_secs"])), (int(cs[k]["n_runs"]), int(float(cs[k]["run_secs"]))), k)
            self.assertEqual(int(r["times"]) - int(r["n_runs"]) if int(r["times"]) else 0,
                             sum(int(r[f"gap{g}"]) for g in (1, 2, 3, 4)), k)       # every within-run gap is counted once

    def test_2_descriptives_report_the_spacing(self):
        p = run("analysis/revision_descriptives.py", self.env)
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        with open(os.path.join(self.work, "revision", "REVISION_DESCRIPTIVES.json")) as f:
            out = json.load(f)
        text = json.dumps(out)
        for token in ("aMRN", "aCSN", "r00", "r04"):
            self.assertNotIn(token, text)
        rows = read_all(self.work, "as_rows")
        for ch, block in out["channels"].items():
            z = block["alarm_record_spacing"]
            mine = [r for r in rows if r["channel"] == ch]
            self.assertEqual(z["records"], sum(int(r["records"]) for r in mine), ch)
            self.assertEqual(z["alarm_seconds"], sum(int(r["run_secs"]) for r in mine), ch)
            self.assertAlmostEqual(sum(z["share_of_them_by_gap_seconds"].values()), 1.0, places=3, msg=ch)
            # the random release is on the two-second grid: no shared time stamp and no one-second gap
            self.assertEqual(z["share_of_time_stamps_with_more_than_one_record"], 0.0, ch)
            self.assertEqual(z["share_of_them_by_gap_seconds"]["1"], 0.0, ch)

    def test_3_descriptives_refuse_an_incomplete_spacing_scan(self):
        fp = sorted(glob.glob(os.path.join(self.work, "sensitivity", "as_rows_[0-9]*.csv")))[0]
        with open(fp) as f:
            keep = f.read()
        try:
            lines = keep.splitlines(keepends=True)
            with open(fp, "w") as f:
                f.writelines(lines[:-1])                                # one admission-channel pair missing
            p = run("analysis/revision_descriptives.py", self.env)
            self.assertNotEqual(p.returncode, 0)
            self.assertIn("scan_alarm_spacing.py", p.stderr)
        finally:
            with open(fp, "w") as f:
                f.write(keep)


class ThroughTheRunner(unittest.TestCase):
    """tools/run_scans.py runs the two revision scans, the spacing scan only once the linkage scan is complete."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="spacing_runner_")
        cls.tel, cls.cohort, seed_work = build_random(cls.tmp, n_adm=24, seed=11)
        cls.design = os.path.join(seed_work, "design")
        with open(os.path.join(cls.design, "DESIGN.json"), "w") as f:
            json.dump({}, f)
        cls.work = os.path.join(cls.tmp, "runner_work")
        cls.env = dict(os.environ, PYTHONPATH=REPO)
        for k in ("LS_SUB", "ALARM_WORK", "ALARM_ORIG_WORK"): cls.env.pop(k, None)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def runner(self, *extra):
        return run("tools/run_scans.py", self.env, "--work", self.work, "--telemetry", self.tel, "--cohort", self.cohort,
                   "--design-dir", self.design, "--stripes", "2", "--only", "ls,as", *extra)

    def test_1_the_plan_lists_both_scans(self):
        p = self.runner()
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        self.assertIn("scan_linkage_sensitivity.py", p.stdout)
        self.assertIn("scan_alarm_spacing.py", p.stdout)
        self.assertFalse(os.path.exists(self.work))                      # a plan writes nothing

    def test_2_both_complete_in_one_invocation(self):
        p = self.runner("--execute", "--budget", "120")
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        self.assertIn("ALL COMPLETE", p.stdout)
        self.assertNotIn("FAILED", p.stdout)
        key = lambda r: (r["aMRN"], r["aCSN"], r["channel"])
        sp = {key(r): r for r in read_all(self.work, "as_rows")}
        cs = {key(r): r for r in read_all(self.work, "ls_cases")}
        self.assertEqual(set(sp), set(cs))
        self.assertGreater(len(sp), 10)
        for k, r in sp.items():
            self.assertEqual((int(r["n_runs"]), int(r["run_secs"])), (int(cs[k]["n_runs"]), int(float(cs[k]["run_secs"]))), k)
        self.assertEqual(self.runner("--status").returncode, 0)


if __name__ == "__main__":
    unittest.main()
