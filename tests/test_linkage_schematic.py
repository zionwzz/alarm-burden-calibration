"""The worked examples of Supplementary Figure S9 against the scanner that the analysis uses.

The figure script restates the default linkage convention in a few lines so that the panels are
computed and not drawn by hand. This test writes the figure's eight synthetic episodes into one
synthetic SpO2-low admission (limit 90; crossing samples at 88), runs
scan/scan_linkage_sensitivity.py on it, and checks that the scanner constructs the same excursions,
attributes the same linked reward to each, and leaves the same alarm time unlinked as the panels
print. A change to the linkage rule that the figure does not follow fails here.
"""
import csv, glob, os, shutil, subprocess, sys, tempfile, unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "figures"))
os.environ.setdefault("MPLBACKEND", "Agg")
from tests import synth  # noqa: E402

try:
    import figS9_linkage_cases as fig  # noqa: E402
except Exception as err:                       # matplotlib is needed to import the figure script
    fig = None
    IMPORT_ERROR = err

DAY = "2019-11-19"; T0 = 36000; SPACING = 400     # seconds between episodes: no episode can touch the next


def build(root):
    tel = os.path.join(root, "telemetry-data")
    cross = set(); alarm = {}
    for i, (_, _, c, a, p) in enumerate(fig.EPISODES):
        off = i * SPACING
        cross.update(off + t for t in c)
        for t in a: alarm[off + t] = False
        for t in p: alarm[off + t] = True
    M = []; A = []
    for t in range(-40, len(fig.EPISODES) * SPACING, 2):
        v = 88 if t in cross else 95
        ts = synth.stamp(DAY, synth.hms(T0 + t))
        M.append(synth.mrow(ts, synth.SP, v))
        if t in alarm:
            A.append(synth.arow(ts, synth.SP, 90, 100, v, sil=alarm[t],
                                state="audio-paused" if alarm[t] else "enabled"))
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


@unittest.skipIf(fig is None, "the figure script could not be imported (matplotlib missing)")
class LinkageSchematic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="linkschem_")
        tel, cohort, cls.work = build(cls.tmp)
        env = dict(os.environ, ALARM_WORK=cls.work, ALARM_TELEMETRY=tel, ALARM_COHORT=cohort, PYTHONPATH=REPO,
                   LS_SUB="1", LS_CHECK="1")
        p = subprocess.run([sys.executable, os.path.join(REPO, "scan", "scan_linkage_sensitivity.py"), "0", "1", "60"],
                           env=env, capture_output=True, text=True, cwd=REPO)
        assert p.returncode == 0 and p.stdout.startswith("DONE"), p.stdout + p.stderr
        cls.rows = {r["conv"]: r for r in read_all(cls.work, "ls_rows")}
        cls.exc = [r for r in read_all(cls.work, "ls_exc") if r["off"] == "0"]
        # what the panels print
        cls.panel_exc = []; cls.panel_unlinked = []; cls.panel_runs = 0
        for _, _, c, a, p_ in fig.EPISODES:
            exc, ann, host, reward = fig.default_linkage(c, a, p_)
            cls.panel_exc += [(e - s + 2, y) for (s, e), y in zip(exc, reward)]
            cls.panel_unlinked += [b - a_ + 2 for (a_, b), h in zip(ann, host) if h < 0]
            cls.panel_runs += len(ann)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_excursions_and_rewards_are_those_of_the_scanner(self):
        scanned = sorted((int(r["D_s"]), int(r["S_s"])) for r in self.exc)
        self.assertEqual(scanned, sorted(self.panel_exc))

    def test_unlinked_alarm_time_is_that_of_the_scanner(self):
        d = self.rows["default"]
        self.assertEqual(int(d["n_runs"]), self.panel_runs)
        self.assertEqual(int(d["n_runs_unl"]), len(self.panel_unlinked))
        self.assertEqual(float(d["unl_secs"]), float(sum(self.panel_unlinked)))

    def test_the_panels_hold_the_configurations_they_name(self):
        by = {k: fig.default_linkage(c, a, p) for k, _, c, a, p in fig.EPISODES}
        self.assertEqual(by["A"][3], [30]); self.assertEqual(by["B"][3], [0])
        self.assertEqual(by["C"][3], [0, 52]); self.assertEqual(by["C"][2], [1])        # greatest overlap
        self.assertEqual(len(by["D"][0]), 1)                                              # bridged into one
        self.assertEqual(by["E"][2], [-1]); self.assertEqual(by["F"][2], [-1]); self.assertEqual(by["G"][2], [-1])
        self.assertEqual(by["H"][3], [18, 24])                                            # the pause splits both streams

    def test_alternative_conventions_move_only_the_cases_they_should(self):
        # proportional split divides panel C's run 12:28 between its two excursions
        split = self.rows["split"]["base_joint"]
        self.assertIn("15.600", split); self.assertIn("36.400", split)
        # a 60-second window links panel E's late alarm; single-sample contact links panel F's
        self.assertEqual(int(self.rows["W60"]["n_runs_unl"]), len(self.panel_unlinked) - 1)
        self.assertEqual(int(self.rows["touch"]["n_runs_unl"]), len(self.panel_unlinked) - 1)


if __name__ == "__main__":
    unittest.main()
