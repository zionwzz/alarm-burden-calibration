"""The revision's analysis scripts against the estimator module they vectorise.

`analysis/linkage_sensitivity.py` evaluates the linked-reward estimator on all bootstrap replicates
at once. These tests pin that evaluation to `alarmreplay.linked_reward`, written out the way
`analysis/link_analysis.py` writes it, on random joint cells with empty cells, cells outside the
map and empty pooled tails; and they run the script end to end on a synthetic release.
"""
import csv, glob, json, os, shutil, subprocess, sys, tempfile, unittest

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from alarmreplay.linked_reward import CellMap, reward_rates, replayed_burden, burden_contrast  # noqa: E402
from analysis.linkage_sensitivity import estimates, bootstrap_weights, NB, NC, NO  # noqa: E402
from tests.test_linkage_sensitivity import build_random  # noqa: E402

CMAP = CellMap(width=2.0, n_exact=60, tail_edges=(120.0, 180.0, 300.0, 600.0), tail_midpoints=(150.0, 240.0, 450.0, 900.0))


def reference(n2, d2, s2, jn, js, okmap):
    """The three one-step contrasts as `functionals_z` and `functionals` of link_analysis.py compute them."""
    s1 = s2.sum(1); n1 = n2.sum(1); d1 = d2.sum(1)
    psi1 = reward_rates(s1, n1); h1 = reward_rates(s1, d1)
    ok = okmap & (n2 > 0)
    a2 = reward_rates(s2, np.where(ok, n2, 0.0), fallback=psi1)
    h2 = reward_rates(s2, np.where(ok, d2, 0.0), fallback=h1)
    out = []
    for JN, JS in ((n2, d2), (jn, js)):
        rep = replayed_burden(CMAP, JN.sum(1), JS[NB:])
        lin = float((JN[:NB] * a2[:NB]).sum() + (JS[NB:] * h2[NB:]).sum())
        lin1 = float((JN[:NB] * psi1[:NB, None]).sum() + (JS[NB:] * h1[NB:, None]).sum())
        out.append((rep, lin, lin1))
    return (burden_contrast(out[1][0], out[0][0]), burden_contrast(out[1][2], out[0][2]), burden_contrast(out[1][1], out[0][1]))


def random_patients(rng, n=37):
    """Patient-level joint cells with the structure of real ones: durations are the cell's own value in
    the exact cells, anything in the pooled tails; many cells empty."""
    n2 = rng.poisson(0.4, (n, NC, NO)).astype(float) * (rng.random((n, NC, NO)) < 0.5)
    dur = np.array([2.0 * k for k in range(NB)] + [150.0, 230.0, 410.0, 1500.0])
    d2 = n2 * dur[None, :, None] * np.where(np.arange(NC)[None, :, None] >= NB, rng.uniform(0.85, 1.3, (n, NC, NO)), 1.0)
    d2[:, 0, :] = 0.0; n2[:, 0, :] = 0.0                                # no excursion has duration zero
    s2 = d2 * rng.uniform(0, 1.2, (n, NC, NO)) * (rng.random((n, NC, NO)) < 0.6)
    jn = rng.poisson(0.3, (n, NC, NO)).astype(float); jn[:, 0, :] = 0.0
    js = jn * dur[None, :, None] * np.where(np.arange(NC)[None, :, None] >= NB, rng.uniform(0.85, 1.3, (n, NC, NO)), 1.0)
    return n2, d2, s2, jn, js


class VectorisedEstimator(unittest.TestCase):
    def test_point_estimates_equal_the_module(self):
        rng = np.random.default_rng(5)
        for trial in range(20):
            n2, d2, s2, jn, js = random_patients(rng)
            okmap = rng.random((NC, NO)) < 0.7
            got = estimates(n2.sum(0), d2.sum(0), s2.sum(0), jn.sum(0), js.sum(0), okmap)
            want = reference(n2.sum(0), d2.sum(0), s2.sum(0), jn.sum(0), js.sum(0), okmap)
            for k, w in zip(("replay", "duration", "feature"), want):
                self.assertAlmostEqual(float(got[k]), w, places=9, msg=(trial, k))

    def test_every_replicate_equals_the_module_on_the_resampled_patients(self):
        rng = np.random.default_rng(6)
        n2, d2, s2, jn, js = random_patients(rng, n=23)
        okmap = rng.random((NC, NO)) < 0.7
        B = 30
        r1 = np.random.default_rng(99); W = bootstrap_weights(r1, 23, B)
        flat = lambda x: x.reshape(23, -1)
        bs = [(W @ flat(x)).reshape(B, NC, NO) for x in (n2, d2, s2, jn, js)]
        got = estimates(*bs, okmap)
        r2 = np.random.default_rng(99)
        for b in range(B):
            idx = r2.integers(0, 23, 23)                               # the draw `cluster_bootstrap` makes
            want = reference(n2[idx].sum(0), d2[idx].sum(0), s2[idx].sum(0), jn[idx].sum(0), js[idx].sum(0), okmap)
            for k, w in zip(("replay", "duration", "feature"), want):
                self.assertAlmostEqual(float(got[k][b]), w, places=8, msg=(b, k))

    def test_duration_only_baseline_is_the_observed_linked_seconds(self):
        rng = np.random.default_rng(7)
        n2, d2, s2, jn, js = random_patients(rng)
        got = estimates(n2.sum(0), d2.sum(0), s2.sum(0), jn.sum(0), js.sum(0), np.ones((NC, NO), bool))
        self.assertAlmostEqual(float(got["dur0"]), float(s2.sum()), places=6)
        self.assertAlmostEqual(float(got["feat0"]), float(s2.sum()), places=6)   # full map: every cell keeps its own reward


class EndToEnd(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="revan_")
        tel, cohort, cls.work = build_random(cls.tmp, n_adm=96, seed=11)
        cls.env = dict(os.environ, ALARM_WORK=cls.work, ALARM_TELEMETRY=tel, ALARM_COHORT=cohort, PYTHONPATH=REPO, NBOOT="40")
        for k in ("LS_SUB", "ALARM_ORIG_WORK"): cls.env.pop(k, None)
        p = subprocess.run([sys.executable, os.path.join(REPO, "scan", "scan_linkage_sensitivity.py"), "0", "1", "300"],
                           env=cls.env, capture_output=True, text=True, cwd=REPO)
        assert p.returncode == 0 and p.stdout.startswith("DONE"), p.stdout + p.stderr
        ch = ["ecgResp-numLimit-respRate-low", "spO2-numLimit-satO2-low", "ecg-numLimit-heartRate-high", "ecg-numLimit-heartRate-low"]
        cls.map = os.path.join(cls.work, "design", "FEATURE_MAP_TUNE.json")
        rng = np.random.default_rng(3)
        with open(cls.map, "w") as f:
            json.dump({c: (rng.random((NC, NO)) < 0.8).tolist() for c in ch}, f)
        cls.env["ALARM_FEATURE_MAP"] = cls.map
        p = subprocess.run([sys.executable, os.path.join(REPO, "analysis", "linkage_sensitivity.py")],
                           env=cls.env, capture_output=True, text=True, cwd=REPO)
        assert p.returncode == 0, p.stdout + p.stderr
        with open(os.path.join(cls.work, "revision", "LINKAGE_SENSITIVITY.json")) as f:
            cls.out = json.load(f)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_output_holds_no_identifier(self):
        text = json.dumps(self.out)
        for token in ("aMRN", "aCSN", "r00", "r04"):
            self.assertNotIn(token, text)

    def test_conventions_that_keep_the_excursions_keep_the_replay(self):
        for ch, block in self.out["channels"].items():
            c = block["conventions"]
            for cv in ("W10", "W60", "W120", "Winf", "touch", "tol10", "first", "split"):
                self.assertEqual(c[cv]["reduction_pct"]["replay"], c["default"]["reduction_pct"]["replay"], (ch, cv))
                self.assertEqual(c[cv]["n_excursions"], c["default"]["n_excursions"], (ch, cv))

    def test_wider_windows_never_unlink(self):
        for ch, block in self.out["channels"].items():
            c = block["conventions"]
            u = [c[cv]["unlinked_alarm_seconds"] for cv in ("W10", "default", "W60", "W120", "Winf")]
            self.assertEqual(u, sorted(u, reverse=True), ch)
            self.assertLessEqual(c["tol10"]["unlinked_alarm_seconds"], c["touch"]["unlinked_alarm_seconds"] + 1e-9, ch)
            self.assertLessEqual(c["touch"]["unlinked_alarm_seconds"], c["default"]["unlinked_alarm_seconds"], ch)
            for cv in ("first", "split"):                               # a different attribution, the same linked runs
                self.assertEqual(c[cv]["unlinked_alarm_seconds"], c["default"]["unlinked_alarm_seconds"], (ch, cv))
                self.assertEqual(c[cv]["alarm_records_reclassified_share"], 0.0, (ch, cv))

    def test_linked_and_unlinked_seconds_add_up(self):
        for ch, block in self.out["channels"].items():
            for cv, x in block["conventions"].items():
                self.assertAlmostEqual(x["linked_alarm_seconds"] + x["unlinked_alarm_seconds"], x["alarm_seconds"], delta=0.6, msg=(ch, cv))

    def test_total_recorded_reduction_lies_between_its_two_scenarios(self):
        for ch, block in self.out["channels"].items():
            d = block["conventions"]["default"]
            if d["linked_alarm_seconds"] == 0: continue
            for spec in ("duration", "feature"):
                t = d["total_recorded_reduction_pct"][spec]
                self.assertLess(t["unlinked_unchanged"], t["unlinked_scales_with_calibration"] + 1e-9, (ch, spec))


if __name__ == "__main__":
    unittest.main()
