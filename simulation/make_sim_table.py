#!/usr/bin/env python3
"""Generate the tables of simulation diagnostics from the saved simulation outputs.

Reads `simulation/results/` (written by `run_submission_simulations.py`) and writes one LaTeX
fragment to the generated-tables directory (`alarmreplay/paths.py`, ALARM_TABLES): the table of
truth precision and sample diagnostics and the table of patient counts, for the nine scenarios of
`simulate_linked_reward.py`. The performance tables of all seventeen scenarios are written by
`tables/tables_revision.py --simulation-only` once the scenarios of `simulate_extensions.py` have
run. The simulation keys its scenarios A, B, C, D, E, F, G, I, J; everything printed here carries
the paper's letters through `alarmreplay/scenarios.py`.
"""
from __future__ import annotations
import argparse
import json
import os
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from alarmreplay.paths import TABLES  # noqa: E402
from alarmreplay.scenarios import PAPER_LETTER as L, PAPER_ORDER  # noqa: E402

RES=ROOT/'simulation/results'
OUT=Path(TABLES)
ALL=PAPER_ORDER                      # simulation keys in the paper's order

def f(x,nd=2):return '---' if x is None else f'{x:.{nd}f}'

def build(data,sweep):
    sup=[
    r'\begin{table}[htbp]\centering\small',r'\caption{Population-truth precision and sample diagnostics.}\label{stab:simdiag}',
    r'\begin{tabular}{@{}lrrrr@{}}\toprule',
    r'Scenario & Truth MCSE & Zero rewards (\%) & Unobserved duration share (\%) & Coarsened cells (\%)\\\midrule']
    for sc in ALL:
        d=data[sc];diag=d['_diagnostics']
        sup.append(L[sc]+' & '+' & '.join([f(d['_truth_mcse'],4),f(100*d['_zero_inflation']['zero_share'],1),f(100*diag['unsupported_share'],1),f(100*diag['fallback_share_prespecified'],1)])+r'\\')
    sup +=[r'\bottomrule\end{tabular}',r'\tightnote{Truth MCSE is in percentage points, based on four million independent patients for each scenario. Unobserved duration share is target replayed time in bins without baseline observations. Coarsened cells is a proportion of cells in the independently selected feature map, not a proportion of burden. Zero-reward shares are averages over the simulated estimation samples.}',r'\end{table}',
    '',
    r'\begin{table}[htbp]\centering\small',r'\caption{Independent-map feature calibration as patient count increases.}\label{stab:simsweep}',
    r'\begin{tabular}{@{}llrrrrr@{}}\toprule',
    r'Scenario & Patients & Bias & Empirical SD & Coverage & MCSE(coverage) & Mean SE/SD\\\midrule']
    for row in sweep['sizes']:
        v=row['lrc_dz_pre'];sup.append(L['A']+' & '+str(row['n_patients'])+' & '+' & '.join([f(v['bias'],3),f(v['esd'],3),f(v['coverage'],3),f(v['mcse_coverage'],3),f(v['se_over_sd'],3)])+r'\\')
    for n in [600,1200]:
        p=RES/f'ZERO_CHECK_{n}.json'
        if p.exists():
            v=json.loads(p.read_text())['lrc_dz_pre'];sup.append(L['J']+' & '+str(n)+' & '+' & '.join([f(v['bias'],3),f(v['esd'],3),f(v['coverage'],3),f(v['mcse_coverage'],3),f(v['se_over_sd'],3)])+r'\\')
    sup +=[r'\bottomrule\end{tabular}',r'\tightnote{Each row uses 400 replicates, with 200 patient bootstrap resamples per replicate. Mean SE/SD compares the mean bootstrap standard error with empirical variability. '+L['A']+' uses a common duration-only reward; '+L['J']+' includes feature-dependent stochastic non-annunciation. Rows use the same scenario-specific high-precision population truth.}',r'\end{table}']
    return '\n'.join(sup)+'\n'

def main():
    p=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--src',type=Path,default=RES/'SIMULATION_LINKED_REWARD.json')
    p.add_argument('--sweep',type=Path,default=RES/'SIMULATION_SAMPLE_SIZE.json')
    p.add_argument('--dest',type=Path,default=OUT/'TAB_SIMULATION_DIAGNOSTICS.tex')
    a=p.parse_args()
    for src in (a.src,a.sweep):
        if not src.exists():
            raise SystemExit(f"{src} is missing: run simulation/run_submission_simulations.py first (the saved results are not distributed)")
    text=build(json.loads(a.src.read_text()),json.loads(a.sweep.read_text()))
    a.dest.parent.mkdir(parents=True,exist_ok=True)
    a.dest.write_text(text)
    print(f'Generated the simulation diagnostics tables from the saved results into {os.path.relpath(a.dest.parent, ROOT)}/.')
if __name__=='__main__':main()
