#!/usr/bin/env python3
"""Generate the simulation tables from the saved simulation outputs.

Reads `simulation/results/` (written by `run_submission_simulations.py`) and writes two LaTeX
fragments to the generated-tables directory (`alarmreplay/paths.py`, ALARM_TABLES): the table of
principal contrasts, and the tables of complete comparisons, diagnostics and patient counts. The
simulation keys its scenarios A, B, C, D, E, F, G, I, J; everything printed here carries the
paper's letters A to I through `alarmreplay/scenarios.py`.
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
from alarmreplay.scenarios import PAPER_LETTER as L, PAPER_ORDER, SHORT_NAME as SHORT  # noqa: E402

RES=ROOT/'simulation/results'
OUT=Path(TABLES)
METHODS={'replay':'Replay','lrc_d':'Duration-only','lrc_dz_pre':'Feature-augmented',
         'lrc_dz':'Feature map selected in sample','baseline_oracle':'Baseline-reward oracle',
         'offset':'Fixed-offset comparator'}
ORDER=['A','B','J','E','F']          # simulation keys of the main-text table, in its row order
ALL=PAPER_ORDER                      # simulation keys in the paper's order

def f(x,nd=2):return '---' if x is None else f'{x:.{nd}f}'

def build(data,sweep):
    lines=[r'\begin{table}[htbp]\centering\small',
    r'\caption{Simulation performance for the principal estimator and comparators in selected scenarios from Table~\ref{tab:simdesign}.}',
    r'\label{tab:sim}',r'\begin{tabular}{@{}llrrr@{}}\toprule',
    r'Scenario & Method & Bias & RMSE & Coverage\\\midrule']
    for sc in ORDER:
        for j,key in enumerate(['replay','lrc_d','lrc_dz_pre']):
            v=data[sc][key]
            name=f'{L[sc]}: {SHORT[sc]}' if j==0 else ''
            lines.append(f'{name} & {METHODS[key]} & {f(v["bias"])} & {f(v["rmse"])} & {f(v.get("coverage"),3)}'+r'\\')
        lines.append(r'\addlinespace')
    lines.extend([r'\bottomrule\end{tabular}',
    r'\tightnote{Bias and root mean squared error (RMSE) are percentage points for the true linked-burden reduction. Each scenario uses 300 patients and 500 replicates; coverage uses the first 400 replicates and 200 patient bootstrap resamples. The feature map is selected on an independent sample. Nominal coverage is 0.95. Replay has no interval. Incomplete support and transport failure deliberately violate identification assumptions; the intervals are not expected to cover the scientific target in these settings. Complete Monte Carlo diagnostics and additional scenarios are in the supplement.}',r'\end{table}'])
    sup=[r'\begin{longtable}{@{}llrrrrr@{}}',
    r'\caption{Simulation accuracy and Monte Carlo uncertainty.}\label{stab:simfull}\\',
    r'\toprule Method & & Bias & Empirical SD & RMSE & Coverage & MCSE(bias)\\\midrule\endfirsthead',
    r'\toprule Method & & Bias & Empirical SD & RMSE & Coverage & MCSE(bias)\\\midrule\endhead',
    r'\bottomrule\endfoot']
    for sc in ALL:
        d=data[sc]
        sup.append(r'\multicolumn{7}{@{}l}{\textbf{'+f'{L[sc]}: {SHORT[sc]}'+'}'+f'; truth {d["_truth"]:.3f}'+r'\%, $n='+str(d['_diagnostics']['n_patients'])+r'$}\\')
        for key in METHODS:
            v=d[key]
            sup.append(METHODS[key]+' & & '+ ' & '.join([f(v['bias']),f(v['esd']),f(v['rmse']),f(v.get('coverage'),3),f(v['mcse_bias'],3)])+r'\\')
        sup.append(r'\addlinespace')
    sup += [r'\end{longtable}',
    r'''Bias, empirical standard deviation and root mean squared error are percentage points. Bias MCSE combines the independent replicate mean and population-truth Monte Carlo errors. Coverage has binomial MCSE $\{\widehat c(1-\widehat c)/400\}^{1/2}$ conditional on the estimated truth. The common truth error is assessed separately by rescoring the saved intervals one truth MCSE above and below its estimate; that sensitivity range is not an additional formally estimated coverage standard error.''',
    '',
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
    return '\n'.join(lines)+'\n','\n'.join(sup)+'\n'

def main():
 p=argparse.ArgumentParser(description=__doc__.splitlines()[0]);p.add_argument('--src',type=Path,default=RES/'SIMULATION_LINKED_REWARD.json');p.add_argument('--sweep',type=Path,default=RES/'SIMULATION_SAMPLE_SIZE.json');p.add_argument('--dest',type=Path,default=OUT/'TAB_SIMULATION_MAIN.tex');p.add_argument('--dest-supp',type=Path,default=OUT/'TAB_SIMULATION_SUPP.tex');a=p.parse_args()
 for src in (a.src,a.sweep):
  if not src.exists(): raise SystemExit(f"{src} is missing: run simulation/run_submission_simulations.py first (the saved results are not distributed)")
 main,sup=build(json.loads(a.src.read_text()),json.loads(a.sweep.read_text()))
 for dest,text in [(a.dest,main),(a.dest_supp,sup)]:dest.parent.mkdir(parents=True,exist_ok=True);dest.write_text(text)
 print(f'Generated simulation tables from the saved results into {os.path.relpath(a.dest.parent, ROOT)}/.')
if __name__=='__main__':main()
