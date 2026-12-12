PYTHON ?= python3
export PYTHONPATH := $(CURDIR)
FEATURE_MAP ?= $${ALARM_WORK:-$(CURDIR)/work}/design/FEATURE_MAP_TUNE.json
FIGOUT ?= $${ALARM_FIGOUT:-$(CURDIR)/generated/figures}

.PHONY: help test simulation simulation-extensions simulation-figures framework-figure tuningmap analysis plotdata tables data-figures figures \
        revision-analysis revision-tables revision-figures clean

help:
	@echo "Without the credentialed release:  make test | make simulation | make simulation-extensions | make simulation-figures | make framework-figure"
	@echo "With a credentialed working tree (ALARM_WORK): make tuningmap analysis plotdata tables data-figures"
	@echo "Analyses added in revision (ALARM_WORK, after the ls and as scans): make revision-analysis revision-tables revision-figures"

# ---------------------------------------------------------------- no protected data needed
test:
	$(PYTHON) tools/test_linked_reward.py
	$(PYTHON) tools/test_final_theory.py
	$(PYTHON) -W ignore -m unittest tests.test_scanners tests.test_cohort_subset
	$(PYTHON) -W ignore -m unittest tests.test_linkage_sensitivity tests.test_alarm_spacing tests.test_revision_analysis tests.test_linkage_schematic

# Computationally intensive: four million pseudo-patients per scenario for the population truths,
# 500 replicates per scenario, 400 per patient count. Writes simulation/results/ (not distributed)
# and then the tables of simulation diagnostics into generated/tables/.
simulation:
	$(PYTHON) simulation/run_submission_simulations.py
	$(PYTHON) simulation/make_sim_table.py

# The eight scenarios added in revision (D, E, J, K, M, N, P and Q of the paper): 500 replicates
# each, two to four million pseudo-patients for each population truth. Writes
# simulation/results/_ext_jobs/, then the four simulation performance tables into generated/tables/
# (run `make simulation` first: the tables hold all seventeen scenarios).
simulation-extensions:
	$(PYTHON) simulation/simulate_extensions.py
	$(PYTHON) simulation/simulate_extensions.py --scenarios DEP015 --patients 600
	$(PYTHON) simulation/simulate_extensions.py --scenarios DEP015 --patients 1200
	$(PYTHON) tables/tables_revision.py --simulation-only

# Figures 2, S7 and S8 are drawn from simulation/results/ (run `make simulation` first), Figure S9
# from simulation/results/_ext_jobs/ as well (run `make simulation-extensions` first), and Figure S2,
# the worked linkage examples, from the linkage code alone; the frequencies under its panel titles
# are read from the aggregate record of the clinical analysis and are left out where it is absent.
simulation-figures:
	$(PYTHON) figures/fig2_simulation.py
	$(PYTHON) figures/figS2_linkage_cases.py
	$(PYTHON) figures/figS7_simulation_laws.py
	$(PYTHON) figures/figS8_simulation_replicates.py
	$(PYTHON) figures/figS9_simulation_extensions.py

# Figure 1, the framework diagram: a TikZ schematic with no data behind it (pdfLaTeX).
framework-figure:
	mkdir -p "$(FIGOUT)"
	cd figures && pdflatex -interaction=nonstopmode -halt-on-error -jobname=Figure1_framework -output-directory="$(FIGOUT)" fig1_framework.tex

# ---------------------------------------------------------------- credentialed working tree needed
# The scans themselves: tools/run_scans.py --execute (see README.md). The targets below
# read a completed working tree (ALARM_WORK) and write under generated/.
tuningmap:
	$(PYTHON) tools/make_tuning_map.py
analysis: tuningmap
	ALARM_FEATURE_MAP="$(FEATURE_MAP)" $(PYTHON) analysis/link_analysis.py
	ALARM_FEATURE_MAP="$(FEATURE_MAP)" $(PYTHON) analysis/transport_diagnostics.py
plotdata:
	$(PYTHON) tools/export_plot_data.py
tables:
	$(PYTHON) tables/tables_cohort.py
	$(PYTHON) tables/tables_policy.py
	$(PYTHON) tables/tables_diagnostics.py
	$(PYTHON) tables/table_crossing.py
	$(PYTHON) tables/table_represent.py
data-figures: framework-figure
	mkdir -p "$(FIGOUT)"
	$(PYTHON) figures/fig3_holdout.py
	$(PYTHON) figures/fig4_combined.py
	$(PYTHON) figures/fig5_policy.py
	$(PYTHON) figures/figS1_study_flow.py
	$(PYTHON) figures/figS3_fit_grid.py
	$(PYTHON) figures/figS4_conventions.py
	$(PYTHON) figures/figS5_lag.py
	$(PYTHON) figures/figS6_grid.py
figures: simulation-figures data-figures

# ---------------------------------------------------------------- analyses added in revision
# They read the rows of the two revision scans (jobs ls and as of tools/run_scans.py) and the
# tuning-set feature map, and write three aggregate records under the working tree's revision/
# directory. tools/check_revision_scan.py first confirms that the sensitivity scan at its default
# convention returns what the primary scans returned; it reads ALARM_ORIG_WORK, the working tree of
# the primary analysis, which may be the same tree as ALARM_WORK.
revision-analysis:
	$(PYTHON) tools/check_revision_scan.py
	ALARM_FEATURE_MAP="$(FEATURE_MAP)" $(PYTHON) analysis/linkage_sensitivity.py
	ALARM_FEATURE_MAP="$(FEATURE_MAP)" $(PYTHON) analysis/specification_sensitivity.py
	ALARM_FEATURE_MAP="$(FEATURE_MAP)" $(PYTHON) analysis/revision_descriptives.py
revision-tables:
	$(PYTHON) tables/tables_revision.py
revision-figures:
	mkdir -p "$(FIGOUT)"
	$(PYTHON) figures/fig6_structural.py
	$(PYTHON) figures/figS10_sensitivity_forest.py
	$(PYTHON) figures/figS11_transport_curves.py

clean:
	find generated -type f \( -name '*.aux' -o -name '*.bbl' -o -name '*.blg' -o -name '*.log' -o -name '*.out' -o -name '*.toc' \) -delete 2>/dev/null || true
	find . -type d -name __pycache__ -prune -exec rm -rf {} +
