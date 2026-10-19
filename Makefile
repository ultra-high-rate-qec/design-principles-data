PYTHON ?= python3
GENERATED := generated

.PHONY: figures validate test

figures: \
	$(GENERATED)/pairing_graphs.tex \
	$(GENERATED)/cpm_pp_distance_frontier.pdf \
	$(GENERATED)/cpm_pp_column_weight_r50.pdf \
	$(GENERATED)/cpm_pp_fer_p50_de.pdf \
	$(GENERATED)/cpm_pp_fer_scaling.pdf \
	$(GENERATED)/cpm_pp_de_fer_combined.pdf \
	$(GENERATED)/halved_frontier.pdf \
	$(GENERATED)/halved_vs_css_matched.pdf \
	$(GENERATED)/fold95_ler.pdf \
	$(GENERATED)/noncss_kd2n_panels.pdf

validate:
	$(PYTHON) scripts/validate_repository.py

test:
	$(PYTHON) -m unittest discover -s scripts -p 'test_*.py'

$(GENERATED):
	mkdir -p $@

$(GENERATED)/pairing_graphs.tex: scripts/gen_pairing_graphs.py data/construction/pp_array_j3_l8.json | $(GENERATED)
	$(PYTHON) scripts/gen_pairing_graphs.py -o $@

$(GENERATED)/cpm_pp_distance_frontier.pdf: scripts/plot_cpm_pp_distance_frontier.py scripts/paper_style.py data/cpm_pp_frontier/pp_site_catalogue.html codes/css/cpm_pp/distance/intervals/intervals.json data/cpm_pp_frontier/exact_supplement.json | $(GENERATED)
	$(PYTHON) scripts/plot_cpm_pp_distance_frontier.py \
		data/cpm_pp_frontier/pp_site_catalogue.html \
		--bounds-source codes/css/cpm_pp/distance/intervals/intervals.json \
		--supplemental-source data/cpm_pp_frontier/exact_supplement.json \
		--output-dir $(GENERATED)

$(GENERATED)/cpm_pp_column_weight_r50.pdf: scripts/plot_cpm_pp_column_weight_r50.py scripts/paper_style.py data/cpm_pp_frontier/cpm_pp_distance_frontier.csv | $(GENERATED)
	$(PYTHON) scripts/plot_cpm_pp_column_weight_r50.py \
		data/cpm_pp_frontier/cpm_pp_distance_frontier.csv --output-dir $(GENERATED)

$(GENERATED)/cpm_pp_fer_p50_de.pdf: scripts/plot_fer_p50_de.py scripts/paper_style.py decoding/density_evolution/p50.tsv | $(GENERATED)
	$(PYTHON) scripts/plot_fer_p50_de.py

$(GENERATED)/cpm_pp_fer_scaling.pdf: scripts/plot_current_unified_snapshot.py scripts/paper_style.py decoding/code_capacity/fer_unified_decoder_points.csv decoding/code_capacity/deep_1e7_final_live_points.csv | $(GENERATED)
	$(PYTHON) scripts/plot_current_unified_snapshot.py

# Manuscript figure: the two panels above side by side. It imports both panel
# scripts. The two single-panel targets are not in the manuscript.
$(GENERATED)/cpm_pp_de_fer_combined.pdf: scripts/plot_de_fer_combined.py scripts/paper_style.py scripts/plot_fer_p50_de.py scripts/plot_current_unified_snapshot.py decoding/density_evolution/p50.tsv decoding/code_capacity/fer_unified_decoder_points.csv decoding/code_capacity/deep_1e7_final_live_points.csv | $(GENERATED)
	$(PYTHON) scripts/plot_de_fer_combined.py

$(GENERATED)/halved_frontier.pdf: scripts/gen_halved_frontier.py scripts/halved_table.py scripts/paper_style.py codes/reverse_fold/catalogue.json $(wildcard codes/reverse_fold/*/catalogue.json) data/comparison/code_families.csv | $(GENERATED)
	$(PYTHON) scripts/gen_halved_frontier.py -o $@

$(GENERATED)/halved_vs_css_matched.pdf: scripts/plot_halved_vs_css_matched.py scripts/halved_table.py scripts/paper_style.py codes/reverse_fold/catalogue.json $(wildcard codes/reverse_fold/*/catalogue.json) data/comparison/code_families.csv data/cpm_pp_frontier/cpm_pp_distance_frontier.csv | $(GENERATED)
	$(PYTHON) scripts/plot_halved_vs_css_matched.py -o $@

$(GENERATED)/fold95_ler.pdf: scripts/gen_fold95_ler.py scripts/paper_style.py decoding/circuit_level/fold95.json decoding/circuit_level/surface_d11.json | $(GENERATED)
	$(PYTHON) scripts/gen_fold95_ler.py -o $@

# Manuscript figure: kd^2/n for all families and for check weights 8 to 10,
# as two panels.
$(GENERATED)/noncss_kd2n_panels.pdf: scripts/gen_family_panels.py scripts/plot_families.py scripts/paper_style.py data/comparison/code_families.csv data/cpm_pp_frontier/cpm_pp_distance_frontier.csv | $(GENERATED)
	$(PYTHON) scripts/gen_family_panels.py -o $@
