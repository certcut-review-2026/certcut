.PHONY: test smoke core figures clean
test:
	python3 tests/test_vertex_cut_small_graph.py && python3 tests/test_menger_certificate.py
smoke:
	bash run_smoke_tests.sh
core:
	bash run_core_reproduction.sh
figures:
	python3 scripts/11_make_all_figures.py
clean:
	rm -rf results/generated/tables/* results/generated/figures/* results/generated/logs/*
	find . -name __pycache__ -type d -exec rm -rf {} + 2>/dev/null || true
