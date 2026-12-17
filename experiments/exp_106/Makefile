OUTDIR ?= results/m2_run
ANALYSIS_ID ?= 263
THREADS ?= 16
PORT ?= 8765
COORD_URL ?= http://localhost:$(PORT)

.PHONY: help test run coordinator worker post

help:
	@echo "Targets disponibles:"
	@echo "  make test                                  Prueba rapida local"
	@echo "  make run [THREADS=16]                      Run completo en un nodo"
	@echo "  make coordinator [PORT=8765]               Arranca el coordinador distribuido"
	@echo "  make worker COORD_URL=http://host:8765     Arranca un worker distribuido"
	@echo "  make post                                  Post-procesado (predictive + sensitivity)"

test:
	python3 python/abc_smc.py results/test_m2 \
		--analysis-id $(ANALYSIS_ID) --n 10 --tissues 50 --max-gens 2 \
		--stop-after-sims 20 --master-seed 20261218

run:
	python3 python/abc_smc.py $(OUTDIR) \
		--analysis-id $(ANALYSIS_ID) --n 1000 --tissues 500 \
		--target-eps 6.0 --ess-fraction 0.5 --stable-transitions 2 \
		--max-gens 25 --gen-budget 50000 --master-seed 20261218 \
		--threads $(THREADS)

coordinator:
	bash scripts/cluster_run.sh coordinator $(OUTDIR) $(ANALYSIS_ID) $(PORT)

worker:
	bash scripts/cluster_run.sh worker $(COORD_URL) $(THREADS)

post:
	python3 python/predictive.py $(OUTDIR) --tissues 2000 --threads $(THREADS)
	python3 python/sensitivity.py $(OUTDIR)
