# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:$(CURDIR)/test:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index models tutorial-maslov-morse tutorial-highdim-qr-fronts tutorial-viscous-evans-kato tutorial-multipulse-precision tutorial-krein-edge-topography exterior-algebra symplectic-maslov periodic-fronts evans-continuous-orth transversality-multipulse krein-edge topography-sturm-liouville
.NOTPARALLEL:
.PHONY: docs check tutorials measure figures test
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_maslov_morse.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_highdim_qr_fronts.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_viscous_evans_kato.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_multipulse_precision.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_krein_edge_topography.jl
measure:
	$(JULIA) --startup-file=no --project=test docs/measure.jl
	$(JULIA) --startup-file=no --project=test docs/measure_tutorials.jl
	$(MAKE) figures
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(PYTHON) -B docs/plots/draw_tutorials.py
test:
	$(JULIA) --startup-file=no --project=test test/runtests.jl
