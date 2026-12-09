SHELL := /bin/bash
INSTALL_PROFILE ?= auto
PYTHON ?= .venv/bin/python
PREFIX ?= $(CURDIR)/.venv
export INSTALL_PROFILE PREFIX

.PHONY: build run test test-python install pip-install help
build run test install:
	FPM_ACTION=$@ bash ./build.sh $(ARGS)

test-python:
	$(PYTHON) -m unittest discover -s test/python -v

pip-install:
	$(PYTHON) -m pip install -e .

help:
	@echo 'make [build|run|test|install] INSTALL_PROFILE=auto|generic|native|camphor|laurel|cinnamon|gardenia'
	@echo 'make run ARGS="-- examples/free_fall.toml"; make test PROFILE=release; make build MPI=1'
	@echo 'make install PREFIX=/path/to/prefix; make pip-install; make test-python'

# Export command-line overrides to the shared build entry point without imposing
# make built-ins such as FC=f77 or release flags on a debug test.
override_variables := FFLAGS LDFLAGS FPM FPM_FC FPM_FFLAGS FPM_LDFLAGS PROFILE FPM_PROFILE USE_MODULES MODULES_TO_LOAD GRAIN_CPU_FLAGS MPI
$(foreach variable,$(override_variables),$(if $(filter command line,$(origin $(variable))),$(eval export $(variable))))
