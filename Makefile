# Standard developer/course commands. Use the chemistry environment that has the
# recorded test dependencies installed (see README.md and DEPLOY.md).
PYTHON ?= python3
PYTEST = $(PYTHON) -m pytest

.PHONY: test test-workbench test-generation test-docking test-screening test-interaction test-md ui doctor

test: test-workbench test-generation test-docking test-screening test-interaction test-md
	@echo "All module test suites passed."

test-workbench:
	cd 00_workbench && PYTHONPATH=. $(PYTEST) tests -q

test-generation:
	cd 01_molecule_generation && PYTHONPATH=. $(PYTEST) tests -q

test-docking:
	cd 02_docking && PYTHONPATH=src $(PYTEST) tests/v2 tests/preflight -q

test-screening:
	cd 03_virtual_screening && PYTHONPATH=src $(PYTEST) tests -m "not integration" -q

test-interaction:
	cd 04_interaction_analysis && PYTHONPATH=src $(PYTEST) tests -q

test-md:
	cd 05_molecular_dynamics && $(PYTEST) tests -q

ui:
	$(PYTHON) 00_workbench/run_webui.py --no-browser

doctor:
	$(PYTHON) deployment/preflight_doctor.py
