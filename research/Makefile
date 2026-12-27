SHELL := /bin/bash
SYSTEM_PYTHON ?= python3
.DEFAULT_GOAL := check

.PHONY: check check-navigation check-navigation-index render-status render-navigation
check: check-navigation
	$(SYSTEM_PYTHON) -m compileall -q scripts

check-navigation:
	$(SYSTEM_PYTHON) scripts/navigation.py

check-navigation-index:
	$(SYSTEM_PYTHON) scripts/navigation.py --index

render-status render-navigation:
	$(SYSTEM_PYTHON) scripts/research.py render

# Keep explicit render + check requests ordered even under make -j.
check check-navigation: | $(filter render-status render-navigation,$(MAKECMDGOALS))
