SYSTEM_PYTHON ?= python3
.DEFAULT_GOAL := check

.PHONY: check check-navigation check-navigation-index render-status render-navigation
check check-navigation check-navigation-index render-status render-navigation:
	+$(MAKE) -C research SYSTEM_PYTHON="$(SYSTEM_PYTHON)" "$@"

# Keep explicit render + check requests ordered even under make -j.
check check-navigation: | $(filter render-status render-navigation,$(MAKECMDGOALS))
