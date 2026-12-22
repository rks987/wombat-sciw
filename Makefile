# Scientific Wombat (`wombat-sciw`) Makefile
# Uses the core Wombat4 compiler via `-I wlib` (zero Python!).

WOMBAT_DIR ?= ../wombat
WOMBAT_BIN ?= $(WOMBAT_DIR)/build/wombat_c
CORE_WLIB  ?= $(WOMBAT_DIR)/wlib
CORE_RT    ?= $(WOMBAT_DIR)/runtime

.PHONY: test test-quick pdfs

test:
	WOMBAT_DIR="$(WOMBAT_DIR)" ./tests/run_tests.sh

test-quick:
	WOMBAT_DIR="$(WOMBAT_DIR)" WOMBAT_TEST_QUICK=1 ./tests/run_tests.sh

pdfs:
	WOMBAT_DIR="$(WOMBAT_DIR)" WOMBAT_WRITE_PDFS=1 ./tests/run_tests.sh
