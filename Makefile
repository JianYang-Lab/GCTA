.PHONY: all configure build test coverage sanitizer

JOBS ?= 4
DEFAULT_MKL_DIR := /opt/intel/oneapi/mkl/latest/lib/cmake/mkl
# Use the standard oneAPI installation when present, without affecting other platforms.
MKL_DIR ?= $(if $(wildcard $(DEFAULT_MKL_DIR)/MKLConfig.cmake),$(DEFAULT_MKL_DIR))

# Only export non-empty overrides: unconditional `export VAR` in GNU Make
# injects `VAR=""` into child environments, breaking callers that distinguish
# unset variables from empty values.
ifneq ($(MKL_DIR),)
export MKL_DIR
endif
ifneq ($(GCTA_LEGACY_REFERENCE),)
export GCTA_LEGACY_REFERENCE
endif
ifneq ($(GCTA_REQUIRE_REFERENCE),)
export GCTA_REQUIRE_REFERENCE
endif
ifneq ($(GCOVR),)
export GCOVR
endif
ifneq ($(GCOV),)
export GCOV
endif

all: build

configure:
	cmake --preset release

build: configure
	cmake --build build/Release -j "$(JOBS)"

test: build
	ctest --test-dir build/Release --output-on-failure -j "$(JOBS)"

coverage:
	BUILD_JOBS="$(JOBS)" TEST_JOBS="$(JOBS)" tests/run_coverage.sh

sanitizer:
	JOBS="$(JOBS)" tests/run_sanitizer.sh
