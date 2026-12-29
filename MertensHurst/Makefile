include options.mk

include ../sieve/build.mk

SIEVE_BUCKET_NARROW_ENTRY ?= 1
FUSED_FINALIZE ?= 1

# The common-split implementations build on each other. Q=210 still
# needs Q=30 and Q=6 for inputs that fail the common-split test.
outer6 = $(if $(filter 2,$(Q)),0,1)
q30 = $(if $(filter 30 210,$(Q)),1,0)
q210 = $(if $(filter 210,$(Q)),1,0)
formula = -DMERTENSHURST_FULL_RECOVERY=$(FULL_RECOVERY) \
          -DMERTENSHURST_S1_OUTER_Q6=$(outer6) \
          -DMERTENSHURST_S2_OUTER_Q6=$(outer6) \
          -DMERTENSHURST_COHERENT_Q6=$(COMMON_SPLIT) \
          -DMERTENSHURST_COHERENT_PERIOD36=$(COMMON_SPLIT) \
          -DMERTENSHURST_UNORDERED_S2=$(COMMON_SPLIT) \
          -DMERTENSHURST_Q6_ZERO_COMPLETION=$(COMMON_SPLIT) \
          -DMERTENSHURST_Q6_COMPACT_HOT_STATE=$(COMMON_SPLIT) \
          -DMERTENSHURST_Q30_COUPLED=$(q30) \
          -DMERTENSHURST_Q210_COUPLED=$(q210) \
          -DMERTENSHURST_S1_Q30030_LADDER=$(S1_LADDER) \
          -DMERTENSHURST_LOOP2_SIEVE_P=$(LOOP2_SIEVE_P)

LOCAL_FLAGS = -I../sieve -DUSE_DIVISION_FREE=$(DIVISION_FREE) \
              -DSIEVE_NARROW_ENTRY=$(SIEVE_BUCKET_NARROW_ENTRY) \
              -DSIEVE_FUSED_FINALIZE=$(FUSED_FINALIZE) \
              -DSIEVE_ODD_FUSED_FINALIZE=$(FUSED_FINALIZE) \
              $(formula) $(checks)
SOURCES = src/MertensHurst.cpp ../sieve/SegmentedMobiusSieve.cpp src/main.cpp \
          $(if $(filter 2,$(LOOP2_SIEVE_P)),../sieve/SegmentedOddMobiusSieve.cpp)
HEADERS := $(wildcard src/*.h ../sieve/*.h)

bin := $(BUILDDIR)/mertens
.PHONY: all q2 p1 validate sanitize check help
all: $(bin)
q2: $(bin)_q2
p1: $(bin)_p1
validate: $(bin)_validate
sanitize: $(bin)_sanitize

# Leave the regular binary in place when building a comparison.
$(bin)_q2: Q = 2
$(bin)_q2: COMMON_SPLIT = 0
$(bin)_q2: S1_LADDER = 0
$(bin)_q2 $(bin)_p1: LOOP2_SIEVE_P = 1

diagnostics := $(bin)_validate $(bin)_sanitize
$(diagnostics): checks = -UNDEBUG \
    -DMERTENSHURST_VALIDATE_UNORDERED_S2=$(COMMON_SPLIT) \
    -DMERTENSHURST_VALIDATE_UNORDERED_S2_WIDE=$(COMMON_SPLIT) \
    -DMERTENSHURST_Q6_ZERO_COMPLETION_VALIDATE=$(COMMON_SPLIT) \
    -DMERTENSHURST_S1_Q30030_LADDER_VALIDATE=$(S1_LADDER) \
    -DMERTENSHURST_LOOP2_SIEVE_VALIDATE=$(if $(filter 2,$(LOOP2_SIEVE_P)),1,0)
$(bin)_sanitize: OPTFLAGS = -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer
ifdef SANITIZER_CLT
$(bin)_sanitize: CXX := $(SANITIZER_CLT)/usr/bin/clang++
$(bin)_sanitize: SDKROOT := $(SANITIZER_CLT)/SDKs/MacOSX.sdk
endif

$(bin) $(bin)_q2 $(bin)_p1 $(diagnostics): $(MAKEFILE_LIST) $(HEADERS) $$(SOURCES) $$(changed)
	$(build)

check: $(bin)_validate
	@set -e; for input in 1e9 1e12; do \
	    result=$$($(bin)_validate $$input); echo "$$result"; \
	    case $$input in \
	        1e9)  echo "$$result" | grep -q '^M(1000000000) = -222 ' ;; \
	        1e12) echo "$$result" | grep -q '^M(1000000000000) = 62366 ' ;; \
	    esac; \
	done

help:
	@printf '%s\n' \
	  'make                                  Q=210, P2 and the 11/13 reductions by default' \
	  'make Q=30                             common split (Q=6, 30 or 210)' \
	  'make COMMON_SPLIT=0 Q=6               individual splits (Q=2 or 6)' \
	  'make Q=2 FULL_RECOVERY=1              back substitution (individual splits only)' \
	  'make S1_LADDER=0                      omit the 11/13 reductions' \
	  'make LOOP2_SIEVE_P=1                  use the ordinary sieve in Loop 2' \
	  'make q2 [FULL_RECOVERY=1]             separate $(bin)_q2' \
	  'make p1                               separate $(bin)_p1 (Q=210)' \
	  'make validate | sanitize              build a separate diagnostic executable' \
	  'make check                            run two small checks with validation enabled' \
	  'make clean                            remove $(BUILDDIR)/'
