include build.mk

# Bucket entries and the cache bands used to apply their hits.
NARROW_ENTRY ?= 1
SUB_BUCKETS ?= 1
SUB_SHIFT ?= 17
NARROW_SUB_SHIFT ?= 16

LOCAL_FLAGS = -I. -DUSE_DIVISION_FREE=$(DIVISION_FREE) \
              -DSIEVE_NARROW_ENTRY=$(NARROW_ENTRY) -DSIEVE_SUB_BUCKETS=$(SUB_BUCKETS) \
              -DSIEVE_SUB_SHIFT=$(SUB_SHIFT) -DSIEVE_NARROW_SUB_SHIFT=$(NARROW_SUB_SHIFT)
SOURCES = demo/$(@F).cpp SegmentedMobiusSieve.cpp SegmentedOddMobiusSieve.cpp

ODD_DEMOS := $(BUILDDIR)/demo_odd_mobius_core $(BUILDDIR)/demo_odd_mertens_core
DEMOS := $(BUILDDIR)/demo_mobius_core \
         $(BUILDDIR)/demo_mobius_segmented \
         $(BUILDDIR)/demo_mobius_values \
         $(BUILDDIR)/demo_mertens_core \
         $(BUILDDIR)/demo_mertens_segmented \
         $(BUILDDIR)/demo_mertens_value \
         $(BUILDDIR)/demo_mertens_values $(ODD_DEMOS)

BENCHMARKS := $(BUILDDIR)/bench_mobius_regimes $(BUILDDIR)/bench_prefix

.PHONY: all check
all: $(DEMOS)

$(DEMOS) $(BENCHMARKS): $(MAKEFILE_LIST) $(wildcard *.h demo/*.h) $$(SOURCES) $$(changed)
	$(build)

check: $(ODD_DEMOS)
	$(BUILDDIR)/demo_odd_mobius_core --validate
	$(BUILDDIR)/demo_odd_mertens_core
