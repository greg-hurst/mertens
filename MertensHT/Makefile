include ../sieve/build.mk

# Run LargeFree and LargeNonFree concurrently at the cost of higher peak memory.
CPU_OVERLAP ?= 0

# HT uses the ordinary Hurst helper regardless of the main executable's Q.
LOCAL_FLAGS = -I../sieve -I../MertensHurst/src $(BOOSTFLAGS) -DMHT_CPU_OVERLAP=$(CPU_OVERLAP)
SOURCES = src/MertensHT.cpp src/main.cpp ../sieve/SegmentedMobiusSieve.cpp \
          ../MertensHurst/src/MertensHurst.cpp
HEADERS := $(wildcard src/*.h ../sieve/*.h ../MertensHurst/src/*.h)

.PHONY: all
all: $(BUILDDIR)/mertens_ht

$(BUILDDIR)/mertens_ht: $(MAKEFILE_LIST) $(SOURCES) $(HEADERS) $$(changed)
	$(build)
