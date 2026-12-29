# Check Hurst options before a parallel build can start HT.
ifneq ($(filter all hurst q2 p1 validate sanitize check,$(or $(MAKECMDGOALS),all)),)
  include MertensHurst/options.mk
endif

.PHONY: all hurst ht sieve q2 p1 validate sanitize check check-sieve clean help

all: hurst ht

hurst:
	$(MAKE) -C MertensHurst

ht:
	$(MAKE) -C MertensHT

sieve:
	$(MAKE) -C sieve

q2 p1 validate sanitize check:
	$(MAKE) -C MertensHurst $@

# These pairs share outputs. Give each output a single builder under make -j.
ifneq ($(filter validate,$(MAKECMDGOALS)),)
check: validate
endif
ifneq ($(filter sieve,$(MAKECMDGOALS)),)
check-sieve: sieve
endif

check-sieve:
	$(MAKE) -C sieve check

clean:
	$(MAKE) -C MertensHurst clean
	$(MAKE) -C MertensHT clean
	$(MAKE) -C sieve clean
	$(MAKE) -C GPU_experimental/MertensHurstGPU clean
	$(MAKE) -C GPU_experimental/MertensHTGPU clean

help:
	@printf '%s\n' \
	  'make          build both CPU programs' \
	  'make hurst    build MertensHurst/build/mertens' \
	  'make ht       build MertensHT/build/mertens_ht' \
	  'make sieve    build the standalone demos' \
	  'make check-sieve   run the odd-only sieve checks' \
	  'make clean    remove build artifacts, including the experimental GPU builds' \
	  '' 'Hurst options (also accepted by make and make hurst)'
	@$(MAKE) --no-print-directory -C MertensHurst help
