# Read here and at the repository root so even make -j rejects bad choices
# before starting the other CPU build.
FULL_RECOVERY ?= 0

# The q2 and p1 shortcuts have their own output files. Check explicit
# arguments before filling in the defaults for the regular executable.
ifneq ($(filter q2 %/mertens_q2,$(MAKECMDGOALS)),)
  ifneq ($(filter-out 2,$(Q)),)
    $(error q2 requires Q=2)
  endif
  ifneq ($(filter-out 0,$(COMMON_SPLIT)),)
    $(error q2 requires COMMON_SPLIT=0)
  endif
  ifneq ($(filter-out 0,$(S1_LADDER)),)
    $(error q2 requires S1_LADDER=0)
  endif
  ifneq ($(filter-out 1,$(LOOP2_SIEVE_P)),)
    $(error q2 requires LOOP2_SIEVE_P=1)
  endif
endif
ifneq ($(filter p1 %/mertens_p1,$(MAKECMDGOALS)),)
  ifneq ($(filter 0,$(COMMON_SPLIT))$(filter 1,$(FULL_RECOVERY)),)
    $(error p1 requires COMMON_SPLIT=1 and FULL_RECOVERY=0)
  endif
  ifneq ($(filter-out 210,$(Q)),)
    $(error p1 requires Q=210)
  endif
  ifneq ($(filter-out 1,$(LOOP2_SIEVE_P)),)
    $(error p1 requires LOOP2_SIEVE_P=1)
  endif
endif

ifneq ($(filter 2,$(Q))$(filter 1,$(FULL_RECOVERY)),)
  COMMON_SPLIT ?= 0
else
  COMMON_SPLIT ?= 1
endif
Q             ?= $(if $(filter 0,$(COMMON_SPLIT)),6,210)
S1_LADDER     ?= $(if $(filter 210,$(Q)),1,0)
LOOP2_SIEVE_P ?= $(if $(filter 210,$(Q)),2,1)

# Reject empty values and whitespace, including a trailing space in a quoted flag.
require-choice = $(if $(and $(filter 1,$(words x$($1)x)),$(filter $2,$($1))),,$(error $1 must be one of [$2], got '$($1)'))
$(call require-choice,Q,2 6 30 210)
$(call require-choice,COMMON_SPLIT,0 1)
$(call require-choice,FULL_RECOVERY,0 1)
$(call require-choice,S1_LADDER,0 1)
$(call require-choice,LOOP2_SIEVE_P,1 2)
tuning := DIVISION_FREE BUCKET_SIEVE SIEVE_BUCKET_NARROW_ENTRY FUSED_FINALIZE
$(foreach v,$(tuning),$(if $(filter-out undefined,$(origin $(v))),$(call require-choice,$(v),0 1)))

ifeq ($(COMMON_SPLIT),1)
  ifeq ($(FULL_RECOVERY),1)
    $(error FULL_RECOVERY=1 requires COMMON_SPLIT=0)
  endif
  ifeq ($(Q),2)
    $(error Q=2 requires COMMON_SPLIT=0)
  endif
else
  ifeq ($(filter 2 6,$(Q)),)
    $(error COMMON_SPLIT=0 supports only Q=2 and Q=6)
  endif
endif
ifneq ($(Q),210)
  ifeq ($(S1_LADDER),1)
    $(error S1_LADDER=1 requires Q=210)
  endif
  ifeq ($(LOOP2_SIEVE_P),2)
    $(error LOOP2_SIEVE_P=2 requires Q=210)
  endif
endif

# Old development switches would otherwise silently select a different build.
old_switches := S1_OUTER_Q6 S2_OUTER_Q6 COHERENT_Q6 COHERENT_PERIOD36 \
                UNORDERED_S2 VALIDATE_UNORDERED_S2 VALIDATE_UNORDERED_S2_WIDE \
                Q6_ZERO_COMPLETION Q6_ZERO_COMPLETION_VALIDATE Q6_COMPACT_HOT_STATE \
                Q30_COUPLED Q210_COUPLED LOOP2_SIEVE_VALIDATE
$(foreach v,$(old_switches),$(if $(filter command line,$(origin $(v))),$(error $(v) is obsolete. See make help)))
ifneq ($(filter -DMERTENSHURST_% -UMERTENSHURST_%,$(CPPFLAGS) $(CXXFLAGS) $(EXTRA_CXXFLAGS)),)
  $(error Use the Makefile options for MERTENSHURST_ settings. See make help)
endif
