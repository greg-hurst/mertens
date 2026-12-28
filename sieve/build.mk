# Shared by all programs. Kept here so the sieve still builds on its own.
.DEFAULT_GOAL := all
.DELETE_ON_ERROR:
BUILDDIR := build
CXX ?= c++
UNAME_S := $(shell uname -s)
UNAME_M := $(shell uname -m)
DIVISION_FREE ?= $(if $(filter x86_64,$(UNAME_M)),1,0)
BUCKET_SIEVE ?= 1

# On Macs with two Homebrew installations, brew on PATH may be for the
# other architecture. Honour both spellings of the existing prefix override.
ifeq ($(UNAME_S),Darwin)
  BREW_PREFIX ?= $(or $(BREW),$(if $(filter arm64,$(UNAME_M)),/opt/homebrew,/usr/local))
  # Use the toolchain that owns the SDK. For example, /usr/bin/python3
  # can set a Command Line Tools SDK even when xcode-select picks Xcode.
  CLT := /Library/Developer/CommandLineTools
  ifneq ($(and $(filter default undefined,$(origin CXX)),$(wildcard $(CLT)/usr/bin/clang++)),)
    ifndef DEVELOPER_DIR
      ifneq ($(filter $(CLT)/SDKs/%,$(SDKROOT)),)
        CXX := $(CLT)/usr/bin/clang++
      else ifndef SDKROOT
        # Keep the sanitizer runtime in step with macOS on dual installs.
        SANITIZER_CLT := $(CLT)
      endif
    endif
  endif
  ifndef SDKROOT
    SDKROOT := $(shell xcrun --sdk macosx --show-sdk-path)
  endif
  export SDKROOT
  OMPFLAGS := -I$(BREW_PREFIX)/opt/libomp/include -Xpreprocessor -fopenmp
  OMPLINK  := -L$(BREW_PREFIX)/opt/libomp/lib -lomp
  BOOSTFLAGS := -I$(BREW_PREFIX)/include
else
  OMPFLAGS := -fopenmp
  OMPLINK  := -fopenmp
endif

OPTFLAGS = -O3 -flto -DNDEBUG
BASEFLAGS = -std=c++17 -fno-exceptions -fno-rtti -frounding-math \
            -finline-functions -march=native -mtune=native -fno-strict-overflow
compile = $(CXX) $(OPTFLAGS) $(BASEFLAGS) $(CPPFLAGS) $(CXXFLAGS) $(OMPFLAGS) \
          -DUSE_BUCKET_SIEVE=$(BUCKET_SIEVE) $(LOCAL_FLAGS) $(EXTRA_CXXFLAGS) \
          $(SOURCES) -o $@ $(LDFLAGS) $(OMPLINK) $(LOCAL_LIBS) $(LDLIBS)

# Track the actual command per output. Secondary expansion sees each target's
# flags, including when several programs are built in parallel. Record only
# successful builds and keep make -n read-only.
.SECONDEXPANSION:
.PHONY: FORCE
FORCE:
cmdfile = $(@D)/.$(@F).cmd
signature = '$(subst ','"'"',$(DEVELOPER_DIR) | $(SDKROOT) | $(compile))'
changed = $(if $(wildcard $@),$(if $(shell printf '%s\n' $(signature) | cmp -s - '$(cmdfile)' && echo same),,FORCE))
define build
@mkdir -p "$(@D)"
$(compile)
@printf '%s\n' $(signature) > "$(cmdfile)"
endef

.PHONY: clean
clean:
	rm -rf "$(BUILDDIR)"
