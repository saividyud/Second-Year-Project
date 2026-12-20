ifneq ($(filter default undefined,$(origin FC)),)
FC := gfortran
endif
MESA_LIB_DIR ?= /Applications/mesasdk/lib
PYTHON ?= python3

BRIDGE_DIR := $(abspath .)
VENDOR_DIR := $(BRIDGE_DIR)/vendor
BSE_METISSE_DIR := $(VENDOR_DIR)/BSE-METISSE
METISSE_SRC_DIR := $(VENDOR_DIR)/METISSE/src
BSE_SRC_DIR := $(BSE_METISSE_DIR)/src
BSE_SSE_DIR := $(BSE_SRC_DIR)/SSE

SDKROOT ?= $(shell xcrun --show-sdk-path 2>/dev/null)
UNAME_S := $(shell uname -s)

WARN = -Wno-tabs -Wno-maybe-uninitialized -fimplicit-none -Wsurprising -Waliasing -pedantic
DEBUG = -g2 -O2 -fbacktrace -fcheck=all -fbounds-check
FFLAGS_FREE = -ffree-form -fimplicit-none $(WARN) $(DEBUG)
FFLAGS_FIXED = -ffixed-form -fimplicit-none $(DEBUG)
INCLUDES = -I. -I$(BSE_SRC_DIR)

LDFLAGS_EXTRA =
ifeq ($(UNAME_S),Darwin)
ifneq ($(SDKROOT),)
LDFLAGS_EXTRA += -Wl,-syslibroot,$(SDKROOT)
endif
endif

TARGET = sse_cl_metisse
RUNTIME_LIB_DIR = lib

BRIDGE_FIXED_SRCS = \
	sse_cl_metisse.f \
	evolv1.f \
	kick.f \
	ran3.f \
	mlwind.f \
	mrenv.f \
	zfuncs.f \
	hrdiag.f \
	star.f \
	zcnsts.f \
	deltat.f \
	assign_remnant.f \
	hrdiag_remnant.f \
	SSE_hrdiag.f \
	SSE_star.f \
	SSE_zcnsts.f \
	SSE_deltat.f \
	SSE_mlwind.f

BRIDGE_FREE_SRCS = \
	track_support.f90 \
	c_m_interface.f90 \
	z_support.f90 \
	sse_support.f90 \
	remnant_support.f90 \
	interp_support.f90 \
	assign_commons_BSE.f90 \
	METISSE_miscellaneous.f90 \
	METISSE_zcnsts.f90 \
	METISSE_star.f90 \
	METISSE_hrdiag.f90 \
	METISSE_deltat.f90 \
	METISSE_mlwind.f90

OBJS = $(BRIDGE_FIXED_SRCS:.f=.o) $(BRIDGE_FREE_SRCS:.f90=.o)

.PHONY: all clean print-vars fix-runtime test test-wrapper-protocol

all: $(TARGET)
ifeq ($(UNAME_S),Darwin)
all: fix-runtime
endif

print-vars:
	@echo "FC=$(FC)"
	@echo "MESA_LIB_DIR=$(MESA_LIB_DIR)"
	@echo "BSE_METISSE_DIR=$(BSE_METISSE_DIR)"
	@echo "METISSE_SRC_DIR=$(METISSE_SRC_DIR)"
	@echo "SDKROOT=$(SDKROOT)"

$(TARGET): $(OBJS)
	$(FC) $(FFLAGS_FREE) $(LDFLAGS_EXTRA) -o $@ $^

%.o: %.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

%.o: %.f90
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $<

sse_cl_metisse.o: sse_cl_metisse.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

evolv1.o: $(BSE_SRC_DIR)/evolv1.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

kick.o: $(BSE_SRC_DIR)/kick.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

ran3.o: $(BSE_SRC_DIR)/ran3.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

mlwind.o: $(BSE_SRC_DIR)/mlwind.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

mrenv.o: $(BSE_SRC_DIR)/mrenv.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

zfuncs.o: $(BSE_SRC_DIR)/zfuncs.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

hrdiag.o: $(BSE_SRC_DIR)/hrdiag.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

star.o: $(BSE_SRC_DIR)/star.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

zcnsts.o: $(BSE_SRC_DIR)/zcnsts.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

deltat.o: $(BSE_SRC_DIR)/deltat.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

assign_remnant.o: $(METISSE_SRC_DIR)/dummies/assign_remnant.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

hrdiag_remnant.o: $(METISSE_SRC_DIR)/dummies/hrdiag_remnant.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

SSE_hrdiag.o: $(BSE_SSE_DIR)/SSE_hrdiag.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

SSE_star.o: $(BSE_SSE_DIR)/SSE_star.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

SSE_zcnsts.o: $(BSE_SSE_DIR)/SSE_zcnsts.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

SSE_deltat.o: $(BSE_SSE_DIR)/SSE_deltat.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

SSE_mlwind.o: $(BSE_SSE_DIR)/SSE_mlwind.f
	$(FC) $(FFLAGS_FIXED) $(INCLUDES) -c $<

track_support.o: $(METISSE_SRC_DIR)/track_support.f90
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $<

c_m_interface.o: $(METISSE_SRC_DIR)/c_m_interface.f90
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $<

z_support.o: $(METISSE_SRC_DIR)/z_support.f90 track_support.o c_m_interface.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(METISSE_SRC_DIR)/z_support.f90

sse_support.o: $(METISSE_SRC_DIR)/sse_support.f90 track_support.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(METISSE_SRC_DIR)/sse_support.f90

remnant_support.o: $(METISSE_SRC_DIR)/remnant_support.f90 track_support.o sse_support.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(METISSE_SRC_DIR)/remnant_support.f90

interp_support.o: $(METISSE_SRC_DIR)/interp_support.f90 track_support.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(METISSE_SRC_DIR)/interp_support.f90

assign_commons_BSE.o: $(BSE_SRC_DIR)/assign_commons_BSE.f90 track_support.o remnant_support.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(BSE_SRC_DIR)/assign_commons_BSE.f90

METISSE_miscellaneous.o: $(METISSE_SRC_DIR)/METISSE_miscellaneous.f90 track_support.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(METISSE_SRC_DIR)/METISSE_miscellaneous.f90

METISSE_zcnsts.o: $(METISSE_SRC_DIR)/METISSE_zcnsts.f90 track_support.o z_support.o c_m_interface.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(METISSE_SRC_DIR)/METISSE_zcnsts.f90

METISSE_star.o: $(METISSE_SRC_DIR)/METISSE_star.f90 track_support.o interp_support.o sse_support.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(METISSE_SRC_DIR)/METISSE_star.f90

METISSE_hrdiag.o: $(METISSE_SRC_DIR)/METISSE_hrdiag.f90 track_support.o interp_support.o sse_support.o remnant_support.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(METISSE_SRC_DIR)/METISSE_hrdiag.f90

METISSE_deltat.o: $(METISSE_SRC_DIR)/METISSE_deltat.f90 track_support.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(METISSE_SRC_DIR)/METISSE_deltat.f90

METISSE_mlwind.o: $(METISSE_SRC_DIR)/METISSE_mlwind.f90 track_support.o
	$(FC) $(FFLAGS_FREE) $(INCLUDES) -c $(METISSE_SRC_DIR)/METISSE_mlwind.f90

clean:
	rm -rf $(TARGET) *.o *.mod *.dSYM $(RUNTIME_LIB_DIR)

fix-runtime: $(TARGET)
ifeq ($(UNAME_S),Darwin)
	rm -rf $(RUNTIME_LIB_DIR)
	mkdir -p $(RUNTIME_LIB_DIR)
	cp $(MESA_LIB_DIR)/libgfortran.5.dylib $(RUNTIME_LIB_DIR)/
	cp $(MESA_LIB_DIR)/libquadmath.0.dylib $(RUNTIME_LIB_DIR)/
	cp $(MESA_LIB_DIR)/libgcc_s.1.dylib $(RUNTIME_LIB_DIR)/
	xattr -dr com.apple.quarantine $(RUNTIME_LIB_DIR) $(TARGET) || true
	xattr -dr com.apple.provenance $(RUNTIME_LIB_DIR) $(TARGET) || true
	install_name_tool -id @executable_path/$(RUNTIME_LIB_DIR)/libgfortran.5.dylib $(RUNTIME_LIB_DIR)/libgfortran.5.dylib
	install_name_tool -id @executable_path/$(RUNTIME_LIB_DIR)/libquadmath.0.dylib $(RUNTIME_LIB_DIR)/libquadmath.0.dylib
	install_name_tool -id @executable_path/$(RUNTIME_LIB_DIR)/libgcc_s.1.dylib $(RUNTIME_LIB_DIR)/libgcc_s.1.dylib
	install_name_tool -change @rpath/lib/libquadmath.0.dylib @executable_path/$(RUNTIME_LIB_DIR)/libquadmath.0.dylib $(RUNTIME_LIB_DIR)/libgfortran.5.dylib
	install_name_tool -change @rpath/lib/libgcc_s.1.dylib @executable_path/$(RUNTIME_LIB_DIR)/libgcc_s.1.dylib $(RUNTIME_LIB_DIR)/libgfortran.5.dylib
	install_name_tool -change @rpath/lib/libgcc_s.1.dylib @executable_path/$(RUNTIME_LIB_DIR)/libgcc_s.1.dylib $(RUNTIME_LIB_DIR)/libquadmath.0.dylib
	install_name_tool -change @rpath/lib/libgfortran.5.dylib @executable_path/$(RUNTIME_LIB_DIR)/libgfortran.5.dylib $(TARGET)
	install_name_tool -change @rpath/lib/libgcc_s.1.dylib @executable_path/$(RUNTIME_LIB_DIR)/libgcc_s.1.dylib $(TARGET)
	install_name_tool -change @rpath/lib/libquadmath.dylib @executable_path/$(RUNTIME_LIB_DIR)/libquadmath.0.dylib $(TARGET)
	codesign --force --sign - $(RUNTIME_LIB_DIR)/libgfortran.5.dylib
	codesign --force --sign - $(RUNTIME_LIB_DIR)/libquadmath.0.dylib
	codesign --force --sign - $(RUNTIME_LIB_DIR)/libgcc_s.1.dylib
	codesign --force --sign - $(TARGET)
endif

test-wrapper-protocol:
	./test_wrapper_protocol.sh

test: all test-wrapper-protocol
	./check_unit_contract.sh 0.1 0.5 1 1.4 5 8 8.996 20 60 120
	$(PYTHON) ./compare_helper_summaries.py --metisse-helper ./run_sse_cl_metisse.sh --sse-helper ../SSE/sse_cl 0.1 0.5 1 1.4 5 8 8.996 20 60 120
