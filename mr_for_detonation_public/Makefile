################################################################################
# Build script for project MRSIM-ALIYAH written by Luhui Han and Felix Schranner
################################################################################

# Add source files here
EXECUTABLE	:= ALIYAH
# C++ source files (compiled with gcc / c++)
CCFILES	:= cell.cpp cellpack.cpp  gridlevel.cpp tree.cpp mesh.cpp meshlevel.cpp levelinfo.cpp node.cpp packlevel.cpp
CCFILES += fluidnode.cpp GPUfluid.cpp Memfluid.cpp memlevel.cpp Referencestate.cpp CPUfluid_source_terms.cpp
CCFILES += LScell.cpp Lsetnode.cpp grids.cpp MemLset.cpp regiontag.cpp
CCFILES += init.cpp ini_flow.cpp
CCFILES += glbfunc.cpp Reconstruction.cpp global_io.cpp material.cpp parallelfunc.cpp main.cpp solvers.cpp udfFluidBC.cpp udfIniCondition.cpp

# CUDA source files (compiled with nvcc)
CUDAFILES	:= CUDAsolver.cu


#C++ compiler
ifeq ($(MACHINE), JAPAN)
	CXX	:= icpx
#	TECFOLDER := /home/schranner/library/tecio/tecsrc/
endif

	CXX := icpx
	TECFOLDER :=


#-----------------------------------------------------------------------------
#                      - Dear user -
#     DO NOT TOUCH ANYTHING DOWN OF THIS POINT!
#-----------------------------------------------------------------------------

# if using weakly compressible solver, pls compile codes with parameters WC=1
ifeq ($(WC), 1)
	FLDSLVR_DIR := ./modules/weakly_compressible/
else
	FLDSLVR_DIR := ./modules/compressible/
endif
FLDSLVR_INC	:= -I$(FLDSLVR_DIR)
FLDSLVR_SRC := $(wildcard $(FLDSLVR_DIR)/*.cpp)

#-----------------------------------------------------------------------------
# MACHINE SPECIFIC LIBRARIES - FFTW3 package TBB TECPLOT and common libs
#-----------------------------------------------------------------------------
# Debug build flags --- TBB
ifeq ($(dbg),1)
	CCFLAGS   += -g
	TARGET    := debug
	LIBPARALLEL = -ltbb_debug -ltbbmalloc_debug
else
	CCFLAGS   += -O3
	TARGET    := release
	LIBPARALLEL = -ltbb -ltbbmalloc
endif

ifeq ($(MACHINE), PHILIPPINES)
 LIBS := -L/usr/lib/ #-lfftw3 -lrt
 LIBS += /home/fex/library/tecio64.a -lstdc++
endif


  LIBS := -L/usr/lib/ #-lfftw3 -lrt
# LIBS += /global/tecplot/lib/tecio64.a -lstdc++


ifeq ($(MACHINE), LRZ)
 LIBS := -L/usr/lib/ $(FFTW_LIB)
 ifneq ($(dbg),1)
	  LIBPARALLEL = $(TBB_SHLIB) $(TBB_SHLIB_MALLOC)
 endif
 INCLUDES := $(TBB_INC) $(FFTW_INC)
 LIBS += ../library/tecio64.a -lstdc++
endif

#-----------------------------------------------------------------------------
# Warning flags
#-----------------------------------------------------------------------------
GCCWARN_FLAGS := \
#	-W \
#	-Wall \
	-Wimplicit \
	-Wswitch \
	-Wformat \
	-Wchar-subscripts \
	-Wparentheses \
	-Wmultichar \
	-Wtrigraphs \
	-Wpointer-arith \
	-Wcast-align \
	-Wreturn-type \
#	-Wno-unused-function \
 $(SPACE)
#-----------------------------------------------------------------------------
# OS SPECIFIC LIBRARIES and COMPILER SETTINGS -- PART i
#-----------------------------------------------------------------------------
# OS Name (Linux or Darwin)
OSUPPER = $(shell uname -s 2>/dev/null | tr [:lower:] [:upper:])
OSLOWER = $(shell uname -s 2>/dev/null | tr [:upper:] [:lower:])

# Flags to detect 32-bit or 64-bit OS platform
OS_SIZE = $(shell uname -m | sed -e "s/i.86/32/" -e "s/x86_64/64/")
OS_ARCH = $(shell uname -m | sed -e "s/i386/i686/")

# These flags will override any settings
ifeq ($(i386),1)
 OS_SIZE = 32
 OS_ARCH = i686
endif

ifeq ($(x86_64),1)
 OS_SIZE = 64
 OS_ARCH = x86_64
endif

# Flags to detect either a Linux system (linux) or Mac OSX (darwin)
DARWIN = $(strip $(findstring DARWIN, $(OSUPPER)))

#-----------------------------------------------------------------------------
# CUDA SPECIFIC LIBRARIES and COMPILER SETTINGS
#-----------------------------------------------------------------------------
ifeq ($(GPU_SUPPORTED),1)
	# Location of the CUDA Toolkit binaries and libraries
	CUDA_SAMPLE	 ?= /usr/local/cuda-5.0/samples
	CUDA_PATH       ?= /usr/local/cuda-5.0
	CUDA_INC_PATH   ?= $(CUDA_PATH)/include
	CUDA_BIN_PATH   ?= $(CUDA_PATH)/bin
	ifneq ($(DARWIN),)
	CUDA_LIB_PATH  ?= $(CUDA_PATH)/lib
	else
	ifeq ($(OS_SIZE),32)
		CUDA_LIB_PATH  ?= $(CUDA_PATH)/lib
	else
		CUDA_LIB_PATH  ?= $(CUDA_PATH)/lib64
	endif
	endif

	# NVCC compiler
	NVCC	?= $(CUDA_BIN_PATH)/nvcc

	# CUDA code generation flags
	GENCODE_SM10    := -gencode arch=compute_10,code=sm_10
	GENCODE_SM13    := -gencode arch=compute_13,code=sm_13
	GENCODE_SM20    := -gencode arch=compute_20,code=sm_20
	GENCODE_SM30    := -gencode arch=compute_30,code=sm_30 -gencode arch=compute_35,code=sm_35
	GENCODE_FLAGS   :=  $(GENCODE_SM13) $(GENCODE_SM20) $(GENCODE_SM30)

	# OS-specific build flags $(GENCODE_SM10)
	ifneq ($(DARWIN),)
		LD_CUDA_FLAGS   := -Xlinker -rpath $(CUDA_LIB_PATH) -L$(CUDA_LIB_PATH) -lcudart -lcufft
	else
		LD_CUDA_FLAGS   := -L$(CUDA_LIB_PATH) -lcudart -lcufft
	endif

	# OS-architecture specific flags
	ifeq ($(OS_SIZE),32)
		NVCCFLAGS := -m32
	else
		NVCCFLAGS := -m64
	endif

	# Debug build flags
	ifeq ($(dbg),1)
		NVCCFLAGS += -g -G
	endif

	# Common includes and paths for CUDA
	CUDA_INCLUDES	:= -I$(CUDA_INC_PATH) -I$(CUDA_SAMPLE)/common/inc

	# Extra user flags
	EXTRA_NVCCFLAGS ?=
endif

# Extra user flags
CXXFLAGS   := $(GCCWARN_FLAGS) -DUNIX -std=c++0x

# OS-specific build flags
ifneq ($(DARWIN),)
#CCFLAGS   += -arch $(OS_ARCH)
CCFLAGS   += -isysroot /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/
else
  ifeq ($(OS_SIZE),32)
	 CCFLAGS   += -m32
  else
	 CCFLAGS   += -m64
  endif
endif

#-----------------------------------------------------------------------------
# PREPARE AND COMPILE:
#-----------------------------------------------------------------------------
#ifeq($(CXX), 'icpc')
#	CXXFLAGS += $(CCFLAGS) -msse4.2
#else
	CXXFLAGS += $(CCFLAGS)
#endif
# Common includes and LD_flags
INCLUDES      := $(CUDA_INCLUDES) -I. -I.. $(FLDSLVR_INC)
LDFLAGS       := $(LIBPARALLEL) $(LIBS) #-lrt $(LIBS)
ifeq ($(GPU_SUPPORTED),1)
	LDFLAGS	+=  $(LD_CUDA_FLAGS)
endif

# Location of output and obj files
OUTDATADIR	?= ./outdata
TPOUTDATADIR	?= ./tpout
OBJECTDIR 	?= ./obj

# Set up object files
 OBJECTS 	 =  $(patsubst %.cpp,$(OBJECTDIR)/%.cpp.o,$(notdir $(CCFILES)))
 OBJECTS	+=  $(patsubst %.cpp,$(OBJECTDIR)/%.fldslvr.o,$(notdir $(FLDSLVR_SRC)))
ifeq ($(GPU_SUPPORTED),1)
 OBJECTS	+=  $(patsubst %.cu,$(OBJECTDIR)/%.cu.o,$(notdir $(CUDAFILES)))
endif

# Target rules
all: directories $(EXECUTABLE)

# Link commands:

$(OBJECTDIR)/%.cpp.o : %.cpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ -c $<
$(OBJECTDIR)/%.fldslvr.o : $(FLDSLVR_DIR)/%.cpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ -c $<
$(OBJECTDIR)/%.cu.o : %.cu
	$(NVCC) $(NVCCFLAGS) $(GENCODE_FLAGS) $(INCLUDES) -o $@ -c $<

$(EXECUTABLE): directories $(OBJECTS) Makefile
	$(CXX) $(CCFLAGS) -o $(EXECUTABLE) $(OBJECTS) $(LDFLAGS)

directories:
	mkdir -p $(OBJECTDIR)
	mkdir -p $(TPOUTDATADIR)
	mkdir -p $(OUTDATADIR)

run: all
	./$(EXECUTABLE)

clean:
	rm -rf $(EXECUTABLE) $(OBJECTDIR)/* *.bin

cleandata:
	rm -rf $(OUTDATADIR)/* $(TPOUTDATADIR)/*

reset:
	rm -rf $(EXECUTABLE) $(OBJECTDIR)/* *.bin $(OBJECTDIR) $(OUTDATADIR) $(TPOUTDATADIR)
