CXX ?= g++
CC ?= gcc
CXXFLAGS ?= -std=c++11 -Wall -Wextra -pedantic -msse4.2 -O2
CFLAGS ?= -Wall -Wextra -msse4.2 -O2

HTSLIB_DIR ?= htslib-1.23
HTSLIB_LIB := $(HTSLIB_DIR)/libhts.a
HTSLIB_STATIC_MK := $(HTSLIB_DIR)/htslib_static.mk
HTSLIB_STATIC_LDFLAGS = $(shell sed -n 's/^HTSLIB_static_LDFLAGS = //p' "$(HTSLIB_STATIC_MK)" 2>/dev/null)
HTSLIB_STATIC_LIBS = $(shell sed -n 's/^HTSLIB_static_LIBS = //p' "$(HTSLIB_STATIC_MK)" 2>/dev/null)
CPPFLAGS += -I. -I$(HTSLIB_DIR)
LDFLAGS += $(HTSLIB_STATIC_LDFLAGS)
LDLIBS := $(HTSLIB_LIB) $(HTSLIB_STATIC_LIBS)

ifneq ($(strip $(CONDA_PREFIX)),)
CPPFLAGS += -I$(CONDA_PREFIX)/include
LDFLAGS += -L$(CONDA_PREFIX)/lib -Wl,-rpath,$(CONDA_PREFIX)/lib
endif

TARGET := ravel
CPP_SOURCES := ravel_main.cpp ravel_runtime.cpp process_contigs.cpp process_bam.cpp depth_regions.cpp signal_detection.cpp site_pair_analysis.cpp normal_spanning_audit.cpp clip_reference_normalization.cpp clip_insertion_audit.cpp clip_inversion_audit.cpp multi_chain_flanking_clips.cpp kthread.cpp
C_SOURCES := ktime.c
OBJECTS := $(CPP_SOURCES:.cpp=.o) $(C_SOURCES:.c=.o)
DEPS := $(OBJECTS:.o=.d)

.PHONY: all clean
all: $(TARGET)

$(HTSLIB_LIB):
	$(MAKE) -C $(HTSLIB_DIR) lib-static htslib_static.mk

$(TARGET): $(OBJECTS) $(HTSLIB_LIB)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) -o $@ $(OBJECTS) $(LDLIBS)

%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -MMD -MP -c $< -o $@

%.o: %.c
	$(CC) $(CFLAGS) $(CPPFLAGS) -MMD -MP -c $< -o $@

-include $(DEPS)

clean:
	$(RM) $(OBJECTS) $(DEPS) $(TARGET)
