CXX ?= c++
CXXFLAGS ?= -O3
# htslib 可由系统提供，也可显式指向已有的 conda 环境。
ifdef HTS_PREFIX
CPPFLAGS += -I$(HTS_PREFIX)/include
LDFLAGS += -L$(HTS_PREFIX)/lib -Wl,-rpath,$(HTS_PREFIX)/lib
endif
STRICT = -std=c++17 -Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off
rna-ends: main.cpp input.hpp bam.hpp stats.hpp events.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(STRICT) main.cpp $(LDFLAGS) -lhts -lz -pthread -o $@

