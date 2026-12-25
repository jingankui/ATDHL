CXX ?= g++
CXXFLAGS ?= -O2 -DNDEBUG
B := ATDHL-BaseIndex
F := ATDHL-FullIndex
E := experiments
flags := $(CXXFLAGS) -std=c++17 -fopenmp -I$(B)/include -I$(F)/src -Iquery
base := build/base.o build/parallel_ch.o
core := $(base) build/full_index.o build/no_legacy.o
programs := ATDHL_BaseIndex ATDHL_FullIndex ATDHL_Partition_Adapter ATDHL_CH_Standalone ATDHL_SPoCH_Bridge distance_b fixed_l8 streams profiles fls ablation e2_q3
all: $(addprefix build/,$(programs))
build:
	mkdir -p build
vpath %.cpp $(B)/src:$(F)/src:query
build/%.o: %.cpp | build
	$(CXX) $(flags) -MMD -c $< -o $@
build/l8.o build/fls.o: build/%.o: query/%/knn_query.cpp | build
	$(CXX) $(flags) -Iquery/$* -MMD -c $< -o $@
build/ATDHL_BaseIndex: $(B)/src/main.cpp $(core)
build/ATDHL_FullIndex: $(F)/src/main.cpp $(core)
build/ATDHL_Partition_Adapter: $(F)/partitioners/partition_adapter.cpp $(core)
build/ATDHL_CH_Standalone: $(F)/src/ch_standalone.cpp $(core)
build/ATDHL_SPoCH_Bridge: ATDHL-SPoCH-Bridge/src/main.cpp $(core)
build/distance_b: $(E)/ExperimentB_v3/experiment_b.cpp $(base) $(F)/src/full_index.cpp
build/fixed_l8: $(E)/ATDHL_OPT6/src/benchmark.cpp
build/streams: $(E)/E1_Query/src/dynamic.cpp
build/profiles: $(E)/E1_D4/src/dynamic.cpp
build/fls: $(E)/FLS_D4/src/dynamic.cpp
build/ablation: $(E)/OPT7/src/dynamic.cpp
build/e2_q3: $(E)/E2_FLS_Q3/src/dynamic.cpp
build/fixed_l8 build/streams build/profiles: $(core) build/l8.o
build/fixed_l8 build/streams build/profiles: engine=l8
build/fls build/ablation build/e2_q3: $(core) build/fls.o
build/fls build/ablation build/e2_q3: engine=fls
$(addprefix build/,$(programs)): Makefile $(wildcard query/*.hpp query/*/*.hpp)
	$(CXX) $(flags) $(if $(engine),-Iquery/$(engine)) $(firstword $(filter %.cpp,$^)) $(filter %.o,$^) -o $@
-include build/*.d
