CXX := g++
SRC_DIR := src
TEST_DIR := tests
BUILD_DIR := build

CXXFLAGS_COMMON := -std=c++17 -Wall -Wextra -I$(SRC_DIR)
CXXFLAGS_OPT := -O2
CXXFLAGS_DEBUG := -O0 -g
OPENMP_FLAG := -fopenmp

SRCS := $(SRC_DIR)/particles.cpp $(SRC_DIR)/forces.cpp $(SRC_DIR)/integrator.cpp $(SRC_DIR)/output.cpp

.PHONY: all serial parallel debug tests benchmark bonus_damping bonus_timestep clean

all: serial

serial: $(BUILD_DIR)/dem_serial

parallel: $(BUILD_DIR)/dem_parallel

debug: $(BUILD_DIR)/dem_debug

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(BUILD_DIR)/dem_serial: $(SRC_DIR)/main.cpp $(SRCS) | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS_COMMON) $(CXXFLAGS_OPT) $^ -o $@

$(BUILD_DIR)/dem_parallel: $(SRC_DIR)/main.cpp $(SRCS) | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS_COMMON) $(CXXFLAGS_OPT) $(OPENMP_FLAG) $^ -o $@

$(BUILD_DIR)/dem_debug: $(SRC_DIR)/main.cpp $(SRCS) | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS_COMMON) $(CXXFLAGS_DEBUG) $(OPENMP_FLAG) $^ -o $@

$(BUILD_DIR)/test_freefall: $(TEST_DIR)/test_freefall.cpp $(SRCS) | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS_COMMON) $(CXXFLAGS_OPT) $(OPENMP_FLAG) $^ -o $@

$(BUILD_DIR)/test_const_velocity: $(TEST_DIR)/test_const_velocity.cpp $(SRCS) | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS_COMMON) $(CXXFLAGS_OPT) $(OPENMP_FLAG) $^ -o $@

$(BUILD_DIR)/test_bounce: $(TEST_DIR)/test_bounce.cpp $(SRCS) | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS_COMMON) $(CXXFLAGS_OPT) $(OPENMP_FLAG) $^ -o $@

tests: $(BUILD_DIR)/test_freefall $(BUILD_DIR)/test_const_velocity $(BUILD_DIR)/test_bounce
	@echo "Running verification tests..."
	@$(BUILD_DIR)/test_freefall
	@$(BUILD_DIR)/test_const_velocity
	@$(BUILD_DIR)/test_bounce
	@echo "All tests passed."

benchmark: $(BUILD_DIR)/dem_serial $(BUILD_DIR)/dem_parallel
	python3 scripts/run_benchmarks.py --project_root . $(BENCH_ARGS)

clean:
	rm -rf $(BUILD_DIR)
