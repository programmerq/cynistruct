# Thin Makefile wrapper over CMake + CTest.
# Targets:
#   make build          configure (if needed) + build everything
#   make test           build + run the whole CTest suite
#   make test ARGS=<re> build + ctest -R <re>   (single name filter)
#   make configure      force a fresh cmake configure
#   make clean          remove the build tree
#   JOBS=n              compiles at once (default: one per core)
#   CMAKE_ARGS=...      extra configure flags, e.g. -DLOADPATH_WERROR=ON

BUILD_DIR := build
ARGS ?=
CMAKE_ARGS ?=
JOBS ?= $(shell getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)

.PHONY: build test configure clean

$(BUILD_DIR)/CMakeCache.txt:
	cmake -S . -B $(BUILD_DIR) -DCMAKE_BUILD_TYPE=Release $(CMAKE_ARGS)

configure:
	cmake -S . -B $(BUILD_DIR) -DCMAKE_BUILD_TYPE=Release $(CMAKE_ARGS)

build: $(BUILD_DIR)/CMakeCache.txt
	cmake --build $(BUILD_DIR) -j $(JOBS)

test: build
ifeq ($(strip $(ARGS)),)
	cd $(BUILD_DIR) && ctest --output-on-failure
else
	cd $(BUILD_DIR) && ctest --output-on-failure -R $(ARGS)
endif

clean:
	rm -rf $(BUILD_DIR)
