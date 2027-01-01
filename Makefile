# compiler
CC = gcc
MPICC = OMPI_CC=$(CC) MPICH_CC=$(CC) mpicc

# libraries
EXT = ext/install
LDLIBS = -L$(EXT)/lib -lhdf5 -lparmetis -lmetis -lGKlib -ldl -lm

# common flags
CFLAGS = -isystem $(EXT)/include -Isrc -std=c99 -g3 \
		 -Wall -Wextra -Wpedantic -Wshadow -Wwrite-strings -Wconversion \
		 -Wno-unused-parameter -Wno-unused-function -Wno-sign-conversion \
		 -Wno-discarded-qualifiers -Wno-unknown-warning-option \
		 -MMD -MP

# release flags, or debug flags with DEBUG=1
ifeq ($(DEBUG), 1)
CFLAGS += -O0 -fno-omit-frame-pointer -fsanitize=address,undefined
else
CFLAGS += -O3 -march=native -flto=auto -DNDEBUG -Wno-unused
endif

# additional profiling flags with PROFILE=1
ifeq ($(PROFILE), 1)
CFLAGS += -fno-omit-frame-pointer -fno-inline-functions
endif

# sources, objects, programs, and meshes
SRC := $(shell find src -type f -name '*.c')
RUN := $(shell find run -type f -name '*.c')
TST := $(shell find test -type f -name '*.c')
GEO := $(shell find run test -type f -name '*.geo')
OBJ := $(patsubst src/%.c, obj/%.o, $(SRC))
BIN := $(patsubst run/%.c, bin/%, $(RUN)) \
	   $(patsubst test/%.c, bin/test/%, $(TST))
MSH := $(patsubst %.geo, %.msh, $(GEO))

# targets
.PHONY: all mesh test check tidy format clean distclean FORCE

all: $(BIN) compile_commands.json

mesh: $(MSH)

test: $(filter bin/test/%, $(BIN)) | $(filter test/%, $(MSH))
	@status=0; \
	for bin in $(sort $^); do \
		printf "%-40s " "$$bin"; \
		mpirun --oversubscribe -n 8 $$bin -v > "$$bin.out" 2>&1 \
			&& echo "passed" || { echo "FAILED"; status=1; }; \
	done; \
	exit $$status

check: compile_commands.json
	@cppcheck --quiet --project=compile_commands.json --check-level=exhaustive \
		--enable=warning,style,performance,portability --error-exitcode=1 \
		--suppress=constVariable --suppress=constVariablePointer

tidy: compile_commands.json | $(EXT)/lib/libhdf5.a
	@clang-tidy --quiet --extra-arg=-UNDEBUG --warnings-as-errors='*' \
		$$(find src run test -type f -name '*.[ch]')

format:
	@clang-format -i $$(find src run test -type f -name '*.[ch]')

clean:
	@rm -rf obj bin

distclean: clean
	@bash ext/install.sh clean
	@$(RM) compile_commands.json

# build rules
obj/flags: FORCE
	@mkdir -p $(@D)
	@echo "$(CFLAGS)" | cmp -s - $@ || echo "$(CFLAGS)" > $@

obj/%.o: src/%.c Makefile obj/flags | $(EXT)/lib/libhdf5.a
	@mkdir -p $(@D)
	@echo "mpicc -c $< -o $@"
	@$(MPICC) $(CFLAGS) -c $< -o $@

bin/%: run/%.c $(OBJ)
	@mkdir -p $(@D)
	@echo "mpicc $< -o $@"
	@$(MPICC) $(CFLAGS) $< $(OBJ) $(LDLIBS) -o $@

bin/test/%: test/%.c $(OBJ)
	@mkdir -p $(@D)
	@echo "mpicc $< -o $@"
	@$(MPICC) $(CFLAGS) $< $(OBJ) $(LDLIBS) -o $@

-include $(OBJ:.o=.d) $(BIN:=.d)

%.msh: %.geo
	@gmsh -3 $< -o $@

# external libraries, only built if missing
$(EXT)/lib/libhdf5.a:
	@env -u MAKEFLAGS bash ext/install.sh

# compilation database, updated if the flags change or if files are added or removed
compile_commands.json: Makefile obj/flags $(sort $(dir $(SRC) $(RUN) $(TST)))
	@for file in $(SRC) $(RUN) $(TST); do \
		printf '{"directory": "%s", "file": "%s", "command": "%s"}\n' \
			"$(CURDIR)" "$$file" "mpicc $(CFLAGS) -c $$file"; \
	done | sed '1s/^/[/; $$!s/$$/,/; $$s/$$/]/' > $@
