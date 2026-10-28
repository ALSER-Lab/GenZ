# genz - lossless multithreaded FASTA compressor
CC      ?= cc
CFLAGS  ?= -O3 -g
WARN    := -std=c11 -Wall -Wextra -Wshadow -Wconversion -Wno-sign-conversion -Werror=implicit-function-declaration
LDLIBS  := -lpthread
PREFIX  ?= /usr/local
VERSION := 1.0.0

# Align hot loops: measured to keep timings stable (the default layout made
# some FASTQ paths 4-6% slower depending on where loops happened to land).
# Only used when the compiler accepts the flags.
ALIGN   := $(shell $(CC) -falign-loops=64 -falign-jumps=32 -Werror -fsyntax-only -x c /dev/null 2>/dev/null && echo -falign-loops=64 -falign-jumps=32)

SRC := src/main.c src/codec.c src/fqblock.c src/fastq.c src/fasta_text.c src/pipeline.c src/crc32.c src/util.c
HDR := $(wildcard src/*.h)

all: genz

genz: $(SRC) $(HDR)
	$(CC) $(WARN) $(CFLAGS) $(ALIGN) -DGENZ_PROG_VERSION='"$(VERSION)"' -o $@ $(SRC) $(LDLIBS)

asan: $(SRC) $(HDR)
	$(CC) $(WARN) -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -o genz-asan $(SRC) $(LDLIBS)

tsan: $(SRC) $(HDR)
	$(CC) $(WARN) -O1 -g -fsanitize=thread -o genz-tsan $(SRC) $(LDLIBS)

test: genz
	./tests/run_tests.sh ./genz

check: test asan tsan
	./tests/run_tests.sh ./genz-asan
	TSAN_OPTIONS=halt_on_error=1 ./tests/run_tests.sh ./genz-tsan

bench: genz
	python3 tests/gen_bench_data.py tests/tmp/bench
	python3 tests/benchmark.py tests/tmp/bench/genome.fa tests/tmp/bench/novaseq.fq tests/tmp/bench/ont.fq

install: genz
	install -d $(DESTDIR)$(PREFIX)/bin $(DESTDIR)$(PREFIX)/share/man/man1
	install -m 755 genz $(DESTDIR)$(PREFIX)/bin/genz
	install -m 644 doc/genz.1 $(DESTDIR)$(PREFIX)/share/man/man1/genz.1

uninstall:
	rm -f $(DESTDIR)$(PREFIX)/bin/genz $(DESTDIR)$(PREFIX)/share/man/man1/genz.1

clean:
	rm -f genz genz-asan genz-tsan
	rm -rf tests/tmp

.PHONY: all asan tsan test check bench install uninstall clean
