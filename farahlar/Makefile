CC = gcc
CFLAGS = -O3 -pthread

V14_SRC = compressor/final2-v14.c
V17_SRC = compressor/final-v17.c
V20_SRC = compressor/final3-V20.c
ORIGINAL_SRC = compressor/original.c
THREAD_SRC = compressor/chrom_thread.c
THREAD_HDR = compressor/chrom_thread.h
V21_SRC = compressor/Compression_Genome_MT_V21_WindowsPortable.c

.PHONY: all v14 v17 v20 original v21 clean help

all: v14 v17 v20

v14: compress_v14
v17: compress_v17
v20: compress_v20

compress_v14: $(V14_SRC)
	$(CC) $(CFLAGS) $(V14_SRC) -o $@

compress_v17: $(V17_SRC)
	$(CC) $(CFLAGS) $(V17_SRC) -o $@

compress_v20: $(V20_SRC)
	$(CC) $(CFLAGS) $(V20_SRC) -o $@

original: compress_original

compress_original: $(ORIGINAL_SRC) $(THREAD_SRC) $(THREAD_HDR)
	$(CC) $(CFLAGS) $(ORIGINAL_SRC) $(THREAD_SRC) -o $@

v21: compress_v21

compress_v21: $(V21_SRC)
	$(CC) $(CFLAGS) $(V21_SRC) -o $@

clean:
	rm -f compress_v14 compress_v17 compress_v20 compress_original compress_v21

help:
	@echo "make          Build V14, V17, and V20"
	@echo "make v14      Build V14"
	@echo "make v17      Build V17"
	@echo "make v20      Build V20"
	@echo "make original Build original compressor"
	@echo "make v21      Build V21"
	@echo "make clean    Remove compiled executables"
	@echo "make help     Show this help"
