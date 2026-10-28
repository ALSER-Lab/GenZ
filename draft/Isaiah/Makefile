CC = gcc
CFLAGS = -O3 -pthread

COMP_TARGET = Compression_Genome_MT
COMP_SRCS = Compression_Genome_MT.c chrom_thread.c
COMP_OBJS = $(COMP_SRCS:.c=.o)

DECOMP_TARGET = Decompression_Genome_MT
DECOMP_SRCS = Decompression_Genome_MT.c
DECOMP_OBJS = $(DECOMP_SRCS:.c=.o)

all: $(COMP_TARGET) $(DECOMP_TARGET)

$(COMP_TARGET): $(COMP_OBJS)
	$(CC) $(CFLAGS) $(COMP_OBJS) -o $(COMP_TARGET)

$(DECOMP_TARGET): $(DECOMP_OBJS)
	$(CC) $(CFLAGS) $(DECOMP_OBJS) -o $(DECOMP_TARGET)

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(COMP_OBJS) $(DECOMP_OBJS) $(COMP_TARGET) $(DECOMP_TARGET)

.PHONY: all clean
