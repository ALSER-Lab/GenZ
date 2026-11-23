/* fqblock.h - native FASTQ block codec for .genz archives (format version 2).
 *
 * A block is a chunk of whole 4-line FASTQ records (about one block-size
 * of bytes).  Block payload, mode FQ (2):
 *
 *   varint nreads
 *   u8     flags     bit0: every '+' line is bare "+"
 *                    bit1: every '+' line repeats the header
 *   lengths          varint nruns, (varint length, varint count)*
 *   varint headers-section length, then per read:
 *     header         coded field by field against the previous header of
 *                    the block (put_header in fqblock.c): unchanged fields
 *                    cost nothing, numeric fields store a difference
 *     plus line      only if neither flag: varint length, bytes
 *   exceptions       varint n, (varint gap, varint count, u8 base, u8 qual)*
 *                    every base that is not uppercase A/C/G/T (N, IUPAC
 *                    codes, lowercase, anything) is removed from the base
 *                    stream with its quality; gap = kept bases since the
 *                    previous removed one, over all reads of the block;
 *                    count = run of identical (base, quality) pairs
 *   qualities        varint byte length, then run-length coded qualities of
 *                    the kept bases: byte q (33..126) = one q; byte q|0x80
 *                    followed by varint r = q repeated r + 2 times
 *   bases            kept A/C/G/T (RNA archives: A/C/G/U), 2 bits each
 *                    (A=0 C=1 G=2 T|U=3), MSB first
 *
 * Mode FQ_RAW (3): the chunk stored as is.  Used when a block is not plain
 * 4-line LF FASTQ (CRLF, missing final newline, blank lines, a quality byte
 * outside 33..126, ...) or would not get smaller, so every file round-trips
 * byte for byte.
 */
#ifndef GENZ_FQBLOCK_H
#define GENZ_FQBLOCK_H

#include <stdint.h>
#include "codec.h"
#include "util.h"

#define MODE_FQ     2
#define MODE_FQ_RAW 3

typedef struct {
    buf_t a, b, c, d, e;
} fqb_scratch_t;

void fqb_init(void);
void fqb_scratch_free(fqb_scratch_t *s);

/* Encodes a chunk of whole records; sets *mode, and *reads / *bases. */
/* alpha: ALPHA_DNA or ALPHA_RNA (alphabet.h).  Bases outside A, C, G and T
 * (DNA) or U (RNA) go to the exception list with their quality. */
int fqb_encode(const uint8_t *in, size_t n, int alpha, buf_t *payload, uint8_t *mode,
               fqb_scratch_t *s, uint64_t *reads, uint64_t *bases);

int fqb_decode(const uint8_t *p, size_t plen, uint8_t mode, int alpha, uint32_t out_len, buf_t *out,
               uint32_t *out_crc,           /* NULL: no checksum (archive without --checksum) */
               fqb_scratch_t *s, block_stats_t *st, const char **why);

#endif
