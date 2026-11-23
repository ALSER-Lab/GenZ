/* codec.h - encode/decode one independent block. Thread-safe after codec_init(). */
#ifndef GENZ_CODEC_H
#define GENZ_CODEC_H

#include <stdint.h>
#include "util.h"

typedef struct {
    uint32_t delta;   /* residues since previous event */
    uint32_t count;   /* breaks: repeat count; headers: 1 */
    uint32_t hoff;    /* headers: offset into block_src_t.hdr */
    uint32_t hlen;    /* headers: length (without terminator) */
    uint8_t kind;     /* EOL_* | EV_HEADER */
} event_t;

typedef struct {
    buf_t res;              /* residue bytes */
    event_t *ev;
    size_t nev, evcap;
    buf_t hdr;              /* header line bytes */
    uint64_t out_len;       /* original bytes represented by this block */
    uint64_t records;       /* header lines in this block */
    uint32_t last_ev_pos;   /* reader state: residue offset of last event */
} block_src_t;

typedef struct {
    buf_t a, b, c, d;
} codec_scratch_t;

typedef struct {
    uint64_t residues;
    uint64_t records;
} block_stats_t;

void codec_init(void);
size_t codec_crc_strip(void);
void codec_scratch_free(codec_scratch_t *s);

/* Returns 0 on success, -1 on out-of-memory / internal inconsistency. */
/* alpha: ALPHA_DNA or ALPHA_RNA (alphabet.h) - which letter packs as code 3 */
int encode_block(const block_src_t *src, int alpha, buf_t *payload, uint8_t *mode,
                 uint32_t *out_crc, codec_scratch_t *s);

/* Decodes into out (replacing its contents). Returns 0 on success or a
 * negative value with a static description in *why. */
/* out_crc may be NULL (encode_block, decode_block): no checksum is computed,
 * for archives written without --checksum. */
int decode_block(const uint8_t *payload, size_t plen, uint8_t mode, int alpha, uint32_t out_len,
                 buf_t *out, uint32_t *out_crc, codec_scratch_t *s, block_stats_t *st, const char **why);

#endif
