/* fasta_text.h - reversible FASTA transform: ACGTN-only sequence, tag in header.
 *
 * fasta-encode rewrites every record so its sequence lines contain only
 * A, C, G, T and N (A, C, G, U and N with --alphabet rna):
 *   - lowercase a c g t n are uppercased; their stretches are recorded
 *   - every other byte (IUPAC R Y S W K M B D H V, U, other lowercase
 *     letters, '-', '*', '.', a lone CR, ...) is removed and recorded
 *   - the original line layout is recorded, and the encoded sequence is
 *     re-wrapped (at the original width, or as one line), so fasta-decode
 *     restores the exact layout however a compressor re-wraps the lines
 *
 *     ><original header> ~<layout>[~<removed>[~<lowercase>]]
 *
 * Empty trailing sections are omitted; an empty <removed> followed by a
 * <lowercase> section is written as "~~".  No section contains '~', space,
 * '>' or '@'.  A record whose sequence is one LF-terminated line (or empty)
 * of uppercase ACGTN, with an LF-terminated header, gets no tag.
 *
 * layout    := ['r'] ['n'] ['e'] ( 'w' <width> | (<len> <count>)* )
 *   r        header and lines end in CRLF (in the pair form: the header)
 *   n        the last line has no terminator (end of file)
 *   e        the header has no terminator (end of file, no sequence)
 *   w<width> lines of <width> bytes, the last one 1..<width> bytes
 *   pairs    explicit line list: <len> in digits, then the number of lines
 *            of that length in letters a-j (LF) or A-J (CRLF) for 0-9
 *   empty    the whole sequence on one line (or no line if it is empty)
 *   Lengths count ORIGINAL bytes (including bytes that were removed).
 *
 * removed   := [group+] (<gap> group+)*        group := ['*' <count>] <base>
 *   gap      decimal number of kept bases since the previous removed byte
 *            (line breaks are not counted); omitted when 0 (first only)
 *   base     the removed byte; written as itself except '%' -> %p,
 *            '>' -> %g, '@' -> %t, and digits, '*', '~' and bytes outside
 *            '!'..'~' -> %XX.  Consecutive removed bytes share one gap;
 *            after a base, a digit starts the next entry.
 *   *count   the same byte repeated count times (only when shorter)
 *
 * lowercase := [<len>] (<gap> <len>)*
 *   stretches of lowercase kept bases; gap in digits 0-9, len in letters
 *   a-j meaning 0-9; the first gap is omitted when 0.
 *
 * Example:
 *   >chr1                         >chr1 ~w22~16RY8U-%2A~4e4h
 *   ACGTacgtNNNNnnnnRYacgT   ->   ACGTACGTNNNNNNNNACGTGG
 *   GGCCU-*                       CC
 *
 * Tags-file mode (--tags FILE): headers are left untouched and the tags go
 * to a separate text file, for compressors that limit header length:
 *     #genz-fasta-tags 1
 *     <skip>~<tag>          one line per tagged record; skip = number of
 *     ...                   untagged records since the previous tagged one
 *     #records <N>          total records, checked when decoding
 *
 * A tag is recognised only after the LAST space of a header, starting with
 * '~' and parsing completely; an original header that already ends like
 * that gets an empty " ~" appended.  Data before the first header is
 * passed through unchanged.
 */
#ifndef GENZ_FASTA_TEXT_H
#define GENZ_FASTA_TEXT_H

#include <stddef.h>
#include <stdint.h>
#include "util.h"

typedef struct {
    uint64_t records, tagged, removed, lower_runs, tag_bytes;
    int preamble;            /* data before the first header was passed through */
} fa_stats_t;

typedef struct {
    uint64_t record;         /* 0-based record index within the chunk */
    const char *why;
} fa_error_t;

typedef struct {
    buf_t a, b, c;           /* reusable buffers */
} fa_scratch_t;

void fasta_text_init(void);
void fa_scratch_free(fa_scratch_t *s);

/* Transform a buffer of whole records (the first chunk may begin with data
 * before the first header).  out is replaced.  Return 0 on success, -1 on
 * malformed input (details in *err) or out of memory. */
/* Tags-file mode: with side != NULL, fa_encode_chunk leaves headers
 * untouched and writes one line per tagged record to *side, as
 * "<record index within the chunk>~<tag>\n"; fa_decode_chunk reads the same
 * lines from side[0..side_len) and ignores tags in headers. */
/* Unless keep_case is set, letters in sequence lines are uppercased first
 * (in place, in `in`): lowercase acgtn become ACGTN and no lowercase section
 * is written; other lowercase letters are removed and recorded uppercase. */
/* alpha (alphabet.h): ALPHA_DNA keeps A C G T N, ALPHA_RNA keeps A C G U N. */
int fa_encode_chunk(uint8_t *in, size_t n, int keep_case, int alpha, buf_t *out, buf_t *side, fa_scratch_t *s,
                    fa_stats_t *st, fa_error_t *err);
int fa_decode_chunk(const uint8_t *in, size_t n, buf_t *out, const uint8_t *side, size_t side_len,
                    fa_scratch_t *s, fa_stats_t *st, fa_error_t *err);

#endif
