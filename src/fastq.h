/* fastq.h - reversible FASTQ transform: non-ACGTN bases moved into the header.
 *
 * fastq-encode rewrites every record so the sequence line contains only
 * A, C, G, T and N (or A, C, G, U and N with --alphabet rna).  Every other byte (IUPAC codes R Y S W K M B D H V,
 * U, lowercase, '.', '-', anything) is removed from the sequence line
 * together with its quality character, and recorded in a tag appended to
 * the header line.  Sequence and quality lines stay equal in length.
 *
 *     @<original header> ~<entry><entry>...       (no separators)
 *     entry := <gap> group+
 *     group := ['*' <count>] <base> <qual>
 *
 *   gap    decimal number of kept (ACGTN) bases since the previous removed
 *          base (from the read start for the first entry).  Omitted when
 *          0, which can only happen for the first entry (a removed base at
 *          the read start); a tag starting with a non-digit means gap 0.
 *          No length is ever stored for a single base.
 *   base   the removed byte, written as itself except: '@' -> %t, '%' -> %p,
 *          digits, '*' and bytes outside '!'..'~' -> %XX (two hex digits)
 *   qual   its quality, one symbol, written as itself except: '@' -> %t,
 *          '%' -> %p, bytes outside '!'..'~' -> %XX (digits and '*' need no
 *          escaping because this slot always holds exactly one symbol)
 *   The tag never contains '@' or whitespace, so tools that look for '@'
 *   to find records are not affected.
 *   *count the (base, qual) pair repeats count times (count >= 2); used only
 *          when shorter than writing the pairs out
 *   Consecutive removed bases form one entry.  After a qual, a digit starts
 *   the next entry and anything else continues the current run, so no
 *   separators are needed.
 *
 * Examples (sequence / quality -> stored sequence / quality, tag):
 *     NNACRTGY / ##FFAF:F  -> NNACTG / ##FFF:   ~4RA2YF
 *     ........ACGT / !!!!!!!!IIII -> ACGT / IIII ~*8.!
 *     RYACG / 57III        -> ACG / III         ~R5Y7
 *     ACGTN                -> unchanged, no tag
 *
 * Tags-file mode (--tags FILE): headers are left untouched and the tags go
 * to a separate text file instead, for compressors that limit header length
 * (RENANO fails above about 256 characters).  The file is
 *     #genz-fastq-tags 1
 *     <skip>~<tag>          one line per tagged read; skip = number of
 *     ...                   untagged reads since the previous tagged one
 *     #records <N>          total reads, checked when decoding
 *
 * Disambiguation: fastq-decode only removes a tag that follows the LAST
 * space of a header, starts with '~' and parses completely.  If an original
 * header already ends like that, fastq-encode appends an empty tag " ~", so
 * every file round-trips byte for byte.  Line endings (LF/CRLF), a missing
 * final newline and trailing blank lines are preserved.
 */
#ifndef GENZ_FASTQ_H
#define GENZ_FASTQ_H

#include <stddef.h>
#include <stdint.h>
#include "util.h"

typedef struct {
    uint64_t records;        /* records processed */
    uint64_t tagged;         /* records that carry a tag */
    uint64_t moved_bases;    /* bases moved into tags (encode) / restored (decode) */
    uint64_t tag_bytes;      /* bytes added to (encode) / removed from (decode) headers */
} fq_stats_t;

typedef struct {
    uint64_t record;         /* 0-based record index within the chunk */
    const char *why;
} fq_error_t;

void fastq_init(void);

/* Both functions transform a buffer holding whole 4-line records (the final
 * chunk may end without a newline or with blank lines).  out is replaced.
 * Return 0 on success, -1 on malformed input (details in *err) or OOM.
 *
 * Tags-file mode: with side != NULL, fq_encode_chunk leaves headers
 * untouched and writes one line per tagged record to *side, as
 * "<record index within the chunk>~<tag>\n"; fq_decode_chunk reads the
 * same lines from side[0..side_len) and ignores tags in headers. */
/* Unless keep_case is set, letters in sequence lines are uppercased first
 * (in place, in `in`), so lowercase acgtn are kept as ACGTN and other
 * lowercase letters are removed and recorded uppercase. */
/* alpha (alphabet.h): ALPHA_DNA keeps A C G T N in the sequence, ALPHA_RNA
 * keeps A C G U N; everything else goes to the tag.  The decoder needs no
 * alphabet: tags record the removed bytes themselves. */
int fq_encode_chunk(uint8_t *in, size_t n, int keep_case, int alpha, buf_t *out, buf_t *side,
                    fq_stats_t *st, fq_error_t *err);
int fq_decode_chunk(const uint8_t *in, size_t n, buf_t *out, const uint8_t *side, size_t side_len,
                    fq_stats_t *st, fq_error_t *err);

#endif
