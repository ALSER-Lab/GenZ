/* fastq.c - FASTQ non-ACGTN -> N + header tag transform (format in fastq.h). */
#define _GNU_SOURCE
#include "fastq.h"

#include <string.h>

#include "alphabet.h"
#include "simd.h"

#define MARK     '~'
#define MAX_NUM  ((uint64_t)1 << 40)

static uint8_t KEEP[2][256];   /* per alphabet: A C G T|U N stay in the sequence */
static uint8_t ACGN[256];      /* A C G N: kept in both alphabets, never in a tag */
static uint8_t RAW_UNIT[256];  /* bytes written as themselves in a tag */
static const char HEX[] = "0123456789ABCDEF";

void fastq_init(void) {
    memset(KEEP, 0, sizeof KEEP);
    memset(ACGN, 0, sizeof ACGN);
    ACGN['A'] = ACGN['C'] = ACGN['G'] = ACGN['N'] = 1;
    for (int a = 0; a < 2; a++) {
        memcpy(KEEP[a], ACGN, sizeof ACGN);
        KEEP[a][alpha_t(a)] = 1;
    }
    memset(RAW_UNIT, 0, sizeof RAW_UNIT);
    for (int c = '!'; c <= '~'; c++) RAW_UNIT[c] = 1;
    for (int c = '0'; c <= '9'; c++) RAW_UNIT[c] = 0;
    RAW_UNIT['%'] = RAW_UNIT['*'] = RAW_UNIT['@'] = 0;
}

/* ------------------------------------------------------------- lines */

typedef struct {
    const uint8_t *p;
    size_t len;
    uint8_t eol;   /* 0 none, 1 LF, 2 CRLF */
} line_t;

static int next_line(const uint8_t **cur, const uint8_t *end, line_t *ln) {
    const uint8_t *s = *cur;
    if (s >= end) return 0;
    const uint8_t *nl = memchr(s, '\n', (size_t)(end - s));
    ln->p = s;
    if (nl) {
        ln->len = (size_t)(nl - s);
        ln->eol = 1;
        if (ln->len && nl[-1] == '\r') { ln->len--; ln->eol = 2; }
        *cur = nl + 1;
    } else {
        ln->len = (size_t)(end - s);
        ln->eol = 0;
        *cur = end;
    }
    return 1;
}

static inline uint8_t *put_eol(uint8_t *o, uint8_t eol) {
    if (eol == 2) *o++ = '\r';
    if (eol) *o++ = '\n';
    return o;
}

static inline uint8_t *put_line(uint8_t *o, const line_t *l) {
    memcpy(o, l->p, l->len);
    return put_eol(o + l->len, l->eol);
}

static int only_blank(const uint8_t *p, const uint8_t *end) {
    for (; p < end; p++)
        if (*p != '\n' && *p != '\r') return 0;
    return 1;
}

/* ------------------------------------------------------------- tag syntax */

/* Escapes: '@' never appears in a tag (FASTQ tools may use it to find
 * records), and '%' introduces escapes, so both get short forms:
 *   %t = '@'   %p = '%'   %XX = any other byte (two hex digits)
 * 't' and 'p' are not hex digits, so the forms cannot be confused. */
static inline size_t esc_len(uint8_t c) { return (c == '@' || c == '%') ? 2 : 3; }

static inline uint8_t *put_esc(uint8_t *o, uint8_t c) {
    *o++ = '%';
    if (c == '@') { *o++ = 't'; return o; }
    if (c == '%') { *o++ = 'p'; return o; }
    *o++ = (uint8_t)HEX[c >> 4];
    *o++ = (uint8_t)HEX[c & 15];
    return o;
}

/* base slot: digits, '*', '%', '@' and non-printable bytes are escaped */
static inline size_t unit_len(uint8_t c) { return RAW_UNIT[c] ? 1 : esc_len(c); }
static inline uint8_t *put_unit(uint8_t *o, uint8_t c) {
    if (RAW_UNIT[c]) { *o++ = c; return o; }
    return put_esc(o, c);
}

/* quality slot: always exactly one symbol, so digits and '*' stay raw;
 * only '%', '@' and non-printable bytes are escaped */
static inline int raw_qual(uint8_t c) { return c >= '!' && c <= '~' && c != '%' && c != '@'; }
static inline size_t qual_len(uint8_t c) { return raw_qual(c) ? 1 : esc_len(c); }
static inline uint8_t *put_qual(uint8_t *o, uint8_t c) {
    if (raw_qual(c)) { *o++ = c; return o; }
    return put_esc(o, c);
}

static inline size_t dec_len(uint64_t v) {
    size_t n = 1;
    while (v >= 10) { v /= 10; n++; }
    return n;
}

static inline uint8_t *put_dec(uint8_t *o, uint64_t v) {
    uint8_t tmp[24];
    int n = 0;
    do { tmp[n++] = (uint8_t)('0' + v % 10); v /= 10; } while (v);
    while (n) *o++ = tmp[--n];
    return o;
}

static inline int hexval(uint8_t c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    return -1;
}

/* One symbol: a raw printable byte other than '@', or an escape. */
static int get_unit(const uint8_t **pp, const uint8_t *end, uint8_t *out) {
    const uint8_t *p = *pp;
    if (p >= end) return -1;
    if (*p == '%') {
        if (end - p < 2) return -1;
        if (p[1] == 't') { *out = '@'; *pp = p + 2; return 0; }
        if (p[1] == 'p') { *out = '%'; *pp = p + 2; return 0; }
        if (end - p < 3) return -1;
        int h = hexval(p[1]), l = hexval(p[2]);
        if (h < 0 || l < 0) return -1;
        *out = (uint8_t)(h << 4 | l);
        *pp = p + 3;
        return 0;
    }
    if (*p < '!' || *p > '~' || *p == '@') return -1;
    *out = *p;
    *pp = p + 1;
    return 0;
}

static int get_dec(const uint8_t **pp, const uint8_t *end, uint64_t *out) {
    const uint8_t *p = *pp;
    uint64_t v = 0;
    int digits = 0;
    while (p < end && *p >= '0' && *p <= '9') {
        v = v * 10 + (uint64_t)(*p++ - '0');
        if (++digits > 13) return -1;
    }
    if (!digits || v > MAX_NUM) return -1;
    *pp = p;
    *out = v;
    return 0;
}

/* Walks a tag payload.  With out == NULL it only validates; otherwise it
 * rebuilds the original sequence and quality from the stored (filtered)
 * ones.  Returns the number of removed bases, or -1 if the payload is
 * malformed or does not fit the read.  Grammar (no separators):
 *   payload := [group+] entry*        (leading groups: gap 0, i.e. at read start)
 *   entry   := <gap> group+
 *   group   := ['*' <count>] <base> <qual>
 * A group ends after exactly one qual unit; a following digit starts a new
 * entry, anything else another group of the same run. */
typedef struct {
    const uint8_t *s, *q;      /* stored sequence / quality */
    size_t len;                /* stored length */
    uint8_t *so, *qo;          /* rebuilt sequence / quality */
} rebuild_t;

static int64_t tag_walk(const uint8_t *p, const uint8_t *end, rebuild_t *rb) {
    uint64_t removed = 0;
    size_t si = 0;
    int first = 1;
    while (p < end) {
        uint64_t gap = 0;
        /* only the first entry may omit its gap (meaning 0); later entries
         * always start with a digit because the loop below stops there */
        if (!(first && !(*p >= '0' && *p <= '9')) && get_dec(&p, end, &gap)) return -1;
        first = 0;
        if (rb) {
            if (gap > rb->len - si) return -1;
            memcpy(rb->so, rb->s + si, gap); rb->so += gap;
            memcpy(rb->qo, rb->q + si, gap); rb->qo += gap;
            si += gap;
        }
        do {
            uint64_t count = 1;
            uint8_t base, qual;
            if (*p == '*') {
                p++;
                if (get_dec(&p, end, &count) || count < 2) return -1;
            }
            if (get_unit(&p, end, &base) || ACGN[base]) return -1;
            if (get_unit(&p, end, &qual)) return -1;
            removed += count;
            if (removed > MAX_NUM) return -1;
            if (rb) {
                memset(rb->so, base, count); rb->so += count;
                memset(rb->qo, qual, count); rb->qo += count;
            }
        } while (p < end && !(*p >= '0' && *p <= '9'));
    }
    if (rb) {
        memcpy(rb->so, rb->s + si, rb->len - si); rb->so += rb->len - si;
        memcpy(rb->qo, rb->q + si, rb->len - si); rb->qo += rb->len - si;
    }
    return (int64_t)removed;
}

/* Offset of the tag's space if the header ends with " ~<valid payload>",
 * else (size_t)-1.  Encoder and decoder both use exactly this test. */
static size_t find_tag(const uint8_t *h, size_t n, uint64_t *removed) {
    const uint8_t *sp = memrchr(h, ' ', n);
    if (!sp) return (size_t)-1;
    size_t k = (size_t)(sp - h);
    if (k + 1 >= n || h[k + 1] != MARK) return (size_t)-1;
    int64_t r = tag_walk(h + k + 2, h + n, NULL);
    if (r < 0) return (size_t)-1;
    if (removed) *removed = (uint64_t)r;
    return k;
}

/* ------------------------------------------------------------- encode */

#define FAIL(rec, msg) do { err->record = (rec); err->why = (msg); return -1; } while (0)

static int read_record(const uint8_t **cur, const uint8_t *end, line_t L[4], uint64_t rec,
                       fq_error_t *err) {
    for (int i = 1; i < 4; i++)
        if (!next_line(cur, end, &L[i])) FAIL(rec, "truncated record (expected 4 lines)");
    if (L[2].len == 0 || L[2].p[0] != '+') FAIL(rec, "third line does not start with '+'");
    if (L[1].len != L[3].len) FAIL(rec, "sequence and quality lengths differ");
    return 0;
}

/* Writes `count` identical (base, qual) groups in the shortest form. */
static uint8_t *put_groups(uint8_t *o, uint8_t base, uint8_t qual, uint64_t count) {
    size_t pair = unit_len(base) + qual_len(qual);
    if (count > 1 && 1 + dec_len(count) < (count - 1) * pair) {
        *o++ = '*';
        o = put_dec(o, count);
        count = 1;
    }
    for (uint64_t k = 0; k < count; k++) {
        o = put_unit(o, base);
        o = put_qual(o, qual);
    }
    return o;
}

int fq_encode_chunk(uint8_t *in, size_t n, int keep_case, int alpha, buf_t *out, buf_t *side,
                    fq_stats_t *st, fq_error_t *err) {
    const uint8_t *KEEPa = KEEP[alpha];
    const uint8_t *cur = in, *end = in + n;
    out->len = 0;
    if (buf_reserve(out, n + n / 32 + 64)) FAIL(0, "out of memory");
    memset(st, 0, sizeof *st);
    if (side) side->len = 0;

    for (uint64_t rec = 0;; rec++) {
        line_t L[4];
        const uint8_t *rec_start = cur;
        if (!next_line(&cur, end, &L[0])) break;
        if (L[0].len == 0 && only_blank(rec_start, end)) {   /* trailing blank lines */
            if (buf_put(out, rec_start, (size_t)(end - rec_start))) FAIL(rec, "out of memory");
            break;
        }
        if (L[0].p[0] != '@') FAIL(rec, "header line does not start with '@'");
        if (read_record(&cur, end, L, rec, err)) return -1;
        if (!keep_case) upcase((uint8_t *)L[1].p, L[1].len);

        const uint8_t *s = L[1].p, *q = L[3].p;
        const size_t len = L[1].len;
        /* constant argument per branch, so the scan compiles for 'T' or 'U' */
        size_t first = alpha == ALPHA_RNA ? keep_prefix(s, len, 'U') : keep_prefix(s, len, 'T');

        /* exact bound: each removed base costs at most gap digits (13) plus an
         * escaped base and quality (3 + 3); count them instead of assuming
         * the whole read, so a 2 Mbp read does not reserve tens of MB */
        size_t removed = 0;
        for (size_t i = first; i < len; i++) removed += !KEEPa[s[i]];
        size_t need = (size_t)(cur - rec_start) + 2 + removed * 19;
        if (buf_reserve(out, need)) FAIL(rec, "out of memory");
        uint8_t *o = out->p + out->len;
        memcpy(o, L[0].p, L[0].len);
        o += L[0].len;

        if (first == len) {                     /* nothing to remove: copy through */
            if (!side && find_tag(L[0].p, L[0].len, NULL) != (size_t)-1) {
                *o++ = ' '; *o++ = MARK;
                st->tagged++; st->tag_bytes += 2;
            }
            o = put_eol(o, L[0].eol);
            o = put_line(o, &L[1]);
            o = put_line(o, &L[2]);
            o = put_line(o, &L[3]);
        } else {
            uint8_t *tag_start = o;
            *o++ = ' ';
            *o++ = MARK;
            uint64_t gap = first;
            for (size_t i = first; i < len;) {
                if (KEEPa[s[i]]) { gap++; i++; continue; }
                if (gap) o = put_dec(o, gap);   /* start of a run; gap 0 only possible first */
                gap = 0;
                while (i < len && !KEEPa[s[i]]) {
                    size_t j = i + 1;
                    while (j < len && s[j] == s[i] && q[j] == q[i]) j++;
                    o = put_groups(o, s[i], q[i], j - i);
                    st->moved_bases += j - i;
                    i = j;
                }
            }
            st->tag_bytes += (uint64_t)(o - tag_start);
            if (side) {                         /* tags file: "<record>~<tag>\n" */
                size_t tl = (size_t)(o - tag_start) - 2;
                size_t off = (size_t)(tag_start - out->p);
                if (buf_reserve(side, tl + 24)) FAIL(rec, "out of memory");
                uint8_t *sp = put_dec(side->p + side->len, rec);
                *sp++ = MARK;
                memcpy(sp, out->p + off + 2, tl);
                sp += tl;
                *sp++ = '\n';
                side->len = (size_t)(sp - side->p);
                o = tag_start;                  /* header stays as it was */
            }
            o = put_eol(o, L[0].eol);
            memcpy(o, s, first);
            o += first;
            for (size_t i = first; i < len; i++) if (KEEPa[s[i]]) *o++ = s[i];
            o = put_eol(o, L[1].eol);
            o = put_line(o, &L[2]);
            memcpy(o, q, first);
            o += first;
            for (size_t i = first; i < len; i++) if (KEEPa[s[i]]) *o++ = q[i];
            o = put_eol(o, L[3].eol);
            st->tagged++;
        }
        out->len = (size_t)(o - out->p);
        st->records++;
    }
    return 0;
}

/* ------------------------------------------------------------- decode */

/* Next entry of a chunk's tag list ("<record>~<tag>\n"); returns 0 at end. */
static int side_next(const uint8_t **sp, const uint8_t *send, uint64_t *rec,
                     const uint8_t **tp, const uint8_t **tend) {
    if (*sp >= send) return 0;
    const uint8_t *p = *sp;
    if (get_dec(&p, send, rec) || p >= send || *p != MARK) return -1;
    p++;
    const uint8_t *nl = memchr(p, '\n', (size_t)(send - p));
    if (!nl) return -1;
    *tp = p;
    *tend = nl;
    *sp = nl + 1;
    return 1;
}

int fq_decode_chunk(const uint8_t *in, size_t n, buf_t *out, const uint8_t *side, size_t side_len,
                    fq_stats_t *st, fq_error_t *err) {
    const uint8_t *cur = in, *end = in + n;
    out->len = 0;
    if (buf_reserve(out, n + n / 8 + 64)) FAIL(0, "out of memory");
    memset(st, 0, sizeof *st);
    const uint8_t *sp = side, *send = side ? side + side_len : NULL;
    uint64_t side_rec = 0;
    const uint8_t *stp = NULL, *stend = NULL;
    int side_have = 0;
    if (side && (side_have = side_next(&sp, send, &side_rec, &stp, &stend)) < 0)
        FAIL(0, "malformed line in tags file");

    uint64_t rec = 0;
    for (;; rec++) {
        line_t L[4];
        const uint8_t *rec_start = cur;
        if (!next_line(&cur, end, &L[0])) break;
        if (L[0].len == 0 && only_blank(rec_start, end)) {
            if (buf_put(out, rec_start, (size_t)(end - rec_start))) FAIL(rec, "out of memory");
            break;
        }
        if (L[0].p[0] != '@') FAIL(rec, "header line does not start with '@'");
        if (read_record(&cur, end, L, rec, err)) return -1;

        uint64_t removed = 0;
        size_t tag;
        const uint8_t *tp = NULL, *tend = NULL;
        if (side) {                             /* tag from the tags file; header untouched */
            tag = (size_t)-1;
            if (side_have && side_rec < rec) FAIL(rec, "tags file does not match this FASTQ file");
            if (side_have && side_rec == rec) {
                int64_t r = tag_walk(stp, stend, NULL);
                if (r < 0) FAIL(rec, "malformed tag in tags file");
                removed = (uint64_t)r;
                tag = L[0].len;
                tp = stp; tend = stend;
                if ((side_have = side_next(&sp, send, &side_rec, &stp, &stend)) < 0)
                    FAIL(rec, "malformed line in tags file");
            }
        } else {
            tag = find_tag(L[0].p, L[0].len, &removed);
            if (tag != (size_t)-1) { tp = L[0].p + tag + 2; tend = L[0].p + L[0].len; }
        }
        size_t rec_len = (size_t)(cur - rec_start);
        if (tag == (size_t)-1) {                /* untouched record */
            if (buf_put(out, rec_start, rec_len)) FAIL(rec, "out of memory");
            st->records++;
            continue;
        }
        if (buf_reserve(out, rec_len + 2 * (size_t)removed)) FAIL(rec, "out of memory");
        uint8_t *o = out->p + out->len;
        memcpy(o, L[0].p, tag);
        o = put_eol(o + tag, L[0].eol);

        const size_t orig = L[1].len + (size_t)removed;
        uint8_t *seq = o;
        uint8_t *qual = seq + orig + L[1].eol + L[2].len + L[2].eol;
        rebuild_t rb = {L[1].p, L[3].p, L[1].len, seq, qual};
        if (tag_walk(tp, tend, &rb) < 0)
            FAIL(rec, "tag positions do not fit the read");
        o = put_eol(seq + orig, L[1].eol);
        memcpy(o, L[2].p, L[2].len);
        o = put_eol(o + L[2].len, L[2].eol);
        o = put_eol(qual + orig, L[3].eol);
        out->len = (size_t)(o - out->p);
        st->records++;
        st->moved_bases += removed;
        st->tag_bytes += side ? (uint64_t)(tend - tp) + 2 : L[0].len - tag;
        if (removed) st->tagged++;
    }
    if (side_have) FAIL(rec, "tags file has entries for reads that are not in this FASTQ file");
    return 0;
}
