/* fasta_text.c - FASTA ACGTN-only transform (format in fasta_text.h). */
#define _GNU_SOURCE
#include "fasta_text.h"

#include <stdlib.h>
#include <string.h>

#include "alphabet.h"
#include "simd.h"

#define MARK     '~'
#define MAX_NUM  ((uint64_t)1 << 40)

enum { C_UP, C_LOW, C_LF, C_CR, C_OTHER };
static uint8_t CLS[2][256];     /* sequence byte classes, per alphabet (T or U) */
static uint8_t NEVER_REMOVED[256]; /* A C G N, any case, and LF: never in a tag */
static uint8_t RAW_BASE[256];   /* removed bytes written as themselves */
static const char HEX[] = "0123456789ABCDEF";

void fasta_text_init(void) {
    memset(CLS, C_OTHER, sizeof CLS);
    for (int a = 0; a < 2; a++) {
        for (const char *p = "ACGN"; *p; p++) {
            CLS[a][(uint8_t)*p] = C_UP;
            CLS[a][(uint8_t)(*p | 0x20)] = C_LOW;
        }
        CLS[a][alpha_t(a)] = C_UP;
        CLS[a][alpha_t(a) | 0x20] = C_LOW;
        CLS[a]['\n'] = C_LF;
        CLS[a]['\r'] = C_CR;
    }
    memset(NEVER_REMOVED, 0, sizeof NEVER_REMOVED);
    for (const char *p = "ACGNacgn\n"; *p; p++) NEVER_REMOVED[(uint8_t)*p] = 1;
    memset(RAW_BASE, 0, sizeof RAW_BASE);
    for (int c = '!'; c <= '~'; c++) RAW_BASE[c] = 1;
    for (int c = '0'; c <= '9'; c++) RAW_BASE[c] = 0;
    RAW_BASE['%'] = RAW_BASE['*'] = RAW_BASE['~'] = RAW_BASE['>'] = RAW_BASE['@'] = 0;
}

void fa_scratch_free(fa_scratch_t *s) {
    buf_free(&s->a); buf_free(&s->b); buf_free(&s->c);
}

/* ------------------------------------------------------------- numbers */

static inline int is_digit(uint8_t c) { return c >= '0' && c <= '9'; }
static inline int is_lenl(uint8_t c) { return c >= 'a' && c <= 'j'; }
static inline int is_lenu(uint8_t c) { return c >= 'A' && c <= 'J'; }

static inline size_t dec_len(uint64_t v) {
    size_t n = 1;
    while (v >= 10) { v /= 10; n++; }
    return n;
}

/* decimal written with symbols base+0 .. base+9 ('0', 'a' or 'A') */
static inline uint8_t *put_num(uint8_t *o, uint64_t v, uint8_t base) {
    uint8_t tmp[24];
    int n = 0;
    do { tmp[n++] = (uint8_t)(base + v % 10); v /= 10; } while (v);
    while (n) *o++ = tmp[--n];
    return o;
}

static int get_num(const uint8_t **pp, const uint8_t *end, uint8_t base, uint64_t *out) {
    const uint8_t *p = *pp;
    uint64_t v = 0;
    int digits = 0;
    while (p < end && *p >= base && *p <= base + 9) {
        v = v * 10 + (uint64_t)(*p++ - base);
        if (++digits > 13) return -1;
    }
    if (!digits || v > MAX_NUM) return -1;
    *pp = p;
    *out = v;
    return 0;
}

static int buf_num(buf_t *t, uint64_t v, uint8_t base) {
    if (buf_reserve(t, 24)) return -1;
    t->len = (size_t)(put_num(t->p + t->len, v, base) - t->p);
    return 0;
}

static int buf_byte(buf_t *t, uint8_t c) { return buf_put(t, &c, 1); }

/* ------------------------------------------------------------- base escapes */

static inline size_t base_len(uint8_t c) {
    if (RAW_BASE[c]) return 1;
    return (c == '%' || c == '>' || c == '@') ? 2 : 3;
}

static inline uint8_t *put_base(uint8_t *o, uint8_t c) {
    if (RAW_BASE[c]) { *o++ = c; return o; }
    *o++ = '%';
    if (c == '%') { *o++ = 'p'; return o; }
    if (c == '>') { *o++ = 'g'; return o; }
    if (c == '@') { *o++ = 't'; return o; }
    *o++ = (uint8_t)HEX[c >> 4];
    *o++ = (uint8_t)HEX[c & 15];
    return o;
}

static inline int hexval(uint8_t c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    return -1;
}

static int get_base(const uint8_t **pp, const uint8_t *end, uint8_t *out) {
    const uint8_t *p = *pp;
    if (p >= end) return -1;
    if (*p == '%') {
        if (end - p < 2) return -1;
        if (p[1] == 'p') { *out = '%'; *pp = p + 2; return 0; }
        if (p[1] == 'g') { *out = '>'; *pp = p + 2; return 0; }
        if (p[1] == 't') { *out = '@'; *pp = p + 2; return 0; }
        if (end - p < 3) return -1;
        int h = hexval(p[1]), l = hexval(p[2]);
        if (h < 0 || l < 0) return -1;
        *out = (uint8_t)(h << 4 | l);
        *pp = p + 3;
        return 0;
    }
    if (!RAW_BASE[*p]) return -1;
    *out = *p;
    *pp = p + 1;
    return 0;
}

/* ------------------------------------------------------------- tag sections */

enum { FORM_ONE, FORM_WIDTH, FORM_PAIRS };

typedef struct {
    int crlf, noeol_last, noeol_header, form;
    uint64_t width;
    const uint8_t *pp, *pe;  /* pairs text */
} layout_t;

typedef struct {
    layout_t L;
    const uint8_t *rp, *re;  /* removed section */
    const uint8_t *cp, *ce;  /* lowercase section */
    uint64_t removed;        /* total removed bytes */
} tag_t;

/* Parses the layout section up to '~' or end. */
static int parse_layout(const uint8_t **pp, const uint8_t *end, layout_t *L) {
    const uint8_t *p = *pp;
    memset(L, 0, sizeof *L);
    if (p < end && *p == 'r') { L->crlf = 1; p++; }
    if (p < end && *p == 'n') { L->noeol_last = 1; p++; }
    if (p < end && *p == 'e') { L->noeol_header = 1; p++; }
    if (p < end && *p == 'w') {
        p++;
        L->form = FORM_WIDTH;
        if (get_num(&p, end, '0', &L->width) || L->width == 0) return -1;
    } else if (p < end && is_digit(*p)) {
        L->form = FORM_PAIRS;
        L->pp = p;
        while (p < end && is_digit(*p)) {
            uint64_t len, cnt;
            if (get_num(&p, end, '0', &len)) return -1;
            if (p >= end) return -1;
            if (get_num(&p, end, is_lenu(*p) ? 'A' : 'a', &cnt) || cnt == 0) return -1;
        }
        L->pe = p;
    } else {
        L->form = FORM_ONE;
    }
    if (p < end && *p != MARK) return -1;
    *pp = p;
    return 0;
}

/* Removed section walker.  Validates when out == NULL; otherwise rebuilds
 * the full sequence from the kept bases S[0..n) into *out. */
static int removed_walk(const uint8_t *p, const uint8_t *end, uint64_t *removed,
                        const uint8_t *S, size_t n, uint8_t **out) {
    uint64_t total = 0;
    size_t si = 0;
    int first = 1;
    while (p < end) {
        uint64_t gap = 0;
        if (!(first && !is_digit(*p)) && get_num(&p, end, '0', &gap)) return -1;
        first = 0;
        if (out) {
            if (gap > n - si) return -1;
            if (gap) memcpy(*out, S + si, gap);
            *out += gap;
            si += gap;
        }
        do {
            uint64_t count = 1;
            uint8_t b;
            if (p < end && *p == '*') {
                p++;
                if (get_num(&p, end, '0', &count) || count < 2) return -1;
            }
            if (get_base(&p, end, &b)) return -1;
            if (NEVER_REMOVED[b]) return -1;
            total += count;
            if (total > MAX_NUM) return -1;
            if (out) { memset(*out, b, count); *out += count; }
        } while (p < end && !is_digit(*p));
    }
    if (out && n > si) { memcpy(*out, S + si, n - si); *out += n - si; }
    if (removed) *removed = total;
    return 0;
}

/* Lowercase section walker.  Validates when S == NULL; otherwise lowercases
 * the listed stretches of the kept bases S[0..n). */
static int case_walk(const uint8_t *p, const uint8_t *end, uint8_t *S, size_t n, uint64_t *runs) {
    uint64_t pos = 0, r = 0;
    int first = 1;
    while (p < end) {
        uint64_t gap = 0, len;
        if (!(first && is_lenl(*p)) && get_num(&p, end, '0', &gap)) return -1;
        first = 0;
        if (get_num(&p, end, 'a', &len) || len == 0) return -1;
        r++;
        if (S) {
            if (gap > n - pos || len > n - pos - gap) return -1;
            pos += gap;
            for (uint64_t k = pos; k < pos + len; k++)
                if ((uint8_t)(S[k] - 'A') < 26) S[k] |= 0x20;
            pos += len;
        }
    }
    if (runs) *runs = r;
    return 0;
}

/* Parses and validates a tag payload (the text after " ~"). */
static int parse_payload(const uint8_t *p, const uint8_t *end, tag_t *t) {
    tag_t tt;
    memset(&tt, 0, sizeof tt);
    if (parse_layout(&p, end, &tt.L)) return -1;
    tt.rp = tt.re = tt.cp = tt.ce = end;
    if (p < end) {                          /* "~<removed>" */
        p++;
        tt.rp = p;
        const uint8_t *q = memchr(p, MARK, (size_t)(end - p));
        tt.re = q ? q : end;
        if (q) {                            /* "~<lowercase>" */
            tt.cp = q + 1;
            tt.ce = end;
            if (tt.cp == end) return -1;                  /* empty trailing section */
        } else if (tt.rp == tt.re) {
            return -1;                                    /* empty trailing section */
        }
    }
    if (removed_walk(tt.rp, tt.re, &tt.removed, NULL, 0, NULL)) return -1;
    if (case_walk(tt.cp, tt.ce, NULL, 0, NULL)) return -1;
    if (t) *t = tt;
    return 0;
}

/* Offset of the tag's space if the header ends with a valid tag, else -1.
 * Encoder and decoder both use exactly this test. */
static size_t find_tag(const uint8_t *h, size_t n, tag_t *t) {
    const uint8_t *sp = memrchr(h, ' ', n);
    if (!sp) return (size_t)-1;
    size_t k = (size_t)(sp - h);
    if (k + 1 >= n || h[k + 1] != MARK) return (size_t)-1;
    return parse_payload(h + k + 2, h + n, t) ? (size_t)-1 : k;
}

/* Next entry of a chunk's tag list ("<record>~<tag>\n"); returns 0 at end. */
static int side_next(const uint8_t **sp, const uint8_t *send, uint64_t *rec,
                     const uint8_t **tp, const uint8_t **tend) {
    if (*sp >= send) return 0;
    const uint8_t *p = *sp;
    if (get_num(&p, send, '0', rec) || p >= send || *p != MARK) return -1;
    p++;
    const uint8_t *nl = memchr(p, '\n', (size_t)(send - p));
    if (!nl) return -1;
    *tp = p;
    *tend = nl;
    *sp = nl + 1;
    return 1;
}

/* ------------------------------------------------------------- records */

typedef struct {
    const uint8_t *h; size_t hlen; uint8_t eol;   /* header without terminator */
    const uint8_t *b; size_t blen;                /* body: all following lines */
    const uint8_t *next;
} record_t;

static void next_record(const uint8_t *cur, const uint8_t *end, record_t *r) {
    r->h = cur;
    const uint8_t *nl = memchr(cur, '\n', (size_t)(end - cur));
    const uint8_t *hend = nl ? nl : end;
    r->eol = nl ? 1 : 0;
    if (nl && hend > cur && hend[-1] == '\r') { hend--; r->eol = 2; }
    r->hlen = (size_t)(hend - cur);
    r->b = nl ? nl + 1 : end;
    const uint8_t *p = r->b;
    for (;;) {                              /* next line starting with '>' */
        if (p < end && *p == '>' && (p == r->b || p[-1] == '\n')) break;
        const uint8_t *g = p < end ? memchr(p, '>', (size_t)(end - p)) : NULL;
        if (!g) { p = end; break; }
        if (g == r->b || g[-1] == '\n') { p = g; break; }
        p = g + 1;
    }
    r->blen = (size_t)(p - r->b);
    r->next = p;
}

static inline uint8_t *put_eol(uint8_t *o, int crlf) {
    if (crlf) *o++ = '\r';
    *o++ = '\n';
    return o;
}

static const uint8_t *preamble(const uint8_t *in, const uint8_t *end, buf_t *out, fa_stats_t *st) {
    const uint8_t *p = in;
    if (p < end && *p == '>') return p;
    for (;;) {
        const uint8_t *g = memchr(p, '>', (size_t)(end - p));
        if (!g) { p = end; break; }
        if (g == in || g[-1] == '\n') { p = g; break; }
        p = g + 1;
    }
    for (const uint8_t *q = in; q < p; q++)
        if (*q != '\n' && *q != '\r') { st->preamble = 1; break; }
    buf_put(out, in, (size_t)(p - in));
    return p;
}

#define FAIL(rec, msg) do { err->record = (rec); err->why = (msg); return -1; } while (0)

/* ------------------------------------------------------------- encode */

typedef struct { uint64_t len, count; uint8_t eol; } lrun_t;   /* eol 1 LF, 2 CRLF */

/* Splits the body into line runs (in s->c) and reports whether any byte
 * other than an uppercase ACGTN appears in the lines.  The last line is
 * unterminated only at end of file; its eol is taken from the line before
 * (or the header) so that it merges with a uniform layout. */
static int scan_lines(const record_t *r, uint8_t t, buf_t *runs, size_t *nruns, uint64_t *nlines,
                      int *noeol_last, int *content) {
    const uint8_t *p = r->b, *end = r->b + r->blen;
    lrun_t *R;
    *nruns = 0; *nlines = 0; *noeol_last = 0; *content = 0;
    runs->len = 0;
    uint8_t prev_eol = r->eol ? r->eol : 1;
    while (p < end) {
        const uint8_t *nl = memchr(p, '\n', (size_t)(end - p));
        const uint8_t *le = nl ? nl : end;
        uint8_t eol = prev_eol;
        if (nl) {
            eol = 1;
            if (le > p && le[-1] == '\r') { le--; eol = 2; }
        } else {
            *noeol_last = 1;
        }
        uint64_t len = (uint64_t)(le - p);
        /* content check only for a record that could be copied as is (one
         * line so far); anything longer always gets a layout tag */
        size_t ll = (size_t)(le - p);
        if (*nlines == 0 && !*content && (t == 'U' ? keep_prefix(p, ll, 'U') : keep_prefix(p, ll, 'T')) != ll)
            *content = 1;
        R = (lrun_t *)runs->p;
        if (*nruns && R[*nruns - 1].len == len && R[*nruns - 1].eol == eol) {
            R[*nruns - 1].count++;
        } else {
            if (buf_reserve(runs, sizeof(lrun_t))) return -1;
            R = (lrun_t *)runs->p;
            R[*nruns].len = len; R[*nruns].count = 1; R[*nruns].eol = eol;
            (*nruns)++;
            runs->len += sizeof(lrun_t);
        }
        (*nlines)++;
        prev_eol = eol;
        p = nl ? nl + 1 : end;
    }
    return 0;
}

static int put_groups(buf_t *t, uint8_t b, uint64_t count) {
    size_t bl = base_len(b);
    if (count > 1 && 1 + dec_len(count) < (count - 1) * bl) {
        if (buf_byte(t, '*') || buf_num(t, count, '0') || buf_reserve(t, 3)) return -1;
        t->len = (size_t)(put_base(t->p + t->len, b) - t->p);
        return 0;
    }
    if (buf_reserve(t, count * 3)) return -1;
    uint8_t *o = t->p + t->len;
    for (uint64_t k = 0; k < count; k++) o = put_base(o, b);
    t->len = (size_t)(o - t->p);
    return 0;
}

/* Builds the removed (s->a) and lowercase (s->b) sections and the kept
 * bases (appended uppercase to `kept`). */
static int scan_content(const record_t *r, int alpha, buf_t *RM, buf_t *CS, buf_t *kept, fa_stats_t *st) {
    const uint8_t *CLSa = CLS[alpha];
    const uint8_t t = alpha_t(alpha);
    const uint8_t *b = r->b;
    const size_t n = r->blen;
    uint64_t gap = 0, kb = 0, low_start = 0, prev_low_end = 0;
    int in_run = 0, first_rem = 1, in_low = 0, first_low = 1;
    uint8_t g_byte = 0;
    uint64_t g_count = 0;
    RM->len = CS->len = 0;
    if (buf_reserve(kept, n)) return -1;
    uint8_t *s = kept->p + kept->len;
    for (size_t i = 0; i < n; i++) {
        /* fast path: spans that change no state */
        size_t j = i;
        if (!in_low) j += t == 'U' ? keep_prefix(b + i, n - i, 'U') : keep_prefix(b + i, n - i, 'T');
        else while (j < n && CLSa[b[j]] == C_LOW) j++;
        if (j > i) {
            if (in_run) {
                if (put_groups(RM, g_byte, g_count)) return -1;
                in_run = 0;
            }
            size_t span = j - i;
            if (!in_low) memcpy(s, b + i, span);
            else for (size_t q = 0; q < span; q++) s[q] = b[i + q] & 0xDF;
            s += span; gap += span; kb += span;
            i = j;
            if (i >= n) break;
        }
        uint8_t c = b[i], k = CLSa[c];
        if (k == C_LF || (k == C_CR && i + 1 < n && b[i + 1] == '\n')) continue;  /* terminator */
        if (k == C_UP || k == C_LOW) {
            int low = k == C_LOW;
            if (in_run) {
                if (put_groups(RM, g_byte, g_count)) return -1;
                in_run = 0;
            }
            if (low && !in_low) {
                uint64_t lg = kb - prev_low_end;
                if (!(first_low && lg == 0) && buf_num(CS, lg, '0')) return -1;
                first_low = 0; in_low = 1; low_start = kb;
            } else if (!low && in_low) {
                if (buf_num(CS, kb - low_start, 'a')) return -1;
                prev_low_end = kb; in_low = 0;
                st->lower_runs++;
            }
            *s++ = low ? (uint8_t)(c - 32) : c;
            gap++; kb++;
        } else {                            /* removed byte */
            if (!in_run) {
                if (!(first_rem && gap == 0) && buf_num(RM, gap, '0')) return -1;
                first_rem = 0; gap = 0; in_run = 1; g_count = 0;
            }
            if (g_count && c == g_byte) g_count++;
            else {
                if (g_count && put_groups(RM, g_byte, g_count)) return -1;
                g_byte = c; g_count = 1;
            }
            st->removed++;
        }
    }
    if (in_run && put_groups(RM, g_byte, g_count)) return -1;
    if (in_low) {
        if (buf_num(CS, kb - low_start, 'a')) return -1;
        st->lower_runs++;
    }
    kept->len = (size_t)(s - kept->p);
    return 0;
}

int fa_encode_chunk(uint8_t *in, size_t n, int keep_case, int alpha, buf_t *out, buf_t *side, fa_scratch_t *sc,
                    fa_stats_t *st, fa_error_t *err) {
    const uint8_t *cur = in, *end = in + n;
    out->len = 0;
    memset(st, 0, sizeof *st);
    if (side) side->len = 0;
    if (buf_reserve(out, n + n / 32 + 64)) FAIL(0, "out of memory");
    cur = preamble(cur, end, out, st);

    for (uint64_t rec = 0; cur < end; rec++) {
        record_t r;
        next_record(cur, end, &r);
        cur = r.next;
        st->records++;
        if (!keep_case) upcase((uint8_t *)r.b, r.blen);

        size_t nruns;
        uint64_t nlines;
        int noeol_last, content;
        if (scan_lines(&r, alpha_t(alpha), &sc->c, &nruns, &nlines, &noeol_last, &content))
            FAIL(rec, "out of memory");
        const lrun_t *R = (const lrun_t *)sc->c.p;

        /* layout form */
        int uniform = r.eol != 0;
        for (size_t i = 0; i < nruns && uniform; i++) uniform = R[i].eol == r.eol;
        int form;
        uint64_t width = 0;
        if (r.eol == 0) form = FORM_ONE;                               /* header at EOF */
        else if (uniform && (nlines == 0 || (nlines == 1 && R[0].len > 0))) form = FORM_ONE;
        else if (uniform && nlines >= 2 && R[0].len > 0 &&
                 (nruns == 1 || (nruns == 2 && R[1].count == 1 && R[1].len > 0 && R[1].len < R[0].len))) {
            form = FORM_WIDTH;
            width = R[0].len;
        } else form = FORM_PAIRS;

        int plain = !content && form == FORM_ONE && r.eol == 1 && !noeol_last;
        if (plain) {                        /* copy through, as is */
            int amb = !side && find_tag(r.h, r.hlen, NULL) != (size_t)-1;
            if (buf_reserve(out, (size_t)(r.next - r.h) + 2)) FAIL(rec, "out of memory");
            uint8_t *o = out->p + out->len;
            memcpy(o, r.h, r.hlen);
            o += r.hlen;
            if (amb) { *o++ = ' '; *o++ = MARK; st->tagged++; st->tag_bytes += 2; }
            *o++ = '\n';
            memcpy(o, r.b, r.blen);
            out->len = (size_t)(o + r.blen - out->p);
            continue;
        }

        /* header + tag */
        sc->b.len = 0;
        if (buf_put(out, r.h, r.hlen) || buf_put(out, " ~", 2)) FAIL(rec, "out of memory");
        size_t tag_start = out->len - 2;
        if (r.eol == 2 && buf_byte(out, 'r')) FAIL(rec, "out of memory");
        if (noeol_last && buf_byte(out, 'n')) FAIL(rec, "out of memory");
        if (r.eol == 0 && buf_byte(out, 'e')) FAIL(rec, "out of memory");
        if (form == FORM_WIDTH) {
            if (buf_byte(out, 'w') || buf_num(out, width, '0')) FAIL(rec, "out of memory");
        } else if (form == FORM_PAIRS) {
            for (size_t i = 0; i < nruns; i++)
                if (buf_num(out, R[i].len, '0') || buf_num(out, R[i].count, R[i].eol == 2 ? 'A' : 'a'))
                    FAIL(rec, "out of memory");
        }
        /* removed and lowercase sections; kept bases go to sc->b */
        if (scan_content(&r, alpha, &sc->a, &sc->c, &sc->b, st)) FAIL(rec, "out of memory");
        /* sc->c held the line runs; they are no longer needed */
        if (sc->a.len || sc->c.len) {
            if (buf_byte(out, MARK) || buf_put(out, sc->a.p, sc->a.len)) FAIL(rec, "out of memory");
            if (sc->c.len && (buf_byte(out, MARK) || buf_put(out, sc->c.p, sc->c.len)))
                FAIL(rec, "out of memory");
        }
        st->tag_bytes += out->len - tag_start;
        st->tagged++;
        if (side) {                         /* tags file: "<record>~<tag>\n"; header unchanged */
            size_t tl = out->len - tag_start - 2;
            if (buf_reserve(side, tl + 24)) FAIL(rec, "out of memory");
            uint8_t *q = put_num(side->p + side->len, rec, '0');
            *q++ = MARK;
            memcpy(q, out->p + tag_start + 2, tl);
            q += tl;
            *q++ = '\n';
            side->len = (size_t)(q - side->p);
            out->len = tag_start;
        }

        /* encoded sequence: kept bases, re-wrapped at the original width or
         * as one line, always with LF */
        const size_t kn = sc->b.len;
        const size_t w = form == FORM_WIDTH ? (size_t)width : (kn ? kn : 1);
        if (buf_reserve(out, 1 + kn + kn / w + 2)) FAIL(rec, "out of memory");
        uint8_t *o = out->p + out->len;
        *o++ = '\n';
        for (size_t i = 0; i < kn; i += w) {
            size_t take = kn - i < w ? kn - i : w;
            memcpy(o, sc->b.p + i, take);
            o += take;
            *o++ = '\n';
        }
        out->len = (size_t)(o - out->p);
    }
    return 0;
}

/* ------------------------------------------------------------- decode */

/* Lays out the restored sequence R[0..n) as described by L. */
static int emit_layout(const layout_t *L, const uint8_t *R, size_t n, buf_t *out) {
    if (L->noeol_header) return n == 0 && L->form == FORM_ONE ? 0 : -1;
    int crlf = L->crlf;
    if (L->form == FORM_ONE) {
        if (n == 0) return L->noeol_last ? -1 : 0;
        if (buf_reserve(out, n + 2)) return -1;
        uint8_t *o = out->p + out->len;
        memcpy(o, R, n);
        o += n;
        if (!L->noeol_last) o = put_eol(o, crlf);
        out->len = (size_t)(o - out->p);
        return 0;
    }
    if (L->form == FORM_WIDTH) {
        size_t w = (size_t)L->width;
        if (n <= w) return -1;              /* the encoder uses FORM_ONE then */
        size_t lines = (n + w - 1) / w;
        if (buf_reserve(out, n + lines * 2)) return -1;
        uint8_t *o = out->p + out->len;
        for (size_t i = 0; i < n; i += w) {
            size_t take = n - i < w ? n - i : w;
            memcpy(o, R + i, take);
            o += take;
            if (!(L->noeol_last && i + take == n)) o = put_eol(o, crlf);
        }
        out->len = (size_t)(o - out->p);
        return 0;
    }
    /* explicit line list: check the total first */
    uint64_t total = 0, bytes = 0, lines = 0;
    const uint8_t *p = L->pp;
    while (p < L->pe) {
        uint64_t len = 0, cnt = 0;
        get_num(&p, L->pe, '0', &len);
        int up = is_lenu(*p);
        get_num(&p, L->pe, up ? 'A' : 'a', &cnt);
        if (len && cnt > (MAX_NUM - total) / len) return -1;
        total += len * cnt;
        bytes += (len + (up ? 2 : 1)) * cnt;
        lines += cnt;
    }
    if (total != n || lines == 0) return -1;
    if (buf_reserve(out, (size_t)bytes)) return -1;
    uint8_t *o = out->p + out->len;
    size_t pos = 0;
    uint64_t line = 0;
    p = L->pp;
    while (p < L->pe) {
        uint64_t len = 0, cnt = 0;
        get_num(&p, L->pe, '0', &len);
        int up = is_lenu(*p);
        get_num(&p, L->pe, up ? 'A' : 'a', &cnt);
        for (uint64_t k = 0; k < cnt; k++) {
            memcpy(o, R + pos, (size_t)len);
            o += len;
            pos += (size_t)len;
            line++;
            if (!(L->noeol_last && line == lines)) o = put_eol(o, up);
        }
    }
    out->len = (size_t)(o - out->p);
    return 0;
}

/* Collects the sequence bytes of a body without line terminators. */
static int gather(const uint8_t *b, size_t n, buf_t *S) {
    S->len = 0;
    if (buf_reserve(S, n)) return -1;
    uint8_t *s = S->p;
    const uint8_t *p = b, *end = b + n;
    while (p < end) {
        const uint8_t *nl = memchr(p, '\n', (size_t)(end - p));
        const uint8_t *le = nl ? nl : end;
        if (le > p && le[-1] == '\r') le--;
        memcpy(s, p, (size_t)(le - p));
        s += le - p;
        p = nl ? nl + 1 : end;
    }
    S->len = (size_t)(s - S->p);
    return 0;
}

int fa_decode_chunk(const uint8_t *in, size_t n, buf_t *out, const uint8_t *side, size_t side_len,
                    fa_scratch_t *sc, fa_stats_t *st, fa_error_t *err) {
    const uint8_t *cur = in, *end = in + n;
    out->len = 0;
    memset(st, 0, sizeof *st);
    if (buf_reserve(out, n + 64)) FAIL(0, "out of memory");
    cur = preamble(cur, end, out, st);
    const uint8_t *sp = side, *send = side ? side + side_len : NULL, *stp = NULL, *stend = NULL;
    uint64_t side_rec = 0;
    int side_have = 0;
    if (side && (side_have = side_next(&sp, send, &side_rec, &stp, &stend)) < 0)
        FAIL(0, "malformed line in tags file");

    uint64_t rec = 0;
    for (; cur < end; rec++) {
        record_t r;
        next_record(cur, end, &r);
        cur = r.next;
        st->records++;
        tag_t t;
        size_t k;
        if (side) {                         /* tag from the tags file; header untouched */
            k = (size_t)-1;
            if (side_have && side_rec < rec) FAIL(rec, "tags file does not match this FASTA file");
            if (side_have && side_rec == rec) {
                if (parse_payload(stp, stend, &t)) FAIL(rec, "malformed tag in tags file");
                k = r.hlen;
                if ((side_have = side_next(&sp, send, &side_rec, &stp, &stend)) < 0)
                    FAIL(rec, "malformed line in tags file");
            }
        } else {
            k = find_tag(r.h, r.hlen, &t);
        }
        if (k == (size_t)-1) {
            /* untagged: the original was one LF line (or nothing); undo any
             * re-wrapping or CRLF conversion done by a compressor */
            const uint8_t *nl = r.blen ? memchr(r.b, '\n', r.blen) : NULL;
            int one_line = r.blen == 0 ||
                           (nl == r.b + r.blen - 1 && !memchr(r.b, '\r', r.blen));
            if (one_line && r.eol == 1) {
                if (buf_put(out, r.h, (size_t)(r.next - r.h))) FAIL(rec, "out of memory");
                continue;
            }
            if (gather(r.b, r.blen, &sc->a) || buf_reserve(out, r.hlen + sc->a.len + 2))
                FAIL(rec, "out of memory");
            buf_put(out, r.h, r.hlen);
            buf_byte(out, '\n');
            if (sc->a.len) { buf_put(out, sc->a.p, sc->a.len); buf_byte(out, '\n'); }
            continue;
        }
        /* kept bases -> lowercase -> reinsert removed bytes -> lay out */
        if (gather(r.b, r.blen, &sc->a)) FAIL(rec, "out of memory");
        uint64_t runs = 0;
        if (case_walk(t.cp, t.ce, sc->a.p, sc->a.len, &runs))
            FAIL(rec, "lowercase stretches in tag do not fit the sequence");
        sc->b.len = 0;
        if (buf_reserve(&sc->b, sc->a.len + (size_t)t.removed)) FAIL(rec, "out of memory");
        uint8_t *o = sc->b.p;
        if (removed_walk(t.rp, t.re, NULL, sc->a.p, sc->a.len, &o))
            FAIL(rec, "tag positions do not fit the sequence");
        sc->b.len = (size_t)(o - sc->b.p);
        if (buf_reserve(out, k + 2)) FAIL(rec, "out of memory");
        buf_put(out, r.h, k);
        if (!t.L.noeol_header) out->len = (size_t)(put_eol(out->p + out->len, t.L.crlf) - out->p);
        if (emit_layout(&t.L, sc->b.p, sc->b.len, out))
            FAIL(rec, "line layout in tag does not fit the sequence");
        st->removed += t.removed;
        st->lower_runs += runs;
        st->tag_bytes += side ? (uint64_t)(stend - stp) + 2 : r.hlen - k;
        st->tagged++;
    }
    if (side_have) FAIL(rec, "tags file has entries for records that are not in this FASTA file");
    return 0;
}
