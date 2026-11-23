/* fqblock.c - native FASTQ block codec (format in fqblock.h). */
#include "fqblock.h"

#include <string.h>

#include "alphabet.h"
#include "crc32.h"

/* per alphabet (ALPHA_DNA, ALPHA_RNA): the fourth base is T or U */
static uint8_t CODE4[2][256];        /* A C G T|U -> 0..3, anything else -> 0xFF */
static uint8_t QUAD[2][256][4];
static const uint8_t BASES[2][4] = {{'A', 'C', 'G', 'T'}, {'A', 'C', 'G', 'U'}};

#define FQ_STRIP (16u * 1024)

void fqb_init(void) {
    memset(CODE4, 0xFF, sizeof CODE4);
    for (int a = 0; a < 2; a++) {
        for (int j = 0; j < 4; j++) CODE4[a][BASES[a][j]] = (uint8_t)j;
        for (int v = 0; v < 256; v++)
            for (int j = 0; j < 4; j++) QUAD[a][v][j] = BASES[a][(v >> (6 - 2 * j)) & 3];
    }
}

void fqb_scratch_free(fqb_scratch_t *s) {
    buf_free(&s->a); buf_free(&s->b); buf_free(&s->c); buf_free(&s->d); buf_free(&s->e);
}

/* ------------------------------------------------------------- headers */

/* Headers are split into tokens: maximal runs of digits and of non-digits.
 * A digit run without a leading zero and at most 18 digits long is
 * numeric.  Each header is coded against the previous header of the block:
 *   u8 0, then one 2-bit op per token (4 per byte, low bits first),
 *   then the operands in token order:
 *        0 same as the previous token
 *        1 numeric: zigzag varint difference to the previous token
 *        2 literal: varint length and the bytes
 *     used when the header has as many tokens as the previous one, each of
 *     the same kind (digits / non-digits)
 *   u8 1, varint length, bytes: the header as is */
#define MAX_TOK 255

typedef struct {
    const uint8_t *p;
    uint32_t len;
    uint8_t digits, numeric;
    uint64_t value;
} tok_t;

static int tokenize(const uint8_t *h, size_t n, tok_t *t) {
    int nt = 0;
    size_t i = 0;
    while (i < n) {
        if (nt == MAX_TOK) return -1;
        size_t j = i;
        int dig = h[i] >= '0' && h[i] <= '9';
        while (j < n && (h[j] >= '0' && h[j] <= '9') == dig) j++;
        tok_t *k = &t[nt++];
        k->p = h + i;
        k->len = (uint32_t)(j - i);
        k->digits = (uint8_t)dig;
        k->numeric = (uint8_t)(dig && k->len <= 18 && (k->len == 1 || h[i] != '0'));
        k->value = 0;
        if (k->numeric)
            for (size_t q = i; q < j; q++) k->value = k->value * 10 + (uint64_t)(h[q] - '0');
        i = j;
    }
    return nt;
}

static inline uint64_t zigzag(int64_t v) { return ((uint64_t)v << 1) ^ (uint64_t)(v >> 63); }
static inline int64_t unzigzag(uint64_t v) { return (int64_t)(v >> 1) ^ -(int64_t)(v & 1); }

static int same_shape(const tok_t *a, int na, const tok_t *b, int nb) {
    if (na <= 0 || na != nb) return 0;
    for (int i = 0; i < na; i++)
        if (a[i].digits != b[i].digits) return 0;
    return 1;
}

/* Appends the coding of header h given the previous header's tokens. */
static int put_header(buf_t *b, const uint8_t *h, size_t n, const tok_t *prev, int nprev,
                      tok_t *cur, int *ncur) {
    int nt = tokenize(h, n, cur);
    *ncur = nt < 0 ? 0 : nt;
    if (!same_shape(cur, nt, prev, nprev)) {
        if (buf_reserve(b, 12 + n)) return -1;
        b->p[b->len++] = 1;
        b->len += varint_write(b->p + b->len, n);
        memcpy(b->p + b->len, h, n);
        b->len += n;
        return 0;
    }
    size_t opbytes = ((size_t)nt + 3) / 4;
    if (buf_reserve(b, 1 + opbytes)) return -1;
    b->p[b->len++] = 0;
    size_t ops = b->len;
    memset(b->p + ops, 0, opbytes);
    b->len += opbytes;
    for (int i = 0; i < nt; i++) {
        unsigned op;
        if (cur[i].len == prev[i].len && memcmp(cur[i].p, prev[i].p, cur[i].len) == 0) {
            op = 0;
        } else if (cur[i].numeric && prev[i].numeric) {
            op = 1;
            if (buf_put_varint(b, zigzag((int64_t)(cur[i].value - prev[i].value)))) return -1;
        } else {
            op = 2;
            if (buf_put_varint(b, cur[i].len) || buf_put(b, cur[i].p, cur[i].len)) return -1;
        }
        b->p[ops + (size_t)i / 4] |= (uint8_t)(op << (2 * (i % 4)));
    }
    return 0;
}

/* Decodes one header into o[0..room); prev/nprev are the tokens of the
 * previous decoded header. */
static int get_header(const uint8_t **pp, const uint8_t *end, uint8_t *o, size_t room, size_t *outlen,
                      const tok_t *prev, int nprev) {
    const uint8_t *p = *pp;
    if (p >= end) return -1;
    uint8_t kind = *p++;
    if (kind == 1) {
        uint64_t n;
        if (varint_read(&p, end, &n) || n > (uint64_t)(end - p) || n > room) return -1;
        memcpy(o, p, (size_t)n);
        *outlen = (size_t)n;
        *pp = p + n;
        return 0;
    }
    if (kind != 0 || nprev <= 0) return -1;
    size_t opbytes = ((size_t)nprev + 3) / 4;
    if ((size_t)(end - p) < opbytes) return -1;
    const uint8_t *ops = p;
    p += opbytes;
    size_t w = 0;
    for (int i = 0; i < nprev; i++) {
        unsigned op = (ops[i / 4] >> (2 * (i % 4))) & 3;
        if (op == 0) {
            if (prev[i].len > room - w) return -1;
            memcpy(o + w, prev[i].p, prev[i].len);
            w += prev[i].len;
        } else if (op == 1) {
            uint64_t z;
            if (!prev[i].numeric || varint_read(&p, end, &z)) return -1;
            uint64_t v = prev[i].value + (uint64_t)unzigzag(z);
            char num[24];
            int k = 0;
            do { num[k++] = (char)('0' + v % 10); v /= 10; } while (v);
            if ((size_t)k > room - w) return -1;
            while (k) o[w++] = (uint8_t)num[--k];
        } else if (op == 2) {
            uint64_t n;
            if (varint_read(&p, end, &n) || n > (uint64_t)(end - p) || n > room - w) return -1;
            memcpy(o + w, p, (size_t)n);
            w += (size_t)n;
            p += n;
        } else {
            return -1;
        }
    }
    *outlen = w;
    *pp = p;
    return 0;
}

/* ------------------------------------------------------------- encode */

typedef struct {
    const uint8_t *h; size_t hl;     /* header without '@' */
    const uint8_t *s; size_t sl;     /* sequence */
    const uint8_t *p; size_t pl;     /* plus line without '+' */
    const uint8_t *q;                /* quality, sl bytes */
} rec_t;

/* Reads one plain record; returns 1 ok, 0 at end, -1 if irregular. */
static int next_rec(const uint8_t **cur, const uint8_t *end, rec_t *r) {
    const uint8_t *p = *cur;
    if (p >= end) return 0;
    const uint8_t *L[4];
    size_t len[4];
    for (int i = 0; i < 4; i++) {
        const uint8_t *nl = p < end ? memchr(p, '\n', (size_t)(end - p)) : NULL;
        if (!nl) return -1;                              /* incomplete / no final LF */
        if (nl > p && nl[-1] == '\r') return -1;         /* CRLF */
        L[i] = p;
        len[i] = (size_t)(nl - p);
        p = nl + 1;
    }
    if (len[0] == 0 || L[0][0] != '@' || len[2] == 0 || L[2][0] != '+' || len[1] != len[3]) return -1;
    r->h = L[0] + 1; r->hl = len[0] - 1;
    r->s = L[1]; r->sl = len[1];
    r->p = L[2] + 1; r->pl = len[2] - 1;
    r->q = L[3];
    for (size_t i = 0; i < r->sl; i++)
        if (r->q[i] < 33 || r->q[i] > 126) return -1;
    *cur = p;
    return 1;
}

/* Stores the chunk as is.  The statistics are what the decoder can see in
 * a stored block (lines / 4 records, no bases), so the totals match. */
static int put_raw(const uint8_t *in, size_t n, buf_t *payload, uint8_t *mode,
                   uint64_t *reads, uint64_t *bases) {
    uint64_t lines = 0;
    for (size_t i = 0; i < n; i++) lines += in[i] == '\n';
    *reads = lines / 4;
    *bases = 0;
    payload->len = 0;
    *mode = MODE_FQ_RAW;
    return buf_put(payload, in, n);
}

#define PUTV(b, v) do { if (buf_put_varint((b), (v))) return -1; } while (0)

/* The body is inlined into two copies, one per alphabet, so the base table
 * is a compile-time constant in the inner loop. */
static inline __attribute__((always_inline))
int fqb_encode_impl(const uint8_t *in, size_t n, const int alpha, buf_t *payload, uint8_t *mode,
                    fqb_scratch_t *s, uint64_t *reads, uint64_t *bases) {
    buf_t *meta = &s->a, *exc = &s->b, *ql = &s->c, *pk = &s->d, *lens = &s->e;
    meta->len = exc->len = ql->len = pk->len = lens->len = 0;
    *reads = 0;
    *bases = 0;

    /* pass 1: validate and classify '+' lines */
    const uint8_t *cur = in, *end = in + n;
    rec_t r;
    int rc, all_bare = 1, all_hdr = 1;
    uint64_t nreads = 0, nbases = 0;
    while ((rc = next_rec(&cur, end, &r)) == 1) {
        nreads++;
        nbases += r.sl;
        if (r.pl != 0) all_bare = 0;
        if (r.pl != r.hl || memcmp(r.p, r.h, r.hl) != 0) all_hdr = 0;
    }
    *reads = nreads;
    *bases = nbases;
    if (rc < 0 || nreads == 0) return put_raw(in, n, payload, mode, reads, bases);
    if (all_bare) all_hdr = 0;

    /* pass 2: build the sections */
    if (buf_reserve(pk, (size_t)(nbases / 4 + 1))) return -1;
    uint8_t *P = pk->p;
    size_t np = 0;
    unsigned acc = 0, k = 0;
    uint64_t gap = 0, run_len = 0, nexc = 0, len_runs = 0, prev_len = 0, len_count = 0;
    uint8_t run_b = 0, run_q = 0;
    int in_run = 0;
    int have_q = 0;
    uint8_t cur_q = 0;
    uint64_t q_run = 0;
    tok_t toks[2][MAX_TOK];
    int ntok[2] = {0, 0}, tc = 0;

#define FLUSH_EXC() do { \
        if (buf_reserve(exc, 24)) return -1; \
        exc->len += varint_write(exc->p + exc->len, gap); \
        exc->len += varint_write(exc->p + exc->len, run_len); \
        exc->p[exc->len++] = run_b; exc->p[exc->len++] = run_q; \
        nexc++; gap = 0; in_run = 0; } while (0)
#define FLUSH_Q() do { \
        if (buf_reserve(ql, 12)) return -1; \
        if (q_run == 1) ql->p[ql->len++] = cur_q; \
        else { ql->p[ql->len++] = (uint8_t)(cur_q | 0x80); \
               ql->len += varint_write(ql->p + ql->len, q_run - 2); } } while (0)

    cur = in;
    while (next_rec(&cur, end, &r) == 1) {
        /* lengths, run-length coded */
        if (len_count && r.sl == prev_len) len_count++;
        else {
            if (len_count) { PUTV(lens, prev_len); PUTV(lens, len_count); len_runs++; }
            prev_len = r.sl; len_count = 1;
        }
        /* header: field by field against the previous one */
        if (put_header(meta, r.h, r.hl, toks[tc ^ 1], ntok[tc ^ 1], toks[tc], &ntok[tc])) return -1;
        tc ^= 1;
        if (!all_bare && !all_hdr) {
            PUTV(meta, r.pl);
            if (buf_put(meta, r.p, r.pl)) return -1;
        }
        /* bases and qualities */
        for (size_t i = 0; i < r.sl; i++) {
            const uint8_t c = r.s[i], q = r.q[i], code = CODE4[alpha][c];
            if (code < 4) {
                if (in_run) FLUSH_EXC();
                gap++;
                acc = (acc << 2) | code;
                if (++k == 4) { P[np++] = (uint8_t)acc; acc = 0; k = 0; }
                if (have_q && q == cur_q) q_run++;
                else {
                    if (have_q) FLUSH_Q();
                    cur_q = q; q_run = 1; have_q = 1;
                }
            } else {
                if (in_run && c == run_b && q == run_q) { run_len++; continue; }
                if (in_run) FLUSH_EXC();
                in_run = 1; run_b = c; run_q = q; run_len = 1;
            }
        }
    }
    if (in_run) FLUSH_EXC();
    if (have_q) FLUSH_Q();
    if (len_count) { PUTV(lens, prev_len); PUTV(lens, len_count); len_runs++; }
    if (k) P[np++] = (uint8_t)(acc << (2 * (4 - k)));
    pk->len = np;

    size_t total = 10 + 1 + 10 + lens->len + meta->len + 10 + exc->len + 10 + ql->len + np;
    if (total >= n) return put_raw(in, n, payload, mode, reads, bases);

    payload->len = 0;
    if (buf_reserve(payload, total)) return -1;
    PUTV(payload, nreads);
    payload->p[payload->len++] = (uint8_t)((all_bare ? 1 : 0) | (all_hdr ? 2 : 0));
    PUTV(payload, len_runs);
    if (buf_put(payload, lens->p, lens->len)) return -1;
    PUTV(payload, meta->len);
    if (buf_put(payload, meta->p, meta->len)) return -1;
    PUTV(payload, nexc);
    if (buf_put(payload, exc->p, exc->len)) return -1;
    PUTV(payload, ql->len);
    if (buf_put(payload, ql->p, ql->len) || buf_put(payload, P, np)) return -1;
    *mode = MODE_FQ;
    return 0;
#undef FLUSH_EXC
#undef FLUSH_Q
}

static int fqb_encode_dna(const uint8_t *in, size_t n, buf_t *payload, uint8_t *mode,
                          fqb_scratch_t *s, uint64_t *reads, uint64_t *bases) {
    return fqb_encode_impl(in, n, ALPHA_DNA, payload, mode, s, reads, bases);
}

static int fqb_encode_rna(const uint8_t *in, size_t n, buf_t *payload, uint8_t *mode,
                          fqb_scratch_t *s, uint64_t *reads, uint64_t *bases) {
    return fqb_encode_impl(in, n, ALPHA_RNA, payload, mode, s, reads, bases);
}

int fqb_encode(const uint8_t *in, size_t n, int alpha, buf_t *payload, uint8_t *mode,
               fqb_scratch_t *s, uint64_t *reads, uint64_t *bases) {
    return alpha == ALPHA_RNA ? fqb_encode_rna(in, n, payload, mode, s, reads, bases)
                              : fqb_encode_dna(in, n, payload, mode, s, reads, bases);
}

/* ------------------------------------------------------------- decode */

#define FAIL(msg) do { *why = (msg); return -1; } while (0)

typedef struct {
    const uint8_t *p, *end;
    uint8_t q;
    uint64_t left;
} qrle_t;

static int qrle_take(qrle_t *d, uint8_t *dst, uint64_t n) {
    while (n) {
        if (!d->left) {
            if (d->p >= d->end) return -1;
            uint8_t b = *d->p++;
            if (b & 0x80) {
                uint64_t r;
                if (varint_read(&d->p, d->end, &r)) return -1;
                d->q = b & 0x7f;
                d->left = r + 2;
            } else {
                d->q = b;
                d->left = 1;
            }
            if (d->q < 33 || d->q > 126) return -1;
        }
        uint64_t take = d->left < n ? d->left : n;
        memset(dst, d->q, (size_t)take);
        dst += take; n -= take; d->left -= take;
    }
    return 0;
}

static void unpack(uint8_t *dst, const uint8_t *P, size_t idx, size_t cnt, int alpha) {
    const uint8_t *BASESa = BASES[alpha];
    while (cnt && (idx & 3)) {
        *dst++ = BASESa[(P[idx >> 2] >> (6 - 2 * (idx & 3))) & 3];
        idx++; cnt--;
    }
    const uint8_t *q = P + (idx >> 2);
    while (cnt >= 4) { memcpy(dst, QUAD[alpha][*q++], 4); dst += 4; cnt -= 4; idx += 4; }
    while (cnt) {
        *dst++ = BASESa[(P[idx >> 2] >> (6 - 2 * (idx & 3))) & 3];
        idx++; cnt--;
    }
}

typedef struct {
    const uint8_t *P;
    size_t bidx;
    const uint8_t *exq, *end;
    uint64_t exc_left, gap_left, len_left;
    uint8_t eb, eq;
    qrle_t qd;
    int alpha;
} fqstream_t;

static int fq_fill(fqstream_t *fs, uint8_t *b, uint8_t *q, size_t cnt) {
    size_t done = 0;
    while (done < cnt) {
        size_t want = cnt - done, k;
        if (fs->gap_left) {
            k = fs->gap_left < want ? (size_t)fs->gap_left : want;
            unpack(b + done, fs->P, fs->bidx, k, fs->alpha);
            if (qrle_take(&fs->qd, q + done, k)) return -1;
            fs->bidx += k; fs->gap_left -= k;
        } else if (fs->len_left) {
            k = fs->len_left < want ? (size_t)fs->len_left : want;
            memset(b + done, fs->eb, k);
            memset(q + done, fs->eq, k);
            fs->len_left -= k;
        } else if (fs->exc_left) {
            varint_read(&fs->exq, fs->end, &fs->gap_left);
            varint_read(&fs->exq, fs->end, &fs->len_left);
            fs->eb = fs->exq[0];
            fs->eq = fs->exq[1];
            fs->exq += 2;
            fs->exc_left--;
            continue;
        } else {
            k = want;
            unpack(b + done, fs->P, fs->bidx, k, fs->alpha);
            if (qrle_take(&fs->qd, q + done, k)) return -1;
            fs->bidx += k;
        }
        done += k;
    }
    return 0;
}

int fqb_decode(const uint8_t *p, size_t plen, uint8_t mode, int alpha, uint32_t out_len, buf_t *out,
               uint32_t *out_crc, fqb_scratch_t *s, block_stats_t *st, const char **why) {
    const uint8_t *end = p + plen;
    out->len = 0;
    if (mode == MODE_FQ_RAW) {
        if (plen != out_len) FAIL("stored block has wrong length");
        if (buf_put(out, p, plen)) FAIL("out of memory");
        if (out_crc) *out_crc = crc32_update(0, out->p, plen);
        uint64_t lines = 0;
        for (size_t i = 0; i < plen; i++) lines += p[i] == '\n';
        st->records = lines / 4;
        st->residues = 0;
        return 0;
    }
    if (mode != MODE_FQ) FAIL("unknown block mode");

    uint64_t nreads, nruns, total = 0, counted = 0;
    if (varint_read(&p, end, &nreads) || p >= end) FAIL("truncated block header");
    uint8_t flags = *p++;
    if (flags & ~3u) FAIL("bad block flags");
    if (nreads > out_len) FAIL("read count exceeds block size");
    if (varint_read(&p, end, &nruns)) FAIL("truncated length table");
    const uint8_t *lens = p;
    for (uint64_t i = 0; i < nruns; i++) {
        uint64_t l, c;
        if (varint_read(&p, end, &l) || varint_read(&p, end, &c) || c == 0) FAIL("truncated length table");
        if (l > out_len || c > nreads - counted) FAIL("length table does not match read count");
        total += l * c;
        counted += c;
        if (total > out_len) FAIL("lengths exceed block size");
    }
    if (counted != nreads) FAIL("length table does not match read count");
    uint64_t meta_len;
    if (varint_read(&p, end, &meta_len) || meta_len > (uint64_t)(end - p)) FAIL("truncated header table");
    const uint8_t *meta = p, *meta_end = p + meta_len;
    p = meta_end;
    uint64_t nexc;
    if (varint_read(&p, end, &nexc)) FAIL("truncated exception table");
    const uint8_t *exc = p;
    uint64_t removed = 0, covered = 0;
    for (uint64_t i = 0; i < nexc; i++) {
        uint64_t g = 0, c = 0;
        if (varint_read(&p, end, &g) || varint_read(&p, end, &c) || end - p < 2 || c == 0)
            FAIL("truncated exception table");
        if (CODE4[alpha][p[0]] < 4 || p[0] == '\n' || p[1] < 33 || p[1] > 126) FAIL("bad exception entry");
        p += 2;
        covered += g + c;
        removed += c;
        if (covered > total) FAIL("exceptions exceed block");
    }
    uint64_t qbytes;
    if (varint_read(&p, end, &qbytes) || qbytes > (uint64_t)(end - p)) FAIL("truncated quality section");
    qrle_t qd = {p, p + qbytes, 0, 0};
    const uint8_t *P = p + qbytes;
    const uint64_t kept = total - removed;
    if ((kept + 3) / 4 != (uint64_t)(end - P)) FAIL("packed bases have wrong length");

    buf_t *B = &s->a, *Q = &s->b;
    B->len = Q->len = 0;
    if (buf_reserve(B, FQ_STRIP) || buf_reserve(Q, FQ_STRIP)) FAIL("out of memory");
    fqstream_t fs = {.P = P, .exq = exc, .end = end, .exc_left = nexc, .qd = qd, .alpha = alpha};
    uint64_t rp = 0, strip_lo = 0, strip_hi = 0;

    /* emit the records */
    if (buf_reserve(out, out_len)) FAIL("out of memory");
    uint8_t *o = out->p, *oend = out->p + out_len;
    uint8_t *cp = out->p;
    uint32_t crc = 0;
    const size_t strip = codec_crc_strip();
    const uint8_t *lp = lens, *mp = meta;
    tok_t toks[MAX_TOK];
    int ntok = 0;
    uint64_t run_left = 0, cur_len = 0;
#define NEED(x) do { if ((size_t)(oend - o) < (size_t)(x)) FAIL("block length mismatch"); } while (0)
    for (uint64_t i = 0; i < nreads; i++) {
        if (!run_left) { varint_read(&lp, end, &cur_len); varint_read(&lp, end, &run_left); }
        run_left--;
        NEED(1);
        *o++ = '@';
        uint8_t *h = o;
        size_t hl;
        if (get_header(&mp, meta_end, o, (size_t)(oend - o), &hl, toks, ntok)) FAIL("corrupt header table");
        o += hl;
        ntok = tokenize(h, hl, toks);
        if (ntok < 0) ntok = 0;
        const uint8_t *plus = NULL;
        uint64_t pl = 0;
        if (flags & 2) { plus = h; pl = hl; }
        else if (!(flags & 1)) {
            if (varint_read(&mp, meta_end, &pl) || pl > (uint64_t)(meta_end - mp)) FAIL("corrupt plus-line table");
            plus = mp;
            mp += pl;
        }
        NEED(1 + cur_len + 2 + pl + 1 + cur_len + 1);
        *o++ = '\n';
        uint8_t *seq = o, *qual = o + cur_len + 2 + pl + 1;
        for (uint64_t done = 0; done < cur_len;) {
            if (rp == strip_hi) {
                uint64_t f = total - rp < FQ_STRIP ? total - rp : FQ_STRIP;
                if (fq_fill(&fs, B->p, Q->p, (size_t)f)) FAIL("quality section too short");
                strip_lo = rp; strip_hi = rp + f;
            }
            uint64_t k = strip_hi - rp < cur_len - done ? strip_hi - rp : cur_len - done;
            memcpy(seq + done, B->p + (rp - strip_lo), (size_t)k);
            memcpy(qual + done, Q->p + (rp - strip_lo), (size_t)k);
            rp += k; done += k;
        }
        o += cur_len;
        *o++ = '\n';
        *o++ = '+';
        if (pl) memcpy(o, plus, (size_t)pl);
        o += pl;
        *o++ = '\n';
        o += cur_len;
        *o++ = '\n';
        if (out_crc && (size_t)(o - cp) >= strip) { crc = crc32_update(crc, cp, (size_t)(o - cp)); cp = o; }
    }
#undef NEED
    if (o != oend || mp != meta_end) FAIL("block length mismatch");
    if (fs.qd.left || fs.qd.p != fs.qd.end) FAIL("quality section too long");
    if (out_crc) *out_crc = crc32_update(crc, cp, (size_t)(o - cp));
    out->len = out_len;
    st->records = nreads;
    st->residues = total;
    return 0;
}
