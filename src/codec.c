/* codec.c - block encoder/decoder: 2-bit ACGT + case runs + exception runs. */
#include "codec.h"

#include <stdlib.h>
#include <string.h>

#include "crc32.h"
#include "alphabet.h"
#include "format.h"

#define RES_STRIP (16u * 1024)
#define CRC_STRIP (64u * 1024)

/* per alphabet (ALPHA_DNA, ALPHA_RNA): the fourth base is T or U */
static uint8_t CODE[2][256];             /* ACGTacgt -> 0..3, everything else -> 4 */
static uint8_t QUAD[2][256][4];          /* packed byte -> 4 bases */
static uint8_t UP4[2][256], LO4[2][256]; /* ACGT / acgt -> 0..3, anything else -> 0xFF */
static const uint8_t BASES[2][4] = {{'A', 'C', 'G', 'T'}, {'A', 'C', 'G', 'U'}};

size_t codec_crc_strip(void) { return CRC_STRIP; }

void codec_init(void) {
    memset(CODE, 4, sizeof CODE);
    memset(UP4, 0xFF, sizeof UP4);
    memset(LO4, 0xFF, sizeof LO4);
    for (int a = 0; a < 2; a++) {
        for (int j = 0; j < 4; j++) {
            CODE[a][BASES[a][j]] = CODE[a][BASES[a][j] | 0x20] = (uint8_t)j;
            UP4[a][BASES[a][j]] = (uint8_t)j;
            LO4[a][BASES[a][j] | 0x20] = (uint8_t)j;
        }
        for (int v = 0; v < 256; v++)
            for (int j = 0; j < 4; j++) QUAD[a][v][j] = BASES[a][(v >> (6 - 2 * j)) & 3];
    }
}

void codec_scratch_free(codec_scratch_t *s) {
    buf_free(&s->a); buf_free(&s->b); buf_free(&s->c); buf_free(&s->d);
}

static inline int is_lower(uint8_t c) { return (uint8_t)(c - 'a') < 26; }
static inline uint8_t to_upper(uint8_t c) { return is_lower(c) ? (uint8_t)(c - 32) : c; }

/* ------------------------------------------------------------------ encode */

static int serialize_events(const block_src_t *s, buf_t *eb) {
    eb->len = 0;
    for (size_t i = 0; i < s->nev; i++) {
        const event_t *e = &s->ev[i];
        if (buf_reserve(eb, 21)) return -1;
        eb->p[eb->len++] = e->kind;
        eb->len += varint_write(eb->p + eb->len, e->delta);
        if (e->kind & EV_HEADER) {
            eb->len += varint_write(eb->p + eb->len, e->hlen);
            if (buf_put(eb, s->hdr.p + e->hoff, e->hlen)) return -1;
        } else {
            eb->len += varint_write(eb->p + eb->len, e->count);
        }
    }
    return 0;
}

/* CRC of the original bytes this block stands for. */
static int original_crc(const block_src_t *s, uint32_t *out) {
    static const uint8_t eol[3][2] = {{0, 0}, {'\n', 0}, {'\r', '\n'}};
    const uint8_t *r = s->res.p;
    size_t n = s->res.len, pos = 0;
    uint32_t crc = 0;
    for (size_t i = 0; i < s->nev; i++) {
        const event_t *e = &s->ev[i];
        unsigned el = e->kind & 3;
        if (e->kind & EV_HEADER) {
            if (e->delta > n - pos) return -1;
            crc = crc32_update(crc, r + pos, e->delta);
            pos += e->delta;
            crc = crc32_update(crc, s->hdr.p + e->hoff, e->hlen);
            crc = crc32_update(crc, eol[el], el);
        } else {
            for (uint32_t k = 0; k < e->count; k++) {
                if (e->delta > n - pos) return -1;
                crc = crc32_update(crc, r + pos, e->delta);
                pos += e->delta;
                crc = crc32_update(crc, eol[el], el);
            }
        }
    }
    *out = crc32_update(crc, r + pos, n - pos);
    return 0;
}

int encode_block(const block_src_t *src, int alpha, buf_t *out, uint8_t *mode,
                 uint32_t *out_crc, codec_scratch_t *s) {
    const uint8_t *CODEa = CODE[alpha];
    const uint8_t *r = src->res.p;
    const size_t n = src->res.len;
    buf_t *eb = &s->a, *cs = &s->b, *ex = &s->c, *pk = &s->d;

    if (out_crc && original_crc(src, out_crc)) return -1;     /* only with --checksum */
    if (serialize_events(src, eb)) return -1;

    cs->len = ex->len = pk->len = 0;
    if (buf_reserve(pk, n / 4 + 1)) return -1;
    uint8_t *P = pk->p;
    size_t np = 0, ncase = 0, nexc = 0;
    unsigned acc = 0, k = 0;
    int cur_low = 0, in_exc = 0;
    size_t case_start = 0, exc_start = 0, prev_exc_end = 0;
    uint8_t exc_ch = 0;

    for (size_t i = 0; i < n; i++) {
        /* fast path: four bases of the current case, no open exception run,
         * packed straight into one byte (most of a typical genome) */
        if (!in_exc && k == 0) {
            const uint8_t *T = cur_low ? LO4[alpha] : UP4[alpha];
            while (i + 4 <= n) {
                const uint8_t a = T[r[i]], b = T[r[i + 1]], c2 = T[r[i + 2]], d = T[r[i + 3]];
                if ((a | b | c2 | d) & 0x80) break;
                P[np++] = (uint8_t)(a << 6 | b << 4 | c2 << 2 | d);
                i += 4;
            }
            if (i >= n) break;
        }
        const uint8_t c = r[i];
        const int low = is_lower(c);
        if (low != cur_low) {
            if (buf_put_varint(cs, i - case_start)) return -1;
            ncase++;
            case_start = i;
            cur_low = low;
        }
        const uint8_t code = CODEa[c];
        if (code < 4) {
            if (in_exc) {
                if (buf_reserve(ex, 21)) return -1;
                ex->len += varint_write(ex->p + ex->len, exc_start - prev_exc_end);
                ex->len += varint_write(ex->p + ex->len, i - exc_start);
                ex->p[ex->len++] = exc_ch;
                nexc++;
                prev_exc_end = i;
                in_exc = 0;
            }
            acc = (acc << 2) | code;
            if (++k == 4) { P[np++] = (uint8_t)acc; acc = 0; k = 0; }
        } else {
            const uint8_t u = to_upper(c);
            if (in_exc && u == exc_ch) continue;
            if (in_exc) {
                if (buf_reserve(ex, 21)) return -1;
                ex->len += varint_write(ex->p + ex->len, exc_start - prev_exc_end);
                ex->len += varint_write(ex->p + ex->len, i - exc_start);
                ex->p[ex->len++] = exc_ch;
                nexc++;
                prev_exc_end = i;
            }
            in_exc = 1;
            exc_ch = u;
            exc_start = i;
        }
    }
    if (in_exc) {
        if (buf_reserve(ex, 21)) return -1;
        ex->len += varint_write(ex->p + ex->len, exc_start - prev_exc_end);
        ex->len += varint_write(ex->p + ex->len, n - exc_start);
        ex->p[ex->len++] = exc_ch;
        nexc++;
    }
    if (n > 0) {
        if (buf_put_varint(cs, n - case_start)) return -1;
        ncase++;
    }
    if (k) P[np++] = (uint8_t)(acc << (2 * (4 - k)));
    pk->len = np;

    const size_t common = varint_len(n) + varint_len(src->nev) + eb->len;
    const size_t size_2bit = common + varint_len(ncase) + cs->len + varint_len(nexc) + ex->len + np;
    const size_t size_raw = common + n;

    out->len = 0;
    if (buf_reserve(out, (size_raw < size_2bit ? size_raw : size_2bit) + 20)) return -1;
    out->len += varint_write(out->p + out->len, n);
    out->len += varint_write(out->p + out->len, src->nev);
    if (eb->len) memcpy(out->p + out->len, eb->p, eb->len);
    out->len += eb->len;
    if (size_raw <= size_2bit) {          /* protein / mostly-ambiguous data */
        *mode = MODE_RAW;
        if (n) memcpy(out->p + out->len, r, n);
        out->len += n;
    } else {
        *mode = MODE_2BIT;
        out->len += varint_write(out->p + out->len, ncase);
        if (cs->len) memcpy(out->p + out->len, cs->p, cs->len);
        out->len += cs->len;
        out->len += varint_write(out->p + out->len, nexc);
        if (ex->len) memcpy(out->p + out->len, ex->p, ex->len);
        out->len += ex->len;
        memcpy(out->p + out->len, P, np);           out->len += np;
    }
    return 0;
}

/* ------------------------------------------------------------------ decode */

/* Unpack `cnt` bases starting at base index `idx` of packed stream P. */
static void unpack(uint8_t *dst, const uint8_t *P, size_t idx, size_t cnt, int alpha) {
    const uint8_t *BASESa = BASES[alpha];
    while (cnt && (idx & 3)) {
        *dst++ = BASESa[(P[idx >> 2] >> (6 - 2 * (idx & 3))) & 3];
        idx++; cnt--;
    }
    const uint8_t *q = P + (idx >> 2);
    while (cnt >= 4) {
        memcpy(dst, QUAD[alpha][*q++], 4);
        dst += 4; cnt -= 4; idx += 4;
    }
    while (cnt) {
        *dst++ = BASESa[(P[idx >> 2] >> (6 - 2 * (idx & 3))) & 3];
        idx++; cnt--;
    }
}

#define FAIL(msg) do { *why = (msg); return -1; } while (0)

typedef struct {
    const uint8_t *P;
    size_t bidx;
    const uint8_t *exq, *end;
    uint64_t exc_left;
    uint64_t gap_left, len_left;
    uint8_t ch;
    const uint8_t *caseq;
    uint64_t run_left;
    uint64_t run_index;
    int alpha;
} rstream_t;

static int rs_init(rstream_t *rs, const uint8_t *p, const uint8_t *end, size_t n, int alpha,
                   const char **why) {
    uint64_t ncase, nexc, v = 0;
    /* case runs: validate and remember where they are */
    if (varint_read(&p, end, &ncase)) FAIL("truncated case table");
    const uint8_t *case_p = p;
    uint64_t total = 0;
    for (uint64_t i = 0; i < ncase; i++) {
        if (varint_read(&p, end, &v)) FAIL("truncated case table");
        total += v;
        if (total > n) FAIL("case runs exceed block length");
    }
    if (total != n) FAIL("case runs do not cover block");

    if (varint_read(&p, end, &nexc)) FAIL("truncated exception table");
    const uint8_t *exc_p = p;
    uint64_t covered = 0, exc_len = 0;
    for (uint64_t i = 0; i < nexc; i++) {
        uint64_t gap = 0, len = 0;
        if (varint_read(&p, end, &gap) || varint_read(&p, end, &len) || p >= end)
            FAIL("truncated exception table");
        p++;
        if (gap > n || len > n) FAIL("exceptions exceed block length");
        covered += gap + len;
        exc_len += len;
        if (covered > n) FAIL("exceptions exceed block length");
    }
    const size_t np = (size_t)(end - p);
    const size_t n_acgt = n - (size_t)exc_len;
    if ((n_acgt + 3) / 4 != np) FAIL("packed sequence has wrong length");

    memset(rs, 0, sizeof *rs);
    rs->P = p;
    rs->exq = exc_p;
    rs->end = end;
    rs->exc_left = nexc;
    rs->caseq = case_p;
    rs->run_index = (uint64_t)-1;
    rs->alpha = alpha;
    return 0;
}

static void rs_fill(rstream_t *rs, uint8_t *dst, size_t cnt) {
    size_t done = 0;
    while (done < cnt) {
        size_t want = cnt - done, k;
        if (rs->gap_left) {
            k = rs->gap_left < want ? (size_t)rs->gap_left : want;
            unpack(dst + done, rs->P, rs->bidx, k, rs->alpha);
            rs->bidx += k; rs->gap_left -= k;
        } else if (rs->len_left) {
            k = rs->len_left < want ? (size_t)rs->len_left : want;
            memset(dst + done, rs->ch, k);
            rs->len_left -= k;
        } else if (rs->exc_left) {
            varint_read(&rs->exq, rs->end, &rs->gap_left);
            varint_read(&rs->exq, rs->end, &rs->len_left);
            rs->ch = *rs->exq++;
            rs->exc_left--;
            continue;
        } else {
            k = want;
            unpack(dst + done, rs->P, rs->bidx, k, rs->alpha);
            rs->bidx += k;
        }
        done += k;
    }
    size_t pos = 0;
    while (pos < cnt) {
        if (rs->run_left == 0) {
            varint_read(&rs->caseq, rs->end, &rs->run_left);
            rs->run_index++;
            continue;
        }
        size_t k = rs->run_left < cnt - pos ? (size_t)rs->run_left : cnt - pos;
        if (rs->run_index & 1)
            for (size_t j = pos; j < pos + k; j++)
                if ((uint8_t)(dst[j] - 'A') < 26) dst[j] |= 0x20;
        rs->run_left -= k;
        pos += k;
    }
}

int decode_block(const uint8_t *payload, size_t plen, uint8_t mode, int alpha, uint32_t out_len,
                 buf_t *out, uint32_t *out_crc, codec_scratch_t *s, block_stats_t *st, const char **why) {
    const uint8_t *p = payload, *end = payload + plen;
    uint64_t n, nev;
    if (varint_read(&p, end, &n) || varint_read(&p, end, &nev)) FAIL("truncated block header");
    if (n > out_len) FAIL("residue count exceeds block size");

    /* pass 1: validate events */
    const uint8_t *ev_p = p;
    uint64_t pos = 0, bytes = 0, records = 0;
    for (uint64_t i = 0; i < nev; i++) {
        uint64_t delta = 0, x = 0;
        if (p >= end) FAIL("truncated event list");
        uint8_t kind = *p++;
        unsigned el = kind & 3;
        if (el == 3 || (kind & ~7u)) FAIL("bad event kind");
        if (varint_read(&p, end, &delta) || varint_read(&p, end, &x)) FAIL("truncated event list");
        if (kind & EV_HEADER) {
            if (x > (uint64_t)(end - p)) FAIL("truncated header");
            p += x;
            pos += delta;
            bytes += delta + x + el;
            records++;
        } else {
            if (el == EOL_NONE) FAIL("bad line break");
            if (x && delta > (n - pos) / x) FAIL("line breaks exceed block");
            pos += delta * x;
            bytes += (delta + el) * x;
        }
        if (pos > n || bytes > out_len) FAIL("events exceed block");
    }
    bytes += n - pos;
    if (bytes != out_len) FAIL("block length mismatch");

    /* residues */
    const uint8_t *R = NULL;
    rstream_t rs;
    uint8_t *strip = NULL;
    size_t strip_lo = 0, strip_hi = 0;
    if (mode == MODE_RAW) {
        if ((uint64_t)(end - p) != n) FAIL("raw block has wrong length");
        R = p;
    } else if (mode == MODE_2BIT) {
        if (rs_init(&rs, p, end, (size_t)n, alpha, why)) return -1;
        s->a.len = 0;
        if (buf_reserve(&s->a, RES_STRIP)) FAIL("out of memory");
        strip = s->a.p;
    } else {
        FAIL("unknown block mode");
    }
#define PUT_RES(cnt) do { \
        size_t c_ = (size_t)(cnt); \
        if (R) { memcpy(o, R + rp, c_); o += c_; rp += c_; } \
        else while (c_) { \
            if (rp == strip_hi) { \
                size_t f_ = (size_t)n - rp < RES_STRIP ? (size_t)n - rp : RES_STRIP; \
                rs_fill(&rs, strip, f_); strip_lo = rp; strip_hi = rp + f_; \
            } \
            size_t k_ = strip_hi - rp < c_ ? strip_hi - rp : c_; \
            memcpy(o, strip + (rp - strip_lo), k_); o += k_; rp += k_; c_ -= k_; \
        } \
    } while (0)

    /* pass 2: replay events */
    out->len = 0;
    if (buf_reserve(out, out_len)) FAIL("out of memory");
    uint8_t *o = out->p, *cp = out->p;
    uint32_t crc = 0;
#define CRC_STRIP_FLUSH() do { \
        if (out_crc && (size_t)(o - cp) >= CRC_STRIP) { crc = crc32_update(crc, cp, (size_t)(o - cp)); cp = o; } \
    } while (0)
    size_t rp = 0;
    p = ev_p;
    for (uint64_t i = 0; i < nev; i++) {
        uint64_t delta = 0, x = 0;
        uint8_t kind = *p++;
        unsigned el = kind & 3;
        varint_read(&p, end, &delta);
        varint_read(&p, end, &x);
        if (kind & EV_HEADER) {
            PUT_RES(delta);
            memcpy(o, p, x); o += x; p += x;
            if (el == EOL_CRLF) *o++ = '\r';
            if (el) *o++ = '\n';
            CRC_STRIP_FLUSH();
        } else if (el == EOL_LF) {
            for (uint64_t k = 0; k < x; k++) {
                PUT_RES(delta);
                *o++ = '\n';
                CRC_STRIP_FLUSH();
            }
        } else {
            for (uint64_t k = 0; k < x; k++) {
                PUT_RES(delta);
                *o++ = '\r'; *o++ = '\n';
                CRC_STRIP_FLUSH();
            }
        }
    }
#undef CRC_STRIP_FLUSH
    PUT_RES(n - rp);
#undef PUT_RES
    out->len = (size_t)(o - out->p);
    if (out_crc) *out_crc = crc32_update(crc, cp, (size_t)(o - cp));
    st->residues = n;
    st->records = records;
    return 0;
}
