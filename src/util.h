/* util.h - buffers, varints, little-endian helpers, I/O and messages. */
#ifndef GENZ_UTIL_H
#define GENZ_UTIL_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include <sys/types.h>

/* ---- growable byte buffer ------------------------------------------- */
typedef struct {
    uint8_t *p;
    size_t len;
    size_t cap;
} buf_t;

int  buf_reserve(buf_t *b, size_t extra);   /* 0 ok, -1 out of memory */
void buf_free(buf_t *b);

static inline int buf_put(buf_t *b, const void *src, size_t n) {
    if (buf_reserve(b, n)) return -1;
    if (n) memcpy(b->p + b->len, src, n);
    b->len += n;
    return 0;
}

/* ---- LEB128 varints -------------------------------------------------- */
static inline size_t varint_len(uint64_t v) {
    size_t n = 1;
    while (v >= 0x80) { v >>= 7; n++; }
    return n;
}

static inline size_t varint_write(uint8_t *dst, uint64_t v) {
    size_t n = 0;
    while (v >= 0x80) { dst[n++] = (uint8_t)(v | 0x80); v >>= 7; }
    dst[n++] = (uint8_t)v;
    return n;
}

static inline int buf_put_varint(buf_t *b, uint64_t v) {
    if (buf_reserve(b, 10)) return -1;
    b->len += varint_write(b->p + b->len, v);
    return 0;
}

/* Returns 0 on success, -1 on truncated/overlong input. */
static inline int varint_read(const uint8_t **pp, const uint8_t *end, uint64_t *out) {
    const uint8_t *p = *pp;
    uint64_t v = 0;
    for (int shift = 0; shift < 64; shift += 7) {
        if (p >= end) return -1;
        uint8_t c = *p++;
        v |= (uint64_t)(c & 0x7f) << shift;
        if (!(c & 0x80)) { *pp = p; *out = v; return 0; }
    }
    return -1;
}

/* ---- little-endian fixed width ------------------------------------- */
static inline void put_u16(uint8_t *p, uint16_t v) { p[0] = (uint8_t)v; p[1] = (uint8_t)(v >> 8); }
static inline void put_u32(uint8_t *p, uint32_t v) { for (int i = 0; i < 4; i++) p[i] = (uint8_t)(v >> (8 * i)); }
static inline void put_u64(uint8_t *p, uint64_t v) { for (int i = 0; i < 8; i++) p[i] = (uint8_t)(v >> (8 * i)); }
static inline uint16_t get_u16(const uint8_t *p) { return (uint16_t)(p[0] | (p[1] << 8)); }
static inline uint32_t get_u32(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}
static inline uint64_t get_u64(const uint8_t *p) {
    uint64_t v = 0;
    for (int i = 7; i >= 0; i--) v = (v << 8) | p[i];
    return v;
}

/* ---- I/O --------------------------------------------------------------- */
/* Reads until n bytes or EOF. Returns bytes read, or -1 on error. */
ssize_t read_full(int fd, void *buf, size_t n);
/* Writes all n bytes. Returns 0 or -1 on error (errno set). */
int write_full(int fd, const void *buf, size_t n);

/* ---- messages -------------------------------------------------------- */
extern const char *g_prog;
extern int g_verbose;   /* -v */
extern int g_quiet;     /* -q */

void msg_error(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
void msg_warn(const char *fmt, ...)  __attribute__((format(printf, 1, 2)));
void msg_info(const char *fmt, ...)  __attribute__((format(printf, 1, 2)));

double now_seconds(void);
void format_size(char *dst, size_t cap, uint64_t bytes);

#endif
