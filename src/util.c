#define _POSIX_C_SOURCE 200809L
#include "util.h"

#include <errno.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>

const char *g_prog = "genz";
int g_verbose = 0;
int g_quiet = 0;

int buf_reserve(buf_t *b, size_t extra) {
    if (b->cap - b->len >= extra) return 0;
    size_t need = b->len + extra;
    if (need < b->len) return -1;                 /* overflow */
    size_t cap = b->cap ? b->cap : 4096;
    while (cap < need) {
        if (cap > SIZE_MAX / 2) { cap = need; break; }
        cap *= 2;
    }
    uint8_t *p = realloc(b->p, cap);
    if (!p) return -1;
    b->p = p;
    b->cap = cap;
    return 0;
}

void buf_free(buf_t *b) {
    free(b->p);
    b->p = NULL;
    b->len = b->cap = 0;
}

ssize_t read_full(int fd, void *buf, size_t n) {
    size_t got = 0;
    while (got < n) {
        ssize_t r = read(fd, (uint8_t *)buf + got, n - got);
        if (r < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        if (r == 0) break;
        got += (size_t)r;
    }
    return (ssize_t)got;
}

int write_full(int fd, const void *buf, size_t n) {
    const uint8_t *p = buf;
    while (n) {
        ssize_t w = write(fd, p, n);
        if (w < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        p += w;
        n -= (size_t)w;
    }
    return 0;
}

static void vmsg(const char *kind, const char *fmt, va_list ap) {
    char line[1024];
    int off = snprintf(line, sizeof line, "%s: %s", g_prog, kind);
    if (off < 0) off = 0;
    if ((size_t)off < sizeof line) vsnprintf(line + off, sizeof line - (size_t)off, fmt, ap);
    /* one fputs per message keeps lines from different threads intact */
    fputs(line, stderr);
    fputc('\n', stderr);
}

void msg_error(const char *fmt, ...) {
    va_list ap; va_start(ap, fmt); vmsg("error: ", fmt, ap); va_end(ap);
}
void msg_warn(const char *fmt, ...) {
    if (g_quiet) return;
    va_list ap; va_start(ap, fmt); vmsg("warning: ", fmt, ap); va_end(ap);
}
void msg_info(const char *fmt, ...) {
    if (g_quiet || !g_verbose) return;
    va_list ap; va_start(ap, fmt); vmsg("", fmt, ap); va_end(ap);
}

double now_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
}

void format_size(char *dst, size_t cap, uint64_t bytes) {
    const char *units[] = {"B", "KiB", "MiB", "GiB", "TiB"};
    double v = (double)bytes;
    int u = 0;
    while (v >= 1024.0 && u < 4) { v /= 1024.0; u++; }
    if (u == 0) snprintf(dst, cap, "%llu B", (unsigned long long)bytes);
    else snprintf(dst, cap, "%.2f %s", v, units[u]);
}
