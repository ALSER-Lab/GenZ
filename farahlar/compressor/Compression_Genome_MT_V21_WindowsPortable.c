/*
 * Compression_Genome_MT_V21.c
 *
 * Same compressed format as V13 (byte-identical output), new architecture:
 *
 * V21 final practical version (based on V17):
 *   - keeps V17's optimized AVX2/SSE 32-base packing and scalar fallbacks;
 *   - changes the default work chunk from 4 MB to 1 MB (best measured balance
 *     on the evaluation machine; still compile-time overrideable);
 *   - makes -t/--threads optional: when omitted, the program uses the number of
 *     logical processors reported by the operating system;
 *   - adds portability shims for Linux, macOS and native Windows builds.
 *   - Windows compatibility layer uses CriticalSection + Semaphore
 *     synchronization and GetSystemInfo for CPU detection, avoiding
 *     toolchain-specific CONDITION_VARIABLE declarations.
 *
 * Notes on portability:
 *   - Linux/macOS use POSIX threads.
 *   - Windows uses Win32 synchronization/thread primitives through a small
 *     compatibility layer. MinGW-w64 GCC/Clang can retain the AVX2 path.
 *     Other Windows compilers can still use the scalar fallback if AVX2
 *     multiversion support is unavailable.
 *
 *     reader (main thread) --> work queue --> N worker threads --> ordered writer thread
 *
 * What changed compared with V13
 *   1. No batches: reading, compressing and writing all run at the same time.
 *   2. The reader does almost no work. It reads raw blocks of CHUNK_SIZE bytes
 *      and cuts them at the end of a line. All parsing moved to the workers.
 *   3. Work items are chunks, not whole chromosomes, so every worker stays busy
 *      even when one chromosome is much bigger than the others.
 *   4. Workers parse in one pass: skip newlines, record ambiguous runs and pack
 *      A/C/G/T straight into 2-bit bytes. No sequence copy, no filtered copy,
 *      no open_memstream.
 *   5. The writer takes chunk results strictly in file order, joins the pieces
 *      of each chromosome (bit-shifting a piece that does not start on a byte
 *      boundary), merges ambiguous runs that cross chunk edges and writes the
 *      same bytes V13 writes.
 *   6. Memory is bounded: at most MAX_INFLIGHT chunks exist between reading and
 *      writing, whatever the chromosome sizes.
 *
 * Compressed format per FASTA record (unchanged from V13):
 *   >header\n
 *   #X,start,length\n        one line per run of an ambiguous letter, in order
 *   PAD=p LEN=n\n            n = number of A/C/G/T, p = padding bases (0-3)
 *   ceil(n/4) bytes           4 bases per byte, A=00 C=01 G=10 T=11, padded with T
 *   \n
 *
 * Only intended difference from V13: header lines longer than 65,535 characters.
 * V13 reads lines in 64 KB pieces, so it cut such headers and counted the rest
 * as sequence (shifting every annotation position). V21 keeps the whole header.
 *
 * Build (Linux/macOS):  gcc -O3 -pthread Compression_Genome_MT_V21.c -o compress_v21
 * Run:                  ./compress_v21 -i genome.fna -o genome.mt [-t 8]
 */

#define _GNU_SOURCE
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#ifndef _WIN32_WINNT
#define _WIN32_WINNT 0x0601
#endif
#ifndef WINVER
#define WINVER _WIN32_WINNT
#endif
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <io.h>
#include <process.h>

/* Minimal pthread-compatible layer used by the existing pipeline code. */
typedef HANDLE pthread_t;
typedef CRITICAL_SECTION pthread_mutex_t;

/*
 * Portable condition-variable replacement for native Windows.
 *
 * Some MinGW/w64devkit header configurations do not expose the Vista+
 * CONDITION_VARIABLE functions even when the runtime supports them.
 * To keep V21 buildable with those toolchains, implement the small subset
 * needed by this compressor using APIs available on much older Windows:
 * a semaphore plus an internal critical section.
 */
typedef struct {
    HANDLE sem;
    CRITICAL_SECTION lock;
    LONG waiters;
    LONG wakeups;
} pthread_cond_t;

typedef struct {
    void *(*fn)(void *);
    void *arg;
} win_thread_start_t;

static unsigned __stdcall win_thread_entry(void *vp) {
    win_thread_start_t *st = (win_thread_start_t *)vp;
    void *(*fn)(void *) = st->fn;
    void *arg = st->arg;
    free(st);
    (void)fn(arg);
    return 0;
}

static int pthread_mutex_init(pthread_mutex_t *m, const void *attr) {
    (void)attr;
    InitializeCriticalSection(m);
    return 0;
}
static int pthread_mutex_destroy(pthread_mutex_t *m) {
    DeleteCriticalSection(m);
    return 0;
}
static int pthread_mutex_lock(pthread_mutex_t *m) {
    EnterCriticalSection(m);
    return 0;
}
static int pthread_mutex_unlock(pthread_mutex_t *m) {
    LeaveCriticalSection(m);
    return 0;
}

static int pthread_cond_init(pthread_cond_t *c, const void *attr) {
    (void)attr;
    c->sem = CreateSemaphoreA(NULL, 0, LONG_MAX, NULL);
    if (!c->sem) return -1;
    InitializeCriticalSection(&c->lock);
    c->waiters = 0;
    c->wakeups = 0;
    return 0;
}

static int pthread_cond_destroy(pthread_cond_t *c) {
    DeleteCriticalSection(&c->lock);
    return CloseHandle(c->sem) ? 0 : -1;
}

static int pthread_cond_wait(pthread_cond_t *c, pthread_mutex_t *m) {
    EnterCriticalSection(&c->lock);
    ++c->waiters;
    LeaveCriticalSection(&c->lock);

    LeaveCriticalSection(m);
    DWORD rc = WaitForSingleObject(c->sem, INFINITE);
    EnterCriticalSection(m);

    EnterCriticalSection(&c->lock);
    --c->waiters;
    if (rc == WAIT_OBJECT_0 && c->wakeups > 0)
        --c->wakeups;
    LeaveCriticalSection(&c->lock);

    return rc == WAIT_OBJECT_0 ? 0 : -1;
}

static int pthread_cond_signal(pthread_cond_t *c) {
    int rc = 0;
    EnterCriticalSection(&c->lock);
    if (c->wakeups < c->waiters) {
        ++c->wakeups;
        if (!ReleaseSemaphore(c->sem, 1, NULL)) {
            --c->wakeups;
            rc = -1;
        }
    }
    LeaveCriticalSection(&c->lock);
    return rc;
}

static int pthread_cond_broadcast(pthread_cond_t *c) {
    int rc = 0;
    EnterCriticalSection(&c->lock);
    LONG n = c->waiters - c->wakeups;
    if (n > 0) {
        c->wakeups += n;
        if (!ReleaseSemaphore(c->sem, n, NULL)) {
            c->wakeups -= n;
            rc = -1;
        }
    }
    LeaveCriticalSection(&c->lock);
    return rc;
}
static int pthread_create(pthread_t *t, const void *attr,
                          void *(*fn)(void *), void *arg) {
    (void)attr;
    win_thread_start_t *st = (win_thread_start_t *)malloc(sizeof(*st));
    if (!st) return -1;
    st->fn = fn;
    st->arg = arg;
    uintptr_t h = _beginthreadex(NULL, 0, win_thread_entry, st, 0, NULL);
    if (!h) {
        free(st);
        return -1;
    }
    *t = (HANDLE)h;
    return 0;
}
static int pthread_join(pthread_t t, void **ret) {
    (void)ret;
    DWORD rc = WaitForSingleObject(t, INFINITE);
    CloseHandle(t);
    return rc == WAIT_OBJECT_0 ? 0 : -1;
}
#else
#include <pthread.h>
#include <unistd.h>
#endif

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define HAVE_X86_SIMD 1
#else
#define HAVE_X86_SIMD 0
#endif

/* Tunables (can be overridden at compile time with -DNAME=value). */
#ifndef CHUNK_SIZE
#define CHUNK_SIZE (1u * 1024u * 1024u) /* V21 default: 1 MB raw bytes per work item */
#endif
#ifndef INFLIGHT_PER_WORKER
#define INFLIGHT_PER_WORKER 2 /* chunks in flight per worker */
#endif
#ifndef INFLIGHT_EXTRA
#define INFLIGHT_EXTRA 4 /* plus this many, for reader/writer slack */
#endif
#ifndef INFLIGHT_MAX
#define INFLIGHT_MAX 128 /* hard cap on in-flight chunk objects */
#endif
#define STDIO_BUF (1024 * 1024)
#define RECORD_BUF_INIT (1024 * 1024)

/* ------------------------------------------------------------------------ */
/* Portability helpers                                                       */
/* ------------------------------------------------------------------------ */

static int portable_open_read(const char *path) {
#ifdef _WIN32
    return _open(path, _O_RDONLY | _O_BINARY);
#else
    return open(path, O_RDONLY);
#endif
}

static int portable_close(int fd) {
#ifdef _WIN32
    return _close(fd);
#else
    return close(fd);
#endif
}

static long portable_read(int fd, void *buf, size_t n) {
#ifdef _WIN32
    if (n > (size_t)INT_MAX) n = (size_t)INT_MAX;
    return (long)_read(fd, buf, (unsigned int)n);
#else
    return (long)read(fd, buf, n);
#endif
}

static const void *portable_memrchr(const void *s, int ch, size_t n) {
    const unsigned char *p = (const unsigned char *)s + n;
    unsigned char c = (unsigned char)ch;
    while (n--) {
        --p;
        if (*p == c) return p;
    }
    return NULL;
}

static size_t portable_fwrite(const void *ptr, size_t size, size_t nmemb, FILE *f) {
#if defined(__linux__)
    return fwrite_unlocked(ptr, size, nmemb, f);
#else
    return fwrite(ptr, size, nmemb, f);
#endif
}

static void advise_sequential(int fd) {
#if defined(__linux__) && defined(POSIX_FADV_SEQUENTIAL)
    (void)posix_fadvise(fd, 0, 0, POSIX_FADV_SEQUENTIAL);
#elif defined(__APPLE__) && defined(F_RDAHEAD)
    (void)fcntl(fd, F_RDAHEAD, 1);
#else
    (void)fd;
#endif
}

static int detect_worker_count(void) {
#ifdef _WIN32
    SYSTEM_INFO si;
    GetSystemInfo(&si);
    DWORD n = si.dwNumberOfProcessors;
    if (n == 0) return 1;
    if (n > (DWORD)INT_MAX) return INT_MAX;
    return (int)n;
#else
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    if (n < 1) return 1;
    if (n > INT_MAX) return INT_MAX;
    return (int)n;
#endif
}

/* ------------------------------------------------------------------------ */
/* Character classes                                                         */
/* ------------------------------------------------------------------------ */

/* 0..3 = A,C,G,T (either case). All other classes have bit 2 set. */
enum { K_AMB = 4, K_NL = 5, K_CR = 6, K_OTHER = 7 };

static unsigned char cls[256];    /* byte -> class */
static unsigned char amb_up[256]; /* ambiguous byte -> uppercase letter, else 0 */

/* V21: enabled at runtime only when this CPU/compiler supports AVX2. */
static int use_avx2 = 0;

#if HAVE_X86_SIMD && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("avx2")))
static int pack32_avx2(const unsigned char *p, uint64_t *packed_le) {
    /*
     * V17 improvement over V16:
     *   - validate/map 32 ASCII bases with two byte-shuffle lookup tables;
     *   - pack all 32 2-bit codes into 8 output bytes with vector multiply-adds;
     *   - no temporary 32-byte code array and no scalar 8-iteration packing loop.
     */
    const __m256i case_mask = _mm256_set1_epi8((char)0xDF);
    const __m256i nibble_mask = _mm256_set1_epi8(0x0F);

    const __m256i expected_lut = _mm256_setr_epi8(
        0, 'A', 0, 'C', 'T', 0, 0, 'G', 0, 0, 0, 0, 0, 0, 0, 0,
        0, 'A', 0, 'C', 'T', 0, 0, 'G', 0, 0, 0, 0, 0, 0, 0, 0);
    const __m256i code_lut = _mm256_setr_epi8(
        0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0);

    const __m256i weights = _mm256_setr_epi8(
        64,16,4,1, 64,16,4,1, 64,16,4,1, 64,16,4,1,
        64,16,4,1, 64,16,4,1, 64,16,4,1, 64,16,4,1);
    const __m256i ones16 = _mm256_set1_epi16(1);

    __m256i x = _mm256_loadu_si256((const __m256i *)p);
    __m256i u = _mm256_and_si256(x, case_mask);
    __m256i nibble = _mm256_and_si256(u, nibble_mask);

    __m256i expected = _mm256_shuffle_epi8(expected_lut, nibble);
    __m256i valid = _mm256_cmpeq_epi8(u, expected);
    if ((unsigned)_mm256_movemask_epi8(valid) != 0xFFFFFFFFu)
        return 0;

    __m256i code = _mm256_shuffle_epi8(code_lut, nibble);

    /* Pairwise: c0*64+c1*16, c2*4+c3, ... */
    __m256i pair16 = _mm256_maddubs_epi16(code, weights);
    /* Add adjacent 16-bit partials -> eight packed values (0..255). */
    __m256i packed32 = _mm256_madd_epi16(pair16, ones16);

    __m128i lo = _mm256_castsi256_si128(packed32);
    __m128i hi = _mm256_extracti128_si256(packed32, 1);
    __m128i packed16 = _mm_packus_epi32(lo, hi);
    __m128i packed8 = _mm_packus_epi16(packed16, _mm_setzero_si128());

    /* First 8 bytes are exactly the encoding of the 32 input bases.
     * _mm_storel_epi64 is supported consistently by GCC/Clang on
     * Linux, macOS/Intel and MinGW-w64. */
    _mm_storel_epi64((__m128i *)(void *)packed_le, packed8);
    return 1;
}
#endif

static void init_tables(void) {
    for (int i = 0; i < 256; ++i) {
        cls[i] = K_OTHER;
        amb_up[i] = 0;
    }
    cls['A'] = cls['a'] = 0;
    cls['C'] = cls['c'] = 1;
    cls['G'] = cls['g'] = 2;
    cls['T'] = cls['t'] = 3;
    /* Same ambiguous set as V13: "NMKRYSWBDHVnmkryswbdhv" */
    for (const char *q = "NMKRYSWBDHV"; *q; ++q) {
        unsigned char up = (unsigned char)*q;
        unsigned char lo = (unsigned char)(*q + ('a' - 'A'));
        cls[up] = cls[lo] = K_AMB;
        amb_up[up] = amb_up[lo] = up;
    }
    cls['\n'] = K_NL;
    cls['\r'] = K_CR;
}

/* ------------------------------------------------------------------------ */
/* Work items                                                                */
/* ------------------------------------------------------------------------ */

typedef struct {
    size_t start; /* position inside its piece */
    size_t len;
    unsigned char ch; /* uppercase ambiguous letter */
} Run;

/* A piece is the part of one FASTA record that lies inside one chunk. */
typedef struct {
    int has_header; /* 1 = this piece starts a new record */
    size_t header_off, header_len;
    size_t nchars;     /* sequence positions ('\n' and '\r' are not positions) */
    size_t nbases;     /* A/C/G/T count */
    size_t packed_off; /* packed bytes of this piece start here in chunk->packed */
    size_t run_first, run_count;
} Piece;

typedef struct Chunk {
    size_t seq;        /* position in the file (0, 1, 2, ...) */
    int at_line_start; /* raw[0] is the first byte of a line */
    int status;        /* 0 = ok, -1 = worker failed */

    char *raw; /* raw FASTA bytes */
    size_t raw_len, raw_cap;

    /* results, filled by a worker */
    Piece *pieces;
    size_t npieces, pieces_cap;
    unsigned char *packed;
    size_t packed_len, packed_cap;
    Run *runs;
    size_t nruns, runs_cap;
    char *hdr;
    size_t hdr_len, hdr_cap;

    struct Chunk *next; /* link for the work queue and the free list */
} Chunk;

/* Grow (ptr, cap) to hold at least `need` elements; jumps to `oom` on failure. */
#define ENSURE_CAP(ptr, cap, need)                                   \
    do {                                                             \
        if ((need) > (cap)) {                                        \
            size_t nc_ = (cap) ? (cap) : 16;                         \
            while (nc_ < (need)) nc_ *= 2;                           \
            void *t_ = realloc((ptr), nc_ * sizeof(*(ptr)));         \
            if (!t_) goto oom;                                       \
            (ptr) = t_;                                              \
            (cap) = nc_;                                             \
        }                                                            \
    } while (0)

/* Start a new piece. `raw_left` = raw bytes left in the chunk after this point. */
static Piece *open_piece(Chunk *c, const unsigned char *h, size_t hlen, size_t raw_left) {
    ENSURE_CAP(c->pieces, c->pieces_cap, c->npieces + 1);
    /* A piece packs at most raw_left/4 + 1 bytes. */
    ENSURE_CAP(c->packed, c->packed_cap, c->packed_len + raw_left / 4 + 2);
    if (h) ENSURE_CAP(c->hdr, c->hdr_cap, c->hdr_len + hlen + 1);

    Piece *pc = &c->pieces[c->npieces++];
    memset(pc, 0, sizeof(*pc));
    if (h) {
        memcpy(c->hdr + c->hdr_len, h, hlen);
        pc->has_header = 1;
        pc->header_off = c->hdr_len;
        pc->header_len = hlen;
        c->hdr_len += hlen;
    }
    pc->packed_off = c->packed_len;
    pc->run_first = c->nruns;
    return pc;
oom:
    return NULL;
}

static int add_run(Chunk *c, unsigned char ch, size_t start, size_t len) {
    ENSURE_CAP(c->runs, c->runs_cap, c->nruns + 1);
    c->runs[c->nruns].start = start;
    c->runs[c->nruns].len = len;
    c->runs[c->nruns].ch = ch;
    c->nruns++;
    return 0;
oom:
    return -1;
}

/*
 * Parse one chunk in a single pass.
 * The chunk never splits a header line (the reader guarantees that), but it
 * may start or end in the middle of a sequence line.
 */
static int process_chunk(Chunk *c) {
    const unsigned char *p = (const unsigned char *)c->raw;
    const unsigned char *const end = p + c->raw_len;

    c->npieces = 0;
    c->packed_len = 0;
    c->nruns = 0;
    c->hdr_len = 0;

    /* State of the current piece. acc holds `nacc` (0-3) pending bases, 2 bits each. */
    size_t coord = 0, nbases = 0;
    unsigned acc = 0, nacc = 0;

    /* The first piece continues whatever record was open before this chunk. */
    Piece *pc = open_piece(c, NULL, 0, c->raw_len);
    if (!pc) return -1;
    unsigned char *out = c->packed + pc->packed_off;

#define CLOSE_PIECE()                                                     \
    do {                                                                  \
        if (nacc) *out++ = (unsigned char)(acc << (2 * (4 - nacc)));      \
        pc->nchars = coord;                                               \
        pc->nbases = nbases;                                              \
        c->packed_len = (size_t)(out - c->packed);                        \
        pc->run_count = c->nruns - pc->run_first;                         \
    } while (0)

    int at_ls = c->at_line_start;
    while (p < end) {
        if (at_ls) {
            at_ls = 0;
            if (*p == '>') {
                /* Header line: text up to the first '\r' or '\n' (as V13). */
                CLOSE_PIECE();
                const unsigned char *nl = memchr(p, '\n', (size_t)(end - p));
                const unsigned char *le = nl ? nl : end;
                const unsigned char *cr = memchr(p, '\r', (size_t)(le - p));
                const unsigned char *he = cr ? cr : le;
                const unsigned char *next = nl ? nl + 1 : end;
                pc = open_piece(c, p, (size_t)(he - p), (size_t)(end - next));
                if (!pc) return -1;
                out = c->packed + pc->packed_off;
                coord = nbases = 0;
                acc = nacc = 0;
                p = next;
                at_ls = 1;
                continue;
            }
        }

        /* V17 AVX2 path: validate, map and fully pack 32 A/C/G/T bases in parallel. */
#if HAVE_X86_SIMD && (defined(__GNUC__) || defined(__clang__))
        while (use_avx2 && end - p >= 32) {
            uint64_t packed_le;
            if (!pack32_avx2(p, &packed_le))
                break;

            if (nacc == 0) {
                memcpy(out, &packed_le, 8);
                out += 8;
            } else {
                /* Merge the pending 1-3 bases with all 8 packed bytes at once. */
                unsigned shift = 2 * nacc;
                unsigned mask = (1u << shift) - 1u;
                uint64_t x = __builtin_bswap64(packed_le);
                uint64_t y = ((uint64_t)acc << (64 - shift)) | (x >> shift);
                uint64_t y_le = __builtin_bswap64(y);
                memcpy(out, &y_le, 8);
                out += 8;
                acc = (unsigned)(x & mask);
            }

            p += 32;
            coord += 32;
            nbases += 32;
        }
#endif

        /* Portable scalar fallback: 8 bases at a time. */
        while (end - p >= 8) {
            unsigned a0 = cls[p[0]], a1 = cls[p[1]];
            unsigned a2 = cls[p[2]], a3 = cls[p[3]];
            unsigned a4 = cls[p[4]], a5 = cls[p[5]];
            unsigned a6 = cls[p[6]], a7 = cls[p[7]];

            if ((a0 | a1 | a2 | a3 | a4 | a5 | a6 | a7) & 4u)
                break;

            unsigned v0 = (a0 << 6) | (a1 << 4) | (a2 << 2) | a3;
            unsigned v1 = (a4 << 6) | (a5 << 4) | (a6 << 2) | a7;

            if (nacc == 0) {
                *out++ = (unsigned char)v0;
                *out++ = (unsigned char)v1;
            } else {
                unsigned shift = 2 * nacc;
                unsigned mask = (1u << shift) - 1u;

                *out++ = (unsigned char)((acc << (8 - shift)) | (v0 >> shift));
                acc = v0 & mask;

                *out++ = (unsigned char)((acc << (8 - shift)) | (v1 >> shift));
                acc = v1 & mask;
            }

            p += 8;
            coord += 8;
            nbases += 8;
        }

        /* Original 4-base path remains as a fallback near boundaries. */
        while (end - p >= 4) {
            unsigned a = cls[p[0]], b = cls[p[1]], g = cls[p[2]], d = cls[p[3]];
            if ((a | b | g | d) & 4u) break;
            unsigned v = (a << 6) | (b << 4) | (g << 2) | d;
            if (nacc == 0) {
                *out++ = (unsigned char)v;
            } else {
                unsigned shift = 2 * nacc;
                *out++ = (unsigned char)((acc << (8 - shift)) | (v >> shift));
                acc = v & ((1u << shift) - 1u);
            }
            p += 4;
            coord += 4;
            nbases += 4;
        }
        if (p >= end) break;

        /* Slow path: one byte. */
        unsigned k = cls[*p];
        if (k < 4) {
            acc = (acc << 2) | k;
            if (++nacc == 4) {
                *out++ = (unsigned char)acc;
                acc = 0;
                nacc = 0;
            }
            ++p;
            ++coord;
            ++nbases;
        } else if (k == K_NL) {
            ++p;
            at_ls = 1;
        } else if (k == K_CR) {
            ++p;
        } else if (k == K_AMB) {
            /* A run of the same ambiguous letter (any case). Newlines do not end
             * it, because V13 removes them before scanning; a header does. */
            unsigned char up = amb_up[*p];
            size_t start = coord, len = 1;
            ++p;
            while (p < end) {
                unsigned char x = *p;
                if (amb_up[x] == up) {
                    ++len;
                    ++p;
                } else if (x == '\r') {
                    ++p;
                } else if (x == '\n' && !(p + 1 < end && p[1] == '>')) {
                    ++p;
                } else {
                    break;
                }
            }
            if (add_run(c, up, start, len) != 0) return -1;
            coord += len;
        } else {
            /* Any other character: counts as a position but is not stored. */
            ++p;
            ++coord;
        }
    }
    CLOSE_PIECE();
#undef CLOSE_PIECE
    return 0;
}

/* ------------------------------------------------------------------------ */
/* Ordered writer                                                            */
/* ------------------------------------------------------------------------ */

typedef struct {
    FILE *out;
    int open;      /* a record is open */
    size_t nchars; /* positions so far in the open record */
    size_t nbases; /* bases so far in the open record */
    unsigned char *buf; /* packed bytes of the open record */
    size_t buf_cap;
    int has_run; /* pending ambiguous run (may continue in the next piece) */
    unsigned char run_ch;
    size_t run_start, run_len;
} Writer;

static inline uint64_t load_be64(const unsigned char *p) {
    uint64_t v;
    memcpy(&v, p, 8);
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    v = __builtin_bswap64(v);
#endif
    return v;
}

static inline void store_be64(unsigned char *p, uint64_t v) {
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    v = __builtin_bswap64(v);
#endif
    memcpy(p, &v, 8);
}

static char *put_uint(char *q, size_t v) {
    char tmp[24];
    int n = 0;
    do {
        tmp[n++] = (char)('0' + v % 10);
        v /= 10;
    } while (v);
    while (n) *q++ = tmp[--n];
    return q;
}

static int w_write(Writer *w, const void *data, size_t n) {
    return portable_fwrite(data, 1, n, w->out) == n ? 0 : -1;
}

static int w_emit_run(Writer *w) {
    char line[64];
    char *q = line;
    *q++ = '#';
    *q++ = (char)w->run_ch;
    *q++ = ',';
    q = put_uint(q, w->run_start);
    *q++ = ',';
    q = put_uint(q, w->run_len);
    *q++ = '\n';
    w->has_run = 0;
    return w_write(w, line, (size_t)(q - line));
}

static int w_add_runs(Writer *w, const Run *r, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        if (w->has_run) {
            /* Same letter continuing straight across a chunk edge: one run. */
            if (r[i].start == 0 && r[i].ch == w->run_ch &&
                w->run_start + w->run_len == w->nchars) {
                w->run_len += r[i].len;
                continue;
            }
            if (w_emit_run(w) != 0) return -1;
        }
        w->has_run = 1;
        w->run_ch = r[i].ch;
        w->run_start = w->nchars + r[i].start;
        w->run_len = r[i].len;
    }
    return 0;
}

/* Append `nb` packed bases to the open record. Unused low bits of the last
 * byte are zero in both src and w->buf. */
static int w_add_packed(Writer *w, const unsigned char *src, size_t nb) {
    if (nb == 0) return 0;
    size_t nbytes = (nb + 3) / 4;
    size_t have = (w->nbases + 3) / 4;
    unsigned r = (unsigned)(w->nbases & 3); /* bases already in the last byte */

    size_t need = have + nbytes + 16;
    if (need > w->buf_cap) {
        size_t nc = w->buf_cap ? w->buf_cap : RECORD_BUF_INIT;
        while (nc < need) nc *= 2;
        unsigned char *t = realloc(w->buf, nc);
        if (!t) return -1;
        w->buf = t;
        w->buf_cap = nc;
    }

    if (r == 0) {
        memcpy(w->buf + have, src, nbytes);
    } else {
        unsigned s = 2 * r; /* bits already used in the last byte */
        unsigned char *dst = w->buf + have - 1;
        unsigned acc = *dst;
        size_t i = 0;
        for (; i + 8 <= nbytes; i += 8) {
            uint64_t v = load_be64(src + i);
            store_be64(dst, ((uint64_t)acc << 56) | (v >> s));
            dst += 8;
            acc = (unsigned)((v << (8 - s)) & 0xFF);
        }
        for (; i < nbytes; ++i) {
            unsigned v = src[i];
            *dst++ = (unsigned char)(acc | (v >> s));
            acc = (v << (8 - s)) & 0xFF;
        }
        *dst = (unsigned char)acc;
    }
    w->nbases += nb;
    return 0;
}

static int w_finish_record(Writer *w) {
    if (w->has_run && w_emit_run(w) != 0) return -1;

    size_t nb = w->nbases;
    size_t nbytes = (nb + 3) / 4;
    size_t pad = (4 - nb % 4) % 4;
    if (nb & 3) w->buf[nbytes - 1] |= (unsigned char)(0xFFu >> (2 * (nb & 3))); /* pad with T */

    char line[80];
    char *q = line;
    memcpy(q, "PAD=", 4);
    q += 4;
    q = put_uint(q, pad);
    memcpy(q, " LEN=", 5);
    q += 5;
    q = put_uint(q, nb);
    *q++ = '\n';
    if (w_write(w, line, (size_t)(q - line)) != 0) return -1;
    if (nbytes && w_write(w, w->buf, nbytes) != 0) return -1;
    if (w_write(w, "\n", 1) != 0) return -1;

    w->open = 0;
    w->nchars = 0;
    w->nbases = 0;
    return 0;
}

static int w_start_record(Writer *w, const char *h, size_t hlen) {
    if (w_write(w, h, hlen) != 0 || w_write(w, "\n", 1) != 0) return -1;
    w->open = 1;
    w->nchars = 0;
    w->nbases = 0;
    w->has_run = 0;
    return 0;
}

static int w_consume(Writer *w, const Chunk *c) {
    for (size_t i = 0; i < c->npieces; ++i) {
        const Piece *pc = &c->pieces[i];
        if (pc->has_header) {
            if (w->open && w_finish_record(w) != 0) return -1;
            if (w_start_record(w, c->hdr + pc->header_off, pc->header_len) != 0) return -1;
        } else if (!w->open) {
            continue; /* text before the first header is ignored, as in V13 */
        }
        if (w_add_runs(w, c->runs + pc->run_first, pc->run_count) != 0) return -1;
        if (w_add_packed(w, c->packed + pc->packed_off, pc->nbases) != 0) return -1;
        w->nchars += pc->nchars;
    }
    return 0;
}

/* ------------------------------------------------------------------------ */
/* Pipeline                                                                  */
/* ------------------------------------------------------------------------ */

typedef struct {
    pthread_mutex_t mu;
    pthread_cond_t cv_work;  /* workers: queue not empty, or reading finished */
    pthread_cond_t cv_free;  /* reader: a chunk object is free */
    pthread_cond_t cv_ready; /* writer: a finished chunk arrived */

    Chunk *q_head, *q_tail; /* chunks waiting for a worker (FIFO) */
    Chunk *free_list;       /* chunk objects ready for reuse */
    Chunk **ready;          /* finished chunks, slot = seq % ring */
    size_t ring;            /* = number of chunk objects */

    size_t total_chunks; /* valid once reader_done is set */
    int reader_done;
    int failed;

    Writer writer;
    int writer_rc;
} Pipe;

static void pipe_fail(Pipe *pp) {
    pthread_mutex_lock(&pp->mu);
    pp->failed = 1;
    pthread_cond_broadcast(&pp->cv_work);
    pthread_cond_broadcast(&pp->cv_free);
    pthread_cond_broadcast(&pp->cv_ready);
    pthread_mutex_unlock(&pp->mu);
}

static void *worker_main(void *arg) {
    Pipe *pp = arg;
    for (;;) {
        pthread_mutex_lock(&pp->mu);
        while (!pp->q_head && !pp->reader_done && !pp->failed)
            pthread_cond_wait(&pp->cv_work, &pp->mu);
        if (pp->failed || !pp->q_head) {
            pthread_mutex_unlock(&pp->mu);
            return NULL;
        }
        Chunk *c = pp->q_head;
        pp->q_head = c->next;
        if (!pp->q_head) pp->q_tail = NULL;
        pthread_mutex_unlock(&pp->mu);

        c->status = process_chunk(c);

        pthread_mutex_lock(&pp->mu);
        pp->ready[c->seq % pp->ring] = c;
        pthread_cond_signal(&pp->cv_ready);
        pthread_mutex_unlock(&pp->mu);
    }
}

static void *writer_main(void *arg) {
    Pipe *pp = arg;
    Writer *w = &pp->writer;
    size_t next = 0;
    int rc = 0;

    for (;;) {
        pthread_mutex_lock(&pp->mu);
        Chunk *c;
        while (!(c = pp->ready[next % pp->ring]) && !pp->failed &&
               !(pp->reader_done && next == pp->total_chunks))
            pthread_cond_wait(&pp->cv_ready, &pp->mu);
        if (pp->failed) {
            pthread_mutex_unlock(&pp->mu);
            rc = -1;
            break;
        }
        if (!c) { /* everything has been written */
            pthread_mutex_unlock(&pp->mu);
            break;
        }
        pp->ready[next % pp->ring] = NULL;
        pthread_mutex_unlock(&pp->mu);

        int bad = (c->status != 0) || (w_consume(w, c) != 0);

        pthread_mutex_lock(&pp->mu);
        c->next = pp->free_list; /* chunk object (and its buffers) reused */
        pp->free_list = c;
        pthread_cond_signal(&pp->cv_free);
        pthread_mutex_unlock(&pp->mu);

        if (bad) {
            rc = -1;
            break;
        }
        ++next;
    }

    if (rc == 0 && w->open) rc = w_finish_record(w);
    if (rc == 0 && fflush(w->out) != 0) rc = -1;
    pp->writer_rc = rc;
    if (rc != 0) pipe_fail(pp);
    return NULL;
}

/* ------------------------------------------------------------------------ */
/* Reader (main thread)                                                      */
/* ------------------------------------------------------------------------ */

static long read_full(int fd, char *buf, size_t want) {
    size_t got = 0;
    while (got < want) {
        long n = portable_read(fd, buf + got, want - got);
        if (n < 0) {
            if (errno == EINTR) continue;
            return -1;
        }
        if (n == 0) break;
        got += (size_t)n;
    }
    return (long)got;
}

static Chunk *acquire_chunk(Pipe *pp) {
    pthread_mutex_lock(&pp->mu);
    while (!pp->free_list && !pp->failed) pthread_cond_wait(&pp->cv_free, &pp->mu);
    Chunk *c = pp->failed ? NULL : pp->free_list;
    if (c) pp->free_list = c->next;
    pthread_mutex_unlock(&pp->mu);
    return c;
}

static void return_chunk(Pipe *pp, Chunk *c) {
    pthread_mutex_lock(&pp->mu);
    c->next = pp->free_list;
    pp->free_list = c;
    pthread_mutex_unlock(&pp->mu);
}

static void submit_chunk(Pipe *pp, Chunk *c) {
    pthread_mutex_lock(&pp->mu);
    c->next = NULL;
    if (pp->q_tail)
        pp->q_tail->next = c;
    else
        pp->q_head = c;
    pp->q_tail = c;
    pthread_cond_signal(&pp->cv_work);
    pthread_mutex_unlock(&pp->mu);
}

static int ensure_raw(Chunk *c, size_t need) {
    if (c->raw_cap >= need) return 0;
    char *t = realloc(c->raw, need);
    if (!t) return -1;
    c->raw = t;
    c->raw_cap = need;
    return 0;
}

/* Read the whole input and hand it to the workers. Returns 0 or -1. */
static int run_reader(Pipe *pp, int fd, size_t *total_out) {
    char *carry = NULL; /* start of a line that did not fit in the last chunk */
    size_t carry_len = 0, carry_cap = 0;
    int eof = 0, at_ls = 1, rc = 0;
    size_t seq = 0;

    for (;;) {
        if (eof && carry_len == 0) break;

        Chunk *c = acquire_chunk(pp);
        if (!c) {
            rc = -1;
            break;
        }
        if (ensure_raw(c, CHUNK_SIZE) != 0) {
            return_chunk(pp, c);
            rc = -1;
            break;
        }

        if (carry_len) memcpy(c->raw, carry, carry_len);
        size_t filled = carry_len;
        carry_len = 0;
        if (!eof) {
            long n = read_full(fd, c->raw + filled, CHUNK_SIZE - filled);
            if (n < 0) {
                fprintf(stderr, "Read error\n");
                return_chunk(pp, c);
                rc = -1;
                break;
            }
            filled += (size_t)n;
            if (filled < CHUNK_SIZE) eof = 1;
        }
        if (filled == 0) {
            return_chunk(pp, c);
            break;
        }

        size_t cut = filled;
        if (!eof) {
            char *nl = (char *)portable_memrchr(c->raw, '\n', filled);
            if (nl) {
                cut = (size_t)(nl - c->raw) + 1; /* cut after the last full line */
            } else if (at_ls && c->raw[0] == '>') {
                /* A header line longer than CHUNK_SIZE: keep reading until it
                 * ends, so a header is never split between two chunks. */
                for (;;) {
                    if (ensure_raw(c, filled + CHUNK_SIZE) != 0) {
                        rc = -1;
                        break;
                    }
                    long n = read_full(fd, c->raw + filled, CHUNK_SIZE);
                    if (n < 0) {
                        fprintf(stderr, "Read error\n");
                        rc = -1;
                        break;
                    }
                    char *nl2 = memchr(c->raw + filled, '\n', (size_t)n);
                    filled += (size_t)n;
                    if ((size_t)n < CHUNK_SIZE) eof = 1;
                    if (nl2) {
                        cut = (size_t)(nl2 - c->raw) + 1;
                        break;
                    }
                    if (eof) {
                        cut = filled;
                        break;
                    }
                }
                if (rc != 0) {
                    return_chunk(pp, c);
                    break;
                }
            }
            /* else: one very long sequence line; cutting inside it is fine */
        }

        /* Keep the unfinished last line for the next chunk. */
        size_t rest = filled - cut;
        if (rest > carry_cap) {
            char *t = realloc(carry, rest);
            if (!t) {
                return_chunk(pp, c);
                rc = -1;
                break;
            }
            carry = t;
            carry_cap = rest;
        }
        if (rest) memcpy(carry, c->raw + cut, rest);
        carry_len = rest;

        c->raw_len = cut;
        c->at_line_start = at_ls;
        c->seq = seq++;
        at_ls = (c->raw[cut - 1] == '\n');
        submit_chunk(pp, c);
    }

    free(carry);
    *total_out = seq;
    return rc;
}

/* ------------------------------------------------------------------------ */
/* Command line (same options as V13)                                        */
/* ------------------------------------------------------------------------ */

static void print_usage(const char *program_name) {
    fprintf(stderr, "\nFASTA Multithreaded Compressor (V21)\n");
    fprintf(stderr, "Final practical version: V17 SIMD + 1 MB default chunks + portable runtime.\n\n");
    fprintf(stderr, "USAGE\n");
    fprintf(stderr, "  %s -i INPUT [-o OUTPUT] [-t THREADS]\n", program_name);
    fprintf(stderr, "  %s --input INPUT [--output OUTPUT] [--threads THREADS]\n", program_name);
    fprintf(stderr, "  %s -h | --help\n\n", program_name);
    fprintf(stderr, "OPTIONS\n");
    fprintf(stderr, "  -i, --input FILE      FASTA file to compress\n");
    fprintf(stderr, "  -o, --output FILE     Output file (stdout if omitted)\n");
    fprintf(stderr, "  -t, --threads N       Worker threads (> 0)\n");
    fprintf(stderr, "                        If omitted, use detected logical CPU count\n");
    fprintf(stderr, "  -h, --help            Show this help page\n");
}

static int parse_args(int argc, char **argv, char **input, char **output, int *threads) {
    *input = NULL;
    *output = NULL;
    *threads = 0; /* 0 means automatic */

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help")) {
            print_usage(argv[0]);
            exit(0);
        } else if (!strcmp(argv[i], "-i") || !strcmp(argv[i], "--input")) {
            if (++i >= argc) return -1;
            *input = argv[i];
        } else if (!strcmp(argv[i], "-o") || !strcmp(argv[i], "--output")) {
            if (++i >= argc) return -1;
            *output = argv[i];
        } else if (!strcmp(argv[i], "-t") || !strcmp(argv[i], "--threads")) {
            if (++i >= argc) return -1;
            char *end = NULL;
            long n = strtol(argv[i], &end, 10);
            if (!argv[i][0] || (end && *end) || n <= 0 || n > INT_MAX) return -1;
            *threads = (int)n;
        } else {
            return -1;
        }
    }
    return *input ? 0 : -1;
}

int main(int argc, char **argv) {
    char *input = NULL, *output = NULL;
    int nworkers = 0;
    if (parse_args(argc, argv, &input, &output, &nworkers) != 0) {
        print_usage(argv[0]);
        return 1;
    }
    if (nworkers == 0) {
        nworkers = detect_worker_count();
        fprintf(stderr, "Threads not specified: using %d logical CPU(s).\n", nworkers);
    }
    init_tables();

#if HAVE_X86_SIMD && (defined(__GNUC__) || defined(__clang__))
    __builtin_cpu_init();
    use_avx2 = __builtin_cpu_supports("avx2") ? 1 : 0;
#endif

    int fd = portable_open_read(input);
    if (fd < 0) {
        fprintf(stderr, "Input file open error: %s\n", input);
        return 1;
    }
    advise_sequential(fd);

    FILE *fout = stdout;
#ifdef _WIN32
    if (!output) {
        _setmode(_fileno(stdout), _O_BINARY);
    }
#endif
    if (output) {
        fout = fopen(output, "wb");
        if (!fout) {
            fprintf(stderr, "Output file open error: %s\n", output);
            portable_close(fd);
            return 1;
        }
    }
    setvbuf(fout, NULL, _IOFBF, STDIO_BUF);

    size_t inflight = (size_t)nworkers * INFLIGHT_PER_WORKER + INFLIGHT_EXTRA;
    if (inflight > INFLIGHT_MAX) inflight = INFLIGHT_MAX;

    Pipe pp;
    memset(&pp, 0, sizeof(pp));
    pthread_mutex_init(&pp.mu, NULL);
    pthread_cond_init(&pp.cv_work, NULL);
    pthread_cond_init(&pp.cv_free, NULL);
    pthread_cond_init(&pp.cv_ready, NULL);
    pp.ring = inflight;
    pp.writer.out = fout;

    int rc = 0;
    Chunk *chunks = calloc(inflight, sizeof(Chunk));
    pp.ready = calloc(inflight, sizeof(Chunk *));
    pthread_t *workers = calloc((size_t)nworkers, sizeof(pthread_t));
    pthread_t writer;
    int writer_started = 0, nstarted = 0;

    if (!chunks || !pp.ready || !workers) {
        fprintf(stderr, "Memory allocation error\n");
        rc = 1;
        goto done;
    }
    for (size_t i = 0; i < inflight; ++i) {
        chunks[i].next = pp.free_list;
        pp.free_list = &chunks[i];
    }

    if (pthread_create(&writer, NULL, writer_main, &pp) != 0) {
        fprintf(stderr, "Thread creation failed\n");
        rc = 1;
        goto done;
    }
    writer_started = 1;
    for (int i = 0; i < nworkers; ++i) {
        if (pthread_create(&workers[i], NULL, worker_main, &pp) != 0) {
            fprintf(stderr, "Thread creation failed\n");
            rc = 1;
            pipe_fail(&pp);
            break;
        }
        nstarted++;
    }

    if (rc == 0) {
        size_t total = 0;
        if (run_reader(&pp, fd, &total) != 0) {
            rc = 1;
            pipe_fail(&pp);
        } else {
            pthread_mutex_lock(&pp.mu);
            pp.total_chunks = total;
            pp.reader_done = 1;
            pthread_cond_broadcast(&pp.cv_work);
            pthread_cond_broadcast(&pp.cv_ready);
            pthread_mutex_unlock(&pp.mu);
        }
    }

done:
    if (rc != 0 && writer_started) pipe_fail(&pp);
    for (int i = 0; i < nstarted; ++i) pthread_join(workers[i], NULL);
    if (writer_started) {
        pthread_join(writer, NULL);
        if (pp.writer_rc != 0) rc = 1;
    }
    if (pp.failed) rc = 1;

    if (chunks) {
        for (size_t i = 0; i < inflight; ++i) {
            free(chunks[i].raw);
            free(chunks[i].pieces);
            free(chunks[i].packed);
            free(chunks[i].runs);
            free(chunks[i].hdr);
        }
    }
    free(chunks);
    free(pp.ready);
    free(workers);
    free(pp.writer.buf);
    pthread_cond_destroy(&pp.cv_ready);
    pthread_cond_destroy(&pp.cv_free);
    pthread_cond_destroy(&pp.cv_work);
    pthread_mutex_destroy(&pp.mu);

    portable_close(fd);
    if (fout != stdout) {
        if (fclose(fout) != 0) rc = 1;
    } else {
        fflush(fout);
    }

    if (rc) fprintf(stderr, "Compression failed\n");
    return rc;
}
