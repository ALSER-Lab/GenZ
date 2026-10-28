/* simd.h - small vectorised scans (SSE2 on x86-64, scalar elsewhere). */
#ifndef GENZ_SIMD_H
#define GENZ_SIMD_H

#include <stddef.h>
#include <stdint.h>

#if defined(__SSE2__)
#include <emmintrin.h>
#endif

/* Length of the leading run of bytes in {A, C, G, t, N}; t is 'T' for the
 * DNA alphabet and 'U' for RNA. */
static inline size_t keep_prefix(const uint8_t *p, size_t n, uint8_t t) {
    size_t i = 0;
#if defined(__SSE2__)
    const __m128i A = _mm_set1_epi8('A'), C = _mm_set1_epi8('C'), G = _mm_set1_epi8('G'),
                  T = _mm_set1_epi8((char)t), N = _mm_set1_epi8('N');
    for (; i + 16 <= n; i += 16) {
        __m128i v = _mm_loadu_si128((const __m128i *)(p + i));
        __m128i m = _mm_or_si128(_mm_or_si128(_mm_cmpeq_epi8(v, A), _mm_cmpeq_epi8(v, C)),
                                 _mm_or_si128(_mm_or_si128(_mm_cmpeq_epi8(v, G), _mm_cmpeq_epi8(v, T)),
                                              _mm_cmpeq_epi8(v, N)));
        unsigned mask = (unsigned)_mm_movemask_epi8(m);
        if (mask != 0xFFFFu) return i + (size_t)__builtin_ctz(~mask);
    }
#endif
    for (; i < n; i++) {
        uint8_t c = p[i];
        if (!(c == 'A' || c == 'C' || c == 'G' || c == t || c == 'N')) break;
    }
    return i;
}

static inline size_t acgtn_prefix(const uint8_t *p, size_t n) { return keep_prefix(p, n, 'T'); }

/* Uppercases ASCII letters in place; branchless so it vectorises. */
static inline void upcase(uint8_t *p, size_t n) {
    for (size_t i = 0; i < n; i++)
        p[i] = (uint8_t)(p[i] - (((uint8_t)(p[i] - 'a') < 26) << 5));
}

#endif
