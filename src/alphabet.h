/* alphabet.h - the nucleotide alphabets: which four letters (plus N) stay in
 * a sequence, and which letter takes the 2-bit code 3. */
#ifndef GENZ_ALPHABET_H
#define GENZ_ALPHABET_H

#include <stdint.h>

enum { ALPHA_DNA = 0, ALPHA_RNA = 1 };

/* The fourth base: T for DNA, U for RNA. */
static inline uint8_t alpha_t(int alpha) { return alpha == ALPHA_RNA ? 'U' : 'T'; }
static inline const char *alpha_name(int alpha) { return alpha == ALPHA_RNA ? "RNA" : "DNA"; }

#endif
