/* crc32.h - CRC-32 (IEEE 802.3, zlib-compatible), slicing-by-8. */
#ifndef GENZ_CRC32_H
#define GENZ_CRC32_H
#include <stddef.h>
#include <stdint.h>
void crc32_init(void);                         /* call once before any thread starts */
uint32_t crc32_update(uint32_t crc, const void *buf, size_t n);  /* start with crc = 0 */
int crc32_accelerated(void);                   /* 1 if the PCLMULQDQ path is used */
#endif
