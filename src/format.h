/* format.h - on-disk container format of .genz files (version 1).
 *
 * The FASTA file is modelled as one residue stream R (every byte of every
 * non-header line, line terminators removed) plus a list of "line events"
 * positioned in R: a line break (LF or CRLF) or a header line.  Replaying the
 * events while copying residues reproduces the original file byte-for-byte.
 * R is cut into independent blocks, so any record size (one 248 Mbp
 * chromosome or ten million 150 bp reads) parallelises the same way.
 *
 *   file    := file_header frame* end_frame
 *   file_header (16 bytes):
 *       magic[8] = 89 'G' 'N' 'Z' 0D 0A 1A 0A
 *       (files written before the GenZ name have 89 'F' 'A' 'Z' 0D 0A 1A 0A
 *       and are still read)
 *       u16 version (1 FASTA, 2 FASTQ), u16 flags (bit 0: FASTQ, bit 1: RNA
 *       alphabet, i.e. code 3 is U instead of T; bit 2: no block checksums,
 *       i.e. written without --checksum, payload_crc and out_crc are 0),
 *       u32 block_size (informational)
 *   FASTQ archives use the same frames and end record; their block payloads
 *   (modes 2 and 3) are described in fqblock.h.
 *   frame header (20 bytes):
 *       u8 type ('B' block | 'Z' end), u8 mode, u16 reserved (0),
 *       u32 payload_len, u32 payload_crc, u32 out_len, u32 out_crc
 *       out_len/out_crc describe the original bytes the block reproduces.
 *   block payload:
 *       varint n_residues, varint n_events, event*
 *       mode RAW (0):  n_residues raw bytes
 *       mode 2BIT (1): varint n_case_runs, varint run_len*   (alternating
 *                         upper/lower, starting with upper)
 *                      varint n_exceptions, (varint gap, varint len, u8 ch)*
 *                         runs of non-ACGT bytes (uppercased), gap = count of
 *                         ACGT residues since the previous run
 *                      packed ACGT, 2 bits/base, MSB first, A=0 C=1 G=2 T=3
 *   event := u8 kind, varint delta, (kind & HEADER ? varint len, bytes : varint count)
 *       kind bits 0-1: line terminator (0 none, 1 LF, 2 CRLF)
 *       a break entry stands for `count` breaks spaced `delta` residues apart
 *   end frame payload (32 bytes): u64 original_bytes, u64 residues,
 *       u64 records, u64 blocks
 * All integers are little-endian.  CRCs are CRC-32 (zlib polynomial).
 */
#ifndef GENZ_FORMAT_H
#define GENZ_FORMAT_H

#define GENZ_MAGIC          "\x89" "GNZ\r\n\x1a\n"
#define GENZ_MAGIC_LEGACY   "\x89" "FAZ\r\n\x1a\n"   /* fazip 1.x archives */
#define GENZ_MAGIC_LEN      8
#define GENZ_VERSION        1      /* FASTA archives */
#define GENZ_VERSION_FASTQ  2      /* FASTQ archives (blocks from fqblock.c) */
#define GENZ_FLAG_FASTQ     1      /* file header flags */
#define GENZ_FLAG_RNA       2      /* bases packed as A C G U (else A C G T) */
#define GENZ_FLAG_NO_CRC    4      /* block checksums not stored (written without --checksum);
                                      their frame-header fields are 0.  The end record always
                                      has its checksum. */
#define GENZ_FILE_HDR_LEN   16
#define GENZ_FRAME_HDR_LEN  20
#define GENZ_END_PAYLOAD    32

#define FRAME_BLOCK 'B'
#define FRAME_END   'Z'

#define MODE_RAW  0
#define MODE_2BIT 1

#define EOL_NONE  0
#define EOL_LF    1
#define EOL_CRLF  2
#define EV_HEADER 4

/* Limits that keep every block's original size below 4 GiB. */
#define GENZ_MIN_BLOCK      (64u * 1024)
#define GENZ_MAX_BLOCK      (256u * 1024 * 1024)
#define GENZ_DEFAULT_BLOCK  (1u * 1024 * 1024)
#define GENZ_MAX_HEADER     (16u * 1024 * 1024)      /* one header line */
#define GENZ_EVENT_BYTES    (32u * 1024 * 1024)      /* cut block after this many event bytes */
#define GENZ_MAX_EVENTS     (1u << 20)               /* cut block after this many event entries */
#define GENZ_MAX_PAYLOAD    (1024u * 1024 * 1024)    /* sanity limit when reading */

#endif
