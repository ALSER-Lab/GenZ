/* genz - lossless, multithreaded FASTA compressor with full IUPAC support. */
#define _GNU_SOURCE
#include <errno.h>
#include <fcntl.h>
#include <getopt.h>
#include <limits.h>
#include <sched.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include "codec.h"
#include "crc32.h"
#include "fasta_text.h"
#include "fastq.h"
#include "fqblock.h"
#include "alphabet.h"
#include "format.h"
#include "pipeline.h"
#include "util.h"

#ifndef GENZ_PROG_VERSION
#define GENZ_PROG_VERSION "1.0.0"
#endif

#define READ_CHUNK (4u * 1024 * 1024)
#define MAX_THREADS 1024

/* =====================================================================
 * Help
 * ===================================================================== */

static void print_main_help(FILE *f) {
    fprintf(f,
"GenZ %s - lossless, multithreaded FASTA/FASTQ compression\n"
"\n"
"Usage:\n"
"  genz <command> [options] [FILE]\n"
"\n"
"Commands:\n"
"  compress,   c     compress a FASTA or FASTQ file to .genz\n"
"  decompress, d     restore the original FASTA or FASTQ file\n"
"  test,       t     decode a .genz file and verify it (checksums if stored)\n"
"  info,       i     print summary statistics of a .genz file\n"
"  fastq-encode, fqe move non-ACGTN bases and their qualities of a FASTQ\n"
"                    file into the headers, for ACGTN-only FASTQ compressors\n"
"  fastq-decode, fqd restore the original FASTQ file\n"
"  fasta-encode, fae move non-ACGTN bytes of a FASTA file into the headers,\n"
"                    for ACGTN-only FASTA compressors\n"
"  fasta-decode, fad restore the original FASTA file\n"
"  help [COMMAND]    show help for a command\n"
"  version           print version information\n"
"\n"
"Common options:\n"
"  -i, --input FILE     input file ('-' or omitted: standard input)\n"
"  -o, --output PATH    output file, or a directory (existing or ending in\n"
"                       '/') where a name is derived from the input file;\n"
"                       missing directories are created ('-' or omitted:\n"
"                       standard output)\n"
"  -t, --threads N      worker threads (default: all online CPUs, %d here)\n"
"  -f, --force          overwrite existing output; allow binary output to a terminal\n"
"  -v, --verbose        report sizes, ratio and throughput on stderr\n"
"  -q, --quiet          suppress warnings\n"
"  -h, --help           show help\n"
"\n"
"Examples:\n"
"  genz compress -t 16 -o GRCh38.genz GRCh38.fna\n"
"  genz decompress -o GRCh38.fna GRCh38.genz\n"
"  zcat genome.fna.gz | genz c > genome.genz\n"
"  genz test genome.genz && echo intact\n"
"  genz fqe --verify -o reads.acgtn.fq reads.fq  # then run any FASTQ compressor\n"
"  genz fae --verify -o genome.acgtn.fa genome.fa # then run any FASTA compressor\n"
"  genz fqe --tags reads.tags -o reads.acgtn.fq reads.fq   # headers untouched\n"
"\n"
"Decompression reproduces the input byte for byte: soft-masked (lowercase)\n"
"bases, every IUPAC code (N R Y S W K M B D H V), gaps and any other byte,\n"
"header lines, line width, blank lines and LF/CRLF endings are all kept.\n"
"\n"
"Run 'genz help <command>' for command-specific options.\n",
        GENZ_PROG_VERSION, (int)sysconf(_SC_NPROCESSORS_ONLN));
}

static void print_compress_help(FILE *f) {
    fprintf(f,
"Usage: genz compress [options] [FILE]\n"
"\n"
"Compress a FASTA or FASTQ file (detected from the first byte: '@' means\n"
"FASTQ; override with --fasta / --fastq).  Compression is exact.\n"
"\n"
"FASTA: A/C/G/T are packed at 2 bits per base; lowercase stretches, IUPAC\n"
"codes and any other characters are stored as run-length tables.\n"
"\n"
"FASTQ: A/C/G/T are packed 4 per byte.  N and every other non-ACGT base are\n"
"removed from the sequence together with their quality score and stored in\n"
"an exception list; the remaining qualities are run-length encoded; headers\n"
"are coded field by field against the previous header.  Blocks that are not\n"
"plain 4-line LF FASTQ are stored verbatim.\n"
"\n"
"Options:\n"
"  -i, --input FILE       FASTA or FASTQ input ('-' or omitted: standard input)\n"
"  -o, --output PATH      .genz output: a file, or a directory (existing or\n"
"                         ending in '/') to write <input name>.genz into;\n"
"                         missing directories are created ('-' or omitted:\n"
"                         standard output)\n"
"      --fasta, --fastq   force the input type instead of detecting it\n"
"      --checksum         store a CRC-32 checksum for every block, so that\n"
"                         decompress and test detect any damage to the file\n"
"                         (off by default: about 3-40%% slower, more on CPUs\n"
"                         without CRC instructions)\n"
"      --alphabet dna|rna which four bases are packed at 2 bits: A C G T\n"
"                         (dna, default) or A C G U (rna); every other base\n"
"                         is stored as an exception.  Recorded in the file,\n"
"                         so decompress needs no option.\n"
"  -t, --threads N        worker threads, 1-%d (default: online CPUs)\n"
"  -b, --block-size SIZE  residues (FASTA) or bytes (FASTQ) per block, with\n"
"                         optional K/M/G suffix, 64K-256M (default: 1M).\n"
"                         Larger blocks use more memory; smaller blocks give\n"
"                         finer load balancing.  Memory use is about\n"
"                         (2 x threads + 2) x 1.4 x SIZE bytes.\n"
"  -f, --force            overwrite OUTPUT; allow writing to a terminal\n"
"  -v, --verbose          print statistics when done\n"
"  -q, --quiet            suppress warnings\n"
"  -h, --help             show this help\n"
"\n"
"Output files are written to a temporary name and renamed on success, so an\n"
"interrupted or failed run never leaves a truncated OUTPUT behind.\n",
        MAX_THREADS);
}

static void print_decompress_help(FILE *f) {
    fprintf(f,
"Usage: genz decompress [options] [FILE]\n"
"\n"
"Restore the original FASTA or FASTQ file from a .genz archive.  The file's\n"
"structure and the end-of-file totals are always checked, so truncation is\n"
"reported.  If the archive was compressed with --checksum, every block is\n"
"also checked against two CRC-32 checksums (stored payload and restored\n"
"bytes), so any corruption is reported instead of producing wrong output.\n"
"\n"
"Options:\n"
"  -i, --input FILE       .genz input ('-' or omitted: standard input)\n"
"  -o, --output PATH      output file, or a directory to write the original\n"
"                         file name into ('-' or omitted: standard output)\n"
"  -t, --threads N        worker threads, 1-%d (default: online CPUs)\n"
"  -f, --force            overwrite OUTPUT\n"
"  -v, --verbose          print statistics when done\n"
"  -q, --quiet            suppress warnings\n"
"  -h, --help             show this help\n",
        MAX_THREADS);
}

static void print_test_help(FILE *f) {
    fprintf(f,
"Usage: genz test [options] [FILE]\n"
"\n"
"Fully decode FILE without writing anything and verify its structure and\n"
"totals, and every block checksum if the archive has them (compressed with\n"
"--checksum; 'genz info' shows whether it does).  Without checksums, damage\n"
"inside the sequence data cannot be detected.  Exit status is 0 if the\n"
"archive is intact, 1 otherwise.\n"
"\n"
"Options:\n"
"  -i, --input FILE       .genz input ('-' or omitted: standard input)\n"
"  -t, --threads N        worker threads (default: online CPUs)\n"
"  -v, --verbose          print statistics when done\n"
"  -q, --quiet            print nothing on success\n"
"  -h, --help             show this help\n");
}

static void print_info_help(FILE *f) {
    fprintf(f,
"Usage: genz info [options] [FILE]\n"
"\n"
"Print format version, block size, number of records and residues, original\n"
"and compressed sizes and the compression ratio.  Only frame headers are\n"
"read, so this is fast even for very large archives; use 'genz test' to\n"
"verify the content.\n"
"\n"
"Options:\n"
"  -i, --input FILE       .genz input ('-' or omitted: standard input)\n"
"  -h, --help             show this help\n");
}

static void print_fastq_encode_help(FILE *f) {
    fprintf(f,
"Usage: genz fastq-encode [options] [FILE]\n"
"\n"
"Rewrite a 4-line FASTQ file so every sequence line contains only A, C, G,\n"
"T and N (A, C, G, U and N with --alphabet rna).  Sequence letters are treated case-insensitively: lowercase\n"
"a c g t n are written as A C G T N.  Every other byte (IUPAC codes\n"
"R Y S W K M B D H V, U, '.', ...) is removed from the sequence line\n"
"together with its quality character and recorded in a compact tag\n"
"appended to the header (letters in uppercase).  The output is valid FASTQ\n"
"for compressors that only support ACGTN; 'genz fastq-decode' restores the\n"
"input with sequence letters in uppercase, or byte for byte with\n"
"--keep-case.\n"
"\n"
"Tag (no separators):  <header> ~<entry><entry>...\n"
"  entry := <gap> group+      group := [*count] <base> <qual>\n"
"  gap    kept (ACGTN) bases since the previous removed base; omitted\n"
"         when 0 (removed base at the read start)\n"
"  base   removed byte; '@' as %%t, '%%' as %%p, digits, '*' and\n"
"         non-printable bytes as %%XX\n"
"  qual   its quality, one symbol; '@' as %%t, '%%' as %%p, non-printable\n"
"         bytes as %%XX\n"
"  *count the same base+quality pair repeated (only when shorter)\n"
"  Consecutive removed bases share one gap.  After a quality, a digit\n"
"  starts the next entry; anything else continues the run.  The tag never\n"
"  contains '@' or whitespace.\n"
"\n"
"  NNACRTGY / ##FFAF:F         ->  NNACTG / ##FFF:   ~4RA2YF\n"
"  ........ACGT / !!!!!!!!IIII ->  ACGT / IIII       ~*8.!\n"
"\n"
"Reads with only A, C, G, T and N are copied unchanged.  Reads that contain\n"
"other bytes get shorter (a read made only of them becomes empty).  Line\n"
"endings (LF or CRLF) and trailing blank lines are kept.  Multi-line FASTQ\n"
"is not supported.\n"
"\n"
"Options:\n"
"  -i, --input FILE       FASTQ input ('-' or omitted: standard input)\n"
"  -o, --output PATH      output file, or a directory ('-' or omitted:\n"
"                         standard output)\n"
"  -t, --threads N        worker threads, 1-%d (default: online CPUs)\n"
"      --tags FILE        write the tags to FILE instead of the headers, which\n"
"                         stay untouched (optional; by default tags go into\n"
"                         the header lines).  For compressors that limit\n"
"                         header length, e.g. RENANO above ~256 characters;\n"
"                         keep FILE with the compressed data and pass it to\n"
"                         'fastq-decode --tags'\n"
"      --alphabet dna|rna what stays in the reads: A C G T N (dna, default)\n"
"                         or A C G U N (rna); everything else, including U\n"
"                         (dna) or T (rna), goes to the tag\n"
"      --keep-case        keep lowercase: lowercase acgtn are removed and\n"
"                         recorded like other bytes, so decoding is exact\n"
"      --verify           decode every chunk again and compare it with the\n"
"                         input before writing (roughly 2x the CPU time)\n"
"  -f, --force            overwrite OUTPUT\n"
"  -v, --verbose          print statistics when done\n"
"  -q, --quiet            suppress warnings\n"
"  -h, --help             show this help\n",
        MAX_THREADS);
}

static void print_fastq_decode_help(FILE *f) {
    fprintf(f,
"Usage: genz fastq-decode [options] [FILE]\n"
"\n"
"Restore the FASTQ file from the output of 'genz fastq-encode'\n"
"(after it has been decompressed by whatever FASTQ compressor you used).\n"
"Each header ending in a well-formed ' ~' tag has the tag removed and the\n"
"recorded bases and qualities inserted back at their original positions.\n"
"With --tags, the tags are read from that file and headers are not touched;\n"
"the file must be the one written by 'fastq-encode --tags' for this data.\n"
"\n"
"Options:\n"
"  -i, --input FILE       encoded FASTQ ('-' or omitted: standard input)\n"
"  -o, --output PATH      FASTQ output file, or a directory ('-' or omitted:\n"
"                         standard output)\n"
"      --tags FILE        read the tags from FILE (see fastq-encode --tags)\n"
"  -t, --threads N        worker threads, 1-%d (default: online CPUs)\n"
"  -f, --force            overwrite OUTPUT\n"
"  -v, --verbose          print statistics when done\n"
"  -q, --quiet            suppress warnings\n"
"  -h, --help             show this help\n",
        MAX_THREADS);
}

static void print_fasta_encode_help(FILE *f) {
    fprintf(f,
"Usage: genz fasta-encode [options] [FILE]\n"
"\n"
"Rewrite a FASTA file so every sequence line contains only A, C, G, T and N\n"
"(A, C, G, U and N with --alphabet rna), for FASTA compressors that do not support other characters.  Sequence\n"
"letters are treated case-insensitively: lowercase (soft-masked) a c g t n\n"
"are written as A C G T N.  Every other byte (IUPAC R Y S W K M B D H V, U,\n"
"'-', '*', ...) is removed and recorded.  The original line layout is\n"
"recorded too, so 'genz fasta-decode' restores the input (with sequence\n"
"letters in uppercase, or byte for byte with --keep-case) even if a\n"
"compressor re-wraps the lines or changes line endings (CoLoRd, for\n"
"example, joins each record into one line).\n"
"\n"
"Tag (no separators):  >header ~<layout>[~<removed>[~<lowercase>]]\n"
"  layout     w<width> (wrapped lines), nothing (one line), or an exact line\n"
"             list <len><count>... with counts in letters a-j (LF) / A-J\n"
"             (CRLF); flags r (CRLF), n (no final newline), e (header at EOF)\n"
"  removed    entries <gap>[*count]<base>...: gap = kept bases since the\n"
"             previous removed byte, omitted when 0; consecutive removed\n"
"             bytes share one gap; *count only when shorter.  '%%' -> %%p,\n"
"             '>' -> %%g, '@' -> %%t; digits, '*', '~' and non-printable\n"
"             bytes -> %%XX.\n"
"  lowercase  only with --keep-case: stretches <gap><len> over kept bases,\n"
"             gap in digits 0-9, len in letters a-j (= 0-9); first gap\n"
"             omitted when 0.\n"
"\n"
"  >chr1                         >chr1 ~w22~16RY8U-%%2A\n"
"  ACGTacgtNNNNnnnnRYacgT   ->   ACGTACGTNNNNNNNNACGTGG\n"
"  GGCCU-*                       CC\n"
"\n"
"(--keep-case adds ~4e4h: lowercase stretches.)  Records that are a single\n"
"LF-terminated line of ACGTN are copied unchanged (uppercased); any other record gets a tag (a plain 80-column record gets\n"
"just ' ~w80').  Data before the first header is passed through.  Each\n"
"record is processed whole, so memory use grows with the largest records\n"
"in flight; -m limits it.\n"
"\n"
"Options:\n"
"  -i, --input FILE       FASTA input ('-' or omitted: standard input)\n"
"  -o, --output PATH      output file, or a directory ('-' or omitted:\n"
"                         standard output)\n"
"  -t, --threads N        worker threads, 1-%d (default: online CPUs)\n"
"  -m, --memory SIZE      approximate limit for data in flight, e.g. 2G\n"
"                         (default: a quarter of physical memory; a single\n"
"                         record larger than this is still processed)\n"
"      --tags FILE        write the tags to FILE instead of the headers, which\n"
"                         stay untouched (optional; by default tags go into\n"
"                         the header lines); pass FILE to 'fasta-decode --tags'\n"
"      --alphabet dna|rna what stays in the sequence: A C G T N (dna, default)\n"
"                         or A C G U N (rna); everything else, including U\n"
"                         (dna) or T (rna), goes to the tag\n"
"      --keep-case        record lowercase stretches in the tag, so decoding\n"
"                         is exact byte for byte\n"
"      --verify           decode every chunk again and compare it with the\n"
"                         input before writing\n"
"  -f, --force            overwrite OUTPUT\n"
"  -v, --verbose          print statistics when done\n"
"  -q, --quiet            suppress warnings\n"
"  -h, --help             show this help\n",
        MAX_THREADS);
}

static void print_fasta_decode_help(FILE *f) {
    fprintf(f,
"Usage: genz fasta-decode [options] [FILE]\n"
"\n"
"Restore the FASTA file from the output of 'genz fasta-encode'\n"
"(after it has been decompressed by whatever FASTA compressor you used).\n"
"Headers ending in a well-formed ' ~' tag have the tag removed; lowercase\n"
"stretches and removed bytes are restored and the original line layout is\n"
"rebuilt, whatever the line layout of the input.  Records without a tag are\n"
"written as one line.  With --tags, the tags are read from that file and\n"
"headers are not touched.\n"
"\n"
"Options:\n"
"  -i, --input FILE       encoded FASTA ('-' or omitted: standard input)\n"
"  -o, --output PATH      FASTA output file, or a directory ('-' or omitted:\n"
"                         standard output)\n"
"  -t, --threads N        worker threads, 1-%d (default: online CPUs)\n"
"  -m, --memory SIZE      approximate limit for data in flight\n"
"      --tags FILE        read the tags from FILE (see fasta-encode --tags)\n"
"  -f, --force            overwrite OUTPUT\n"
"  -v, --verbose          print statistics when done\n"
"  -q, --quiet            suppress warnings\n"
"  -h, --help             show this help\n",
        MAX_THREADS);
}

static void print_version(void) {
    printf("GenZ %s (container format versions %d and %d)\n", GENZ_PROG_VERSION, GENZ_VERSION, GENZ_VERSION_FASTQ);
}

/* =====================================================================
 * Output file handling: write to a temp file, rename on success, and
 * remove the temp file if we fail or are interrupted.
 * ===================================================================== */

static char *volatile g_tmp_paths[2] = {NULL, NULL};

static void on_signal(int sig) {
    for (int i = 0; i < 2; i++) {
        char *p = g_tmp_paths[i];
        if (p) unlink(p);
    }
    signal(sig, SIG_DFL);
    raise(sig);
}

static void install_signal_handlers(void) {
    struct sigaction sa;
    memset(&sa, 0, sizeof sa);
    sa.sa_handler = on_signal;
    sigemptyset(&sa.sa_mask);
    sigaction(SIGINT, &sa, NULL);
    sigaction(SIGTERM, &sa, NULL);
    sigaction(SIGHUP, &sa, NULL);
}

typedef struct {
    int fd;
    const char *path;  /* NULL for stdout */
    char *tmp;
    int direct;        /* device/FIFO opened in place: no temp file, no rename */
} output_t;

static int output_open(output_t *o, const char *path, int force, int binary) {
    memset(o, 0, sizeof *o);
    o->fd = -1;
    if (!path || strcmp(path, "-") == 0) {
        if (binary && !force && isatty(STDOUT_FILENO)) {
            msg_error("refusing to write compressed data to a terminal (use -o FILE or -f)");
            return -1;
        }
        o->fd = STDOUT_FILENO;
        return 0;
    }
    struct stat st;
    if (stat(path, &st) == 0 && !S_ISREG(st.st_mode)) {
        /* a device (/dev/null), FIFO or socket: write to it directly.  The
         * temp-file-and-rename used for regular files would replace it. */
        if (S_ISDIR(st.st_mode)) { msg_error("%s is a directory", path); return -1; }
        o->fd = open(path, O_WRONLY);
        if (o->fd < 0) { msg_error("cannot open %s: %s", path, strerror(errno)); return -1; }
        o->path = path;
        o->direct = 1;
        return 0;
    }
    if (!force && stat(path, &st) == 0) {
        msg_error("%s already exists (use -f to overwrite)", path);
        return -1;
    }
    size_t n = strlen(path);
    o->tmp = malloc(n + 16);
    if (!o->tmp) { msg_error("out of memory"); return -1; }
    snprintf(o->tmp, n + 16, "%s.tmp.XXXXXX", path);
    o->fd = mkstemp(o->tmp);
    if (o->fd < 0) {
        msg_error("cannot create %s: %s", o->tmp, strerror(errno));
        free(o->tmp);
        o->tmp = NULL;
        return -1;
    }
    mode_t mask = umask(0);
    umask(mask);
    fchmod(o->fd, 0666 & ~mask);
    o->path = path;
    for (int i = 0; i < 2; i++)
        if (!g_tmp_paths[i]) { g_tmp_paths[i] = o->tmp; break; }
    return 0;
}

static int output_close(output_t *o, int ok) {
    if (!o->path) return ok ? 0 : -1;          /* stdout */
    if (o->direct) {
        if (close(o->fd) != 0 && ok) {
            msg_error("cannot write %s: %s", o->path, strerror(errno));
            ok = 0;
        }
        return ok ? 0 : -1;
    }
    if (ok && close(o->fd) != 0) {
        msg_error("cannot write %s: %s", o->path, strerror(errno));
        ok = 0;
    } else if (!ok) {
        close(o->fd);
    }
    if (ok && rename(o->tmp, o->path) != 0) {
        msg_error("cannot rename %s to %s: %s", o->tmp, o->path, strerror(errno));
        ok = 0;
    }
    if (!ok) unlink(o->tmp);
    for (int i = 0; i < 2; i++)
        if (g_tmp_paths[i] == o->tmp) g_tmp_paths[i] = NULL;
    free(o->tmp);
    o->tmp = NULL;
    return ok ? 0 : -1;
}

static int input_open(const char *path) {
    if (!path || strcmp(path, "-") == 0) return STDIN_FILENO;
    int fd = open(path, O_RDONLY);
    if (fd < 0) {
        msg_error("cannot open %s: %s", path, strerror(errno));
        return -1;
    }
    struct stat st;
    if (fstat(fd, &st) == 0 && S_ISDIR(st.st_mode)) {
        msg_error("%s is a directory", path);
        close(fd);
        return -1;
    }
#ifdef POSIX_FADV_SEQUENTIAL
    posix_fadvise(fd, 0, 0, POSIX_FADV_SEQUENTIAL);
#endif
    return fd;
}

/* Input source: an fd, optionally preceded by bytes already read (used to
 * look at the start of the input before choosing FASTA or FASTQ). */
typedef struct {
    int fd;
    uint8_t *pre;
    size_t pre_len, pre_pos;
} src_t;

static ssize_t src_read(src_t *s, void *buf, size_t n) {
    if (s->pre_pos < s->pre_len) {
        size_t k = s->pre_len - s->pre_pos;
        if (k > n) k = n;
        memcpy(buf, s->pre + s->pre_pos, k);
        s->pre_pos += k;
        return (ssize_t)k;
    }
    return read(s->fd, buf, n);
}

static const char *in_name(const char *path) {
    return (!path || strcmp(path, "-") == 0) ? "(stdin)" : path;
}

/* =====================================================================
 * Compression
 * ===================================================================== */

typedef struct {
    block_src_t src;
    buf_t payload;
    uint8_t mode;
    uint32_t out_crc;
} cblock_t;

typedef struct {
    buf_t raw;
    const uint8_t *data;
    size_t dlen;
    int mid_line;
    int last;
    cblock_t *blk;
    size_t nblk, blkcap;
    uint64_t index;
} cjob_t;

typedef struct {
    int fd;
    const char *out_name;
    const char *in_name;
    uint32_t block_size;
    uint64_t blocks, orig_bytes, residues, records, written, raw_blocks;
    int alpha;
    int checksum;      /* compute and store block checksums */
} cstate_t;

/* Worker scratch for .genz blocks; FASTA code uses the first member. */
typedef struct {
    codec_scratch_t c;
    fqb_scratch_t f;
} wscratch_t;

static void *scratch_new(void) { return calloc(1, sizeof(wscratch_t)); }
static void scratch_free(void *p) {
    codec_scratch_free(&((wscratch_t *)p)->c);
    fqb_scratch_free(&((wscratch_t *)p)->f);
    free(p);
}

typedef struct {
    cjob_t *job;
    uint32_t block_size;
} cparse_t;

static block_src_t *cur_src(cparse_t *p) { return &p->job->blk[p->job->nblk - 1].src; }

static void src_reset(block_src_t *s) {
    s->res.len = 0;
    s->nev = 0;
    s->hdr.len = 0;
    s->out_len = 0;
    s->records = 0;
    s->last_ev_pos = 0;
}

static int next_block(cparse_t *p) {
    cjob_t *j = p->job;
    if (j->nblk == j->blkcap) {
        size_t cap = j->blkcap ? j->blkcap * 2 : 2;
        cblock_t *b = realloc(j->blk, cap * sizeof *b);
        if (!b) { msg_error("out of memory"); return -1; }
        memset(b + j->blkcap, 0, (cap - j->blkcap) * sizeof *b);
        j->blk = b;
        j->blkcap = cap;
    }
    block_src_t *s = &j->blk[j->nblk++].src;
    src_reset(s);
    if (buf_reserve(&s->res, p->block_size)) { msg_error("out of memory"); return -1; }
    return 0;
}

static int add_residues(cparse_t *p, const uint8_t *q, size_t n) {
    while (n) {
        block_src_t *s = cur_src(p);
        size_t space = p->block_size - s->res.len;
        if (space == 0) {
            if (next_block(p)) return -1;
            continue;
        }
        size_t take = n < space ? n : space;
        memcpy(s->res.p + s->res.len, q, take);
        s->res.len += take;
        s->out_len += take;
        q += take;
        n -= take;
    }
    return 0;
}

static event_t *new_event(block_src_t *s) {
    if (s->nev == s->evcap) {
        size_t cap = s->evcap ? s->evcap * 2 : 1024;
        event_t *e = realloc(s->ev, cap * sizeof *e);
        if (!e) return NULL;
        s->ev = e;
        s->evcap = cap;
    }
    return &s->ev[s->nev++];
}

static int maybe_cut(cparse_t *p) {
    block_src_t *s = cur_src(p);
    if (s->nev >= GENZ_MAX_EVENTS || s->out_len - s->res.len >= GENZ_EVENT_BYTES)
        return next_block(p);
    return 0;
}

static int add_break(cparse_t *p, uint8_t eol) {
    block_src_t *s = cur_src(p);
    uint32_t pos = (uint32_t)s->res.len;
    uint32_t delta = pos - s->last_ev_pos;
    event_t *last = s->nev ? &s->ev[s->nev - 1] : NULL;
    if (last && last->kind == eol && last->delta == delta && last->count < UINT32_MAX) {
        last->count++;
    } else {
        event_t *e = new_event(s);
        if (!e) { msg_error("out of memory"); return -1; }
        e->kind = eol; e->delta = delta; e->count = 1; e->hoff = e->hlen = 0;
    }
    s->last_ev_pos = pos;
    s->out_len += eol;
    return maybe_cut(p);
}

/* The header line (starting at hdr offset hstart) is complete. */
static int add_header(cparse_t *p, size_t hstart, uint8_t eol) {
    block_src_t *s = cur_src(p);
    event_t *e = new_event(s);
    if (!e) { msg_error("out of memory"); return -1; }
    uint32_t pos = (uint32_t)s->res.len;
    e->kind = EV_HEADER | eol;
    e->delta = pos - s->last_ev_pos;
    e->count = 1;
    e->hoff = (uint32_t)hstart;
    e->hlen = (uint32_t)(s->hdr.len - hstart);
    s->last_ev_pos = pos;
    s->out_len += e->hlen + eol;
    s->records++;
    return maybe_cut(p);
}

static int parse_chunk(cparse_t *p, const uint8_t *buf, size_t len, int mid_line, int last,
                       const char *name) {
    int at_line_start = !mid_line, in_header = 0;
    size_t hstart = 0, i = 0;
    while (i < len) {
        if (at_line_start) {
            at_line_start = 0;
            if (buf[i] == '>') { in_header = 1; hstart = cur_src(p)->hdr.len; }
        }
        const uint8_t *nl = memchr(buf + i, '\n', len - i);
        size_t end = nl ? (size_t)(nl - buf) : len;
        if (in_header) {
            block_src_t *s = cur_src(p);
            if (end - i > GENZ_MAX_HEADER) {
                msg_error("%s: header line longer than %u bytes", name, GENZ_MAX_HEADER);
                return -1;
            }
            if (buf_put(&s->hdr, buf + i, end - i)) { msg_error("out of memory"); return -1; }
            uint8_t eol = EOL_NONE;
            if (nl) {
                eol = EOL_LF;
                if (s->hdr.len > hstart && s->hdr.p[s->hdr.len - 1] == '\r') { s->hdr.len--; eol = EOL_CRLF; }
            } else if (!last) {
                msg_error("internal error: header line split across chunks");
                return -1;
            }
            in_header = 0;
            at_line_start = 1;
            if (add_header(p, hstart, eol)) return -1;
        } else {
            size_t seg_end = end;
            int crlf = nl && seg_end > i && buf[seg_end - 1] == '\r';
            if (crlf) seg_end--;
            if (add_residues(p, buf + i, seg_end - i)) return -1;
            if (nl) {
                at_line_start = 1;
                if (add_break(p, crlf ? EOL_CRLF : EOL_LF)) return -1;
            }
        }
        i = nl ? end + 1 : len;
    }
    return 0;
}

static int compress_work(void *jp, void *ctx, void *user) {
    const cstate_t *cs = user;
    cjob_t *j = jp;
    cparse_t p = {.job = j, .block_size = cs->block_size};
    j->nblk = 0;
    if (next_block(&p) || parse_chunk(&p, j->data, j->dlen, j->mid_line, j->last, cs->in_name))
        return -1;
    block_src_t *s = cur_src(&p);
    if (j->nblk > 1 && s->res.len == 0 && s->nev == 0) j->nblk--;
    for (size_t k = 0; k < j->nblk; k++) {
        cblock_t *b = &j->blk[k];
        b->out_crc = 0;
        if (encode_block(&b->src, cs->alpha, &b->payload, &b->mode, cs->checksum ? &b->out_crc : NULL, ctx)) {
            msg_error("chunk %llu: out of memory while encoding", (unsigned long long)j->index);
            return -1;
        }
    }
    return 0;
}

static int compress_write(void *jp, void *user) {
    cjob_t *j = jp;
    cstate_t *cs = user;
    for (size_t k = 0; k < j->nblk; k++) {
        cblock_t *b = &j->blk[k];
        uint8_t h[GENZ_FRAME_HDR_LEN];
        h[0] = FRAME_BLOCK;
        h[1] = b->mode;
        put_u16(h + 2, 0);
        put_u32(h + 4, (uint32_t)b->payload.len);
        put_u32(h + 8, cs->checksum ? crc32_update(0, b->payload.p, b->payload.len) : 0);
        put_u32(h + 12, (uint32_t)b->src.out_len);
        put_u32(h + 16, b->out_crc);
        if (write_full(cs->fd, h, sizeof h) || write_full(cs->fd, b->payload.p, b->payload.len)) {
            msg_error("cannot write %s: %s", cs->out_name, strerror(errno));
            return -1;
        }
        cs->blocks++;
        cs->orig_bytes += b->src.out_len;
        cs->residues += b->src.res.len;
        cs->records += b->src.records;
        cs->written += sizeof h + b->payload.len;
        cs->raw_blocks += b->mode == MODE_RAW;
    }
    return 0;
}

static int compress_map(const uint8_t *base, size_t size, const char *name, pipeline_t *pl,
                        uint32_t block_size) {
    size_t pos = 0;
    int mid_line = 0;
    if (size && base[0] == '@')
        msg_warn("%s looks like FASTQ; 'compress' stores it losslessly but 'fastq-encode' "
                 "is meant for FASTQ", name);
    for (uint64_t idx = 0; pos < size; idx++) {
        cjob_t *j = pl_acquire(pl);
        if (!j) return -1;
        j->index = idx;
        j->mid_line = mid_line;
        j->last = 0;
        size_t cut, target = pos + block_size;
        if (target >= size) {
            cut = size;
            j->last = 1;
        } else {
            size_t k = target;
            while (k > pos && base[k - 1] != '\n') k--;
            if (k > pos) {
                cut = k;
            } else if (mid_line || base[pos] != '>') {
                cut = target;
                if (base[cut - 1] == '\r') cut--;
            } else {
                size_t lim = size - pos > (size_t)GENZ_MAX_HEADER + 2 ? (size_t)GENZ_MAX_HEADER + 2 : size - pos;
                const uint8_t *nl = memchr(base + pos, '\n', lim);
                if (nl) cut = (size_t)(nl - base) + 1;
                else if (lim == size - pos) { cut = size; j->last = 1; }
                else {
                    msg_error("%s: header line longer than %u bytes", name, GENZ_MAX_HEADER);
                    return -1;
                }
            }
        }
        j->data = base + pos;
        j->dlen = cut - pos;
        mid_line = base[cut - 1] != '\n';
        pos = cut;
        if (pos == size) j->last = 1;
        pl_submit(pl);
    }
    return 0;
}

static int fill_raw(src_t *src, const char *name, buf_t *b, size_t want, int *eof) {
    if (buf_reserve(b, want - (b->len < want ? b->len : want))) { msg_error("out of memory"); return -1; }
    while (!*eof && b->len < want) {
        ssize_t got = src_read(src, b->p + b->len, want - b->len);
        if (got < 0) {
            if (errno == EINTR) continue;
            msg_error("cannot read %s: %s", name, strerror(errno));
            return -1;
        }
        if (got == 0) *eof = 1;
        b->len += (size_t)got;
    }
    return 0;
}

static int compress_read(src_t *src, const char *name, pipeline_t *pl, uint32_t block_size) {
    buf_t carry = {0};
    int eof = 0, mid_line = 0, rc = -1;
    for (uint64_t idx = 0;; idx++) {
        cjob_t *j = pl_acquire(pl);
        if (!j) goto out;
        j->raw.len = 0;
        j->index = idx;
        j->mid_line = mid_line;
        j->last = 0;
        if (carry.len && buf_put(&j->raw, carry.p, carry.len)) { msg_error("out of memory"); goto out; }
        carry.len = 0;
        if (fill_raw(src, name, &j->raw, block_size, &eof)) goto out;
        if (idx == 0 && j->raw.len && j->raw.p[0] == '@')
            msg_warn("%s looks like FASTQ; 'compress' stores it losslessly but 'fastq-encode' "
                     "is meant for FASTQ", name);

        size_t cut;
        for (;;) {
            if (eof) { cut = j->raw.len; j->last = 1; break; }
            size_t k = j->raw.len;
            while (k > 0 && j->raw.p[k - 1] != '\n') k--;
            if (k > 0) { cut = k; break; }
            if (j->mid_line || j->raw.p[0] != '>') {
                cut = j->raw.len;
                if (cut > 1 && j->raw.p[cut - 1] == '\r') cut--;
                break;
            }
            if (j->raw.len > (size_t)GENZ_MAX_HEADER + 2) {
                msg_error("%s: header line longer than %u bytes", name, GENZ_MAX_HEADER);
                goto out;
            }
            if (fill_raw(src, name, &j->raw, j->raw.len + block_size, &eof)) goto out;
        }
        if (cut < j->raw.len) {
            if (buf_put(&carry, j->raw.p + cut, j->raw.len - cut)) { msg_error("out of memory"); goto out; }
            j->raw.len = cut;
        }
        mid_line = cut > 0 && j->raw.p[cut - 1] != '\n';
        if (j->raw.len == 0 && !carry.len) break;
        j->data = j->raw.p;
        j->dlen = j->raw.len;
        pl_submit(pl);
        if (j->last) break;
    }
    rc = 0;
out:
    buf_free(&carry);
    return rc;
}

typedef struct {
    const char *input, *output;
    int threads;
    uint32_t block_size;
    int force;
    int verify;
    uint64_t memory;
    const char *tags;
    int keep_case;
    int format;        /* compress: 0 auto, 1 FASTA, 2 FASTQ */
    int checksum;      /* compress: store block checksums (--checksum); off by default */
    int alpha;         /* ALPHA_DNA or ALPHA_RNA */
} opts_t;

static int alloc_jobs(void ***ptrs, void **arr, size_t elem, int n) {
    *arr = calloc((size_t)n, elem);
    *ptrs = calloc((size_t)n, sizeof(void *));
    if (!*arr || !*ptrs) return -1;
    for (int i = 0; i < n; i++) (*ptrs)[i] = (uint8_t *)*arr + (size_t)i * elem;
    return 0;
}

static void print_stats(const char *what, uint64_t in, uint64_t out, uint64_t orig, double secs, int threads) {
    char a[32], b[32];
    format_size(a, sizeof a, in);
    format_size(b, sizeof b, out);
    double mbs = secs > 0 ? (double)orig / secs / 1e6 : 0;
    msg_info("%s: %s -> %s (%.2f%%), %.2f s, %.1f MB/s, %d worker thread%s",
             what, a, b, in ? 100.0 * (double)out / (double)in : 0.0, secs, mbs,
             threads, threads == 1 ? "" : "s");
}

static int compress_fastq(const opts_t *o, src_t *src, cstate_t *cs);

/* Reads the start of the input and reports whether it is FASTQ (first
 * non-blank byte '@'); the bytes stay available through src. */
static int detect_fastq(src_t *src, const char *name, int *fastq) {
    size_t cap = 65536;
    src->pre = malloc(cap);
    if (!src->pre) { msg_error("out of memory"); return -1; }
    while (src->pre_len < cap) {
        ssize_t r = read(src->fd, src->pre + src->pre_len, cap - src->pre_len);
        if (r < 0) {
            if (errno == EINTR) continue;
            msg_error("cannot read %s: %s", name, strerror(errno));
            return -1;
        }
        if (r == 0) break;
        src->pre_len += (size_t)r;
        size_t i = 0;
        while (i < src->pre_len && (src->pre[i] == '\n' || src->pre[i] == '\r')) i++;
        if (i < src->pre_len) break;
    }
    size_t i = 0;
    while (i < src->pre_len && (src->pre[i] == '\n' || src->pre[i] == '\r')) i++;
    *fastq = i < src->pre_len && src->pre[i] == '@';
    return 0;
}

/* Warns when the start of the input looks like the other alphabet: many U
 * and no T while packing DNA, or the reverse. */
static void check_alphabet(const src_t *src, int fastq, int alpha, const char *name) {
    uint64_t t = 0, u = 0, line = 0;
    const uint8_t *p = src->pre, *end = src->pre + src->pre_len;
    while (p < end) {
        const uint8_t *nl = memchr(p, '\n', (size_t)(end - p));
        const uint8_t *le = nl ? nl : end;
        int seq = fastq ? (line % 4 == 1) : (le > p && *p != '>');
        if (seq)
            for (const uint8_t *q = p; q < le; q++) {
                t += (*q == 'T') | (*q == 't');
                u += (*q == 'U') | (*q == 'u');
            }
        line++;
        if (!nl) break;
        p = nl + 1;
    }
    if (alpha == ALPHA_DNA && u >= 20 && t == 0)
        msg_warn("%s looks like RNA (U and no T); with --alphabet dna every U is removed to the "
                 "tag/exceptions - use --alphabet rna", name);
    else if (alpha == ALPHA_RNA && t >= 20 && u == 0)
        msg_warn("%s looks like DNA (T and no U); with --alphabet rna every T is removed to the "
                 "tag/exceptions - use --alphabet dna", name);
}

static int job_slots(int threads) { return threads + 4; }

static int usable_cpus(void) {
    cpu_set_t set;
    if (sched_getaffinity(0, sizeof set, &set) == 0) {
        int n = CPU_COUNT(&set);
        if (n > 0) return n;
    }
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 ? (int)n : 1;
}

static int workers_for(int threads, uint64_t blocks, long k) {
    int cpus = usable_cpus();
    int cap = cpus - cpus / 6;
    if (cap < 1) cap = 1;
    if (threads > cap) threads = cap;
    if (blocks == 0) return threads;
    uint64_t w = (blocks + (uint64_t)k - 1) / (uint64_t)k;
    if (w < 1) w = 1;
    return w < (uint64_t)threads ? (int)w : threads;
}

static int cmd_compress(const opts_t *o_req) {
    double t0 = now_seconds();
    opts_t o_eff = *o_req;
    const opts_t *o = &o_eff;
    int in = input_open(o->input);
    if (in < 0) return 1;
    {
        struct stat st;
        uint64_t blocks = 0;
        if (fstat(in, &st) == 0 && S_ISREG(st.st_mode) && st.st_size > 0)
            blocks = ((uint64_t)st.st_size + o->block_size - 1) / o->block_size;
        o_eff.threads = workers_for(o_req->threads, blocks, 16);
    }
    src_t src = {.fd = in};
    int fastq = o->format == 2, detected = 0;
    if (detect_fastq(&src, in_name(o->input), &detected)) {
        free(src.pre);
        if (in) close(in);
        return 1;
    }
    if (o->format == 0) fastq = detected;
    check_alphabet(&src, fastq, o->alpha, in_name(o->input));
    output_t out;
    if (output_open(&out, o->output, o->force, 1)) { free(src.pre); if (in) close(in); return 1; }

    cstate_t cs = {.fd = out.fd, .out_name = out.path ? out.path : "(stdout)", .alpha = o->alpha,
                   .in_name = in_name(o->input), .block_size = o->block_size, .checksum = o->checksum};
    int nslots = job_slots(o->threads);
    cjob_t *jobs = NULL;
    void **ptrs = NULL;
    int ok = 0;

    uint8_t fh[GENZ_FILE_HDR_LEN];
    memcpy(fh, GENZ_MAGIC, GENZ_MAGIC_LEN);
    put_u16(fh + 8, fastq ? GENZ_VERSION_FASTQ : GENZ_VERSION);
    put_u16(fh + 10, (uint16_t)((fastq ? GENZ_FLAG_FASTQ : 0) | (o->alpha == ALPHA_RNA ? GENZ_FLAG_RNA : 0) |
                                (o->checksum ? 0 : GENZ_FLAG_NO_CRC)));
    put_u32(fh + 12, o->block_size);
    if (write_full(out.fd, fh, sizeof fh)) {
        msg_error("cannot write %s: %s", cs.out_name, strerror(errno));
        goto done;
    }
    cs.written = sizeof fh;

    if (fastq) {
        if (compress_fastq(o, &src, &cs)) goto done;
        goto footer;
    }
    if (alloc_jobs(&ptrs, (void **)&jobs, sizeof(cjob_t), nslots)) { msg_error("out of memory"); goto done; }
    pipeline_t *pl = pl_start(o->threads, nslots, ptrs, compress_work, scratch_new, scratch_free,
                              compress_write, &cs);
    if (!pl) goto done;
    int read_rc;
    {
        struct stat st;
        void *map = MAP_FAILED;
        size_t msize = 0;
        if (fstat(in, &st) == 0 && S_ISREG(st.st_mode) && st.st_size > 0 &&
            lseek(in, 0, SEEK_CUR) == (off_t)src.pre_len) {
            msize = (size_t)st.st_size;
            map = mmap(NULL, msize, PROT_READ, MAP_PRIVATE, in, 0);
        }
        if (map != MAP_FAILED) {
            read_rc = compress_map(map, msize, in_name(o->input), pl, o->block_size);
            if (read_rc) pl_fail(pl);
            int frc = pl_finish(pl);
            munmap(map, msize);
            if (frc || read_rc) goto done;
            goto footer;
        }
        read_rc = compress_read(&src, in_name(o->input), pl, o->block_size);
    }
    if (read_rc) pl_fail(pl);
    if (pl_finish(pl) || read_rc) goto done;

footer:;
    uint8_t z[GENZ_FRAME_HDR_LEN + GENZ_END_PAYLOAD];
    uint8_t *zp = z + GENZ_FRAME_HDR_LEN;
    put_u64(zp, cs.orig_bytes);
    put_u64(zp + 8, cs.residues);
    put_u64(zp + 16, cs.records);
    put_u64(zp + 24, cs.blocks);
    memset(z, 0, GENZ_FRAME_HDR_LEN);
    z[0] = FRAME_END;
    put_u32(z + 4, GENZ_END_PAYLOAD);
    put_u32(z + 8, crc32_update(0, zp, GENZ_END_PAYLOAD));
    if (write_full(out.fd, z, sizeof z)) {
        msg_error("cannot write %s: %s", cs.out_name, strerror(errno));
        goto done;
    }
    cs.written += sizeof z;
    ok = 1;
    if (cs.raw_blocks && cs.raw_blocks * 2 >= cs.blocks && cs.orig_bytes > (1u << 20))
        msg_warn("%s: %llu of %llu blocks stored uncompressed (%s)", in_name(o->input),
                 (unsigned long long)cs.raw_blocks, (unsigned long long)cs.blocks,
                 fastq ? "not plain 4-line LF FASTQ, or not compressible"
                       : "does not look like nucleotide FASTA");

done:
    if (jobs) {
        for (int i = 0; i < nslots; i++) {
            buf_free(&jobs[i].raw);
            for (size_t k = 0; k < jobs[i].blkcap; k++) {
                buf_free(&jobs[i].blk[k].src.res);
                buf_free(&jobs[i].blk[k].src.hdr);
                free(jobs[i].blk[k].src.ev);
                buf_free(&jobs[i].blk[k].payload);
            }
            free(jobs[i].blk);
        }
    }
    free(jobs);
    free(ptrs);
    free(src.pre);
    if (in > 0) close(in);
    if (output_close(&out, ok)) ok = 0;
    if (ok) {
        print_stats("compressed", cs.orig_bytes, cs.written, cs.orig_bytes, now_seconds() - t0, o->threads);
        msg_info("%llu records, %llu residues, %llu blocks",
                 (unsigned long long)cs.records, (unsigned long long)cs.residues,
                 (unsigned long long)cs.blocks);
    }
    return ok ? 0 : 1;
}

/* =====================================================================
 * Decompression / test
 * ===================================================================== */

typedef struct {
    uint8_t mode;
    uint32_t payload_crc, out_len, out_crc;
    buf_t payload;
    buf_t out;
    block_stats_t st;
    uint64_t index;
} djob_t;

typedef struct {
    int fd;            /* -1 for test mode */
    int fastq;         /* archive holds FASTQ blocks */
    int alpha;         /* ALPHA_DNA / ALPHA_RNA, from the file header */
    int checksums;     /* the archive stores block checksums: verify them */
    const char *out_name;
    uint64_t blocks, orig_bytes, residues, records;
} dstate_t;

static int decompress_work(void *jp, void *ctx, void *user) {
    const dstate_t *ds = user;
    djob_t *j = jp;
    const char *why = NULL;
    if (ds->checksums && crc32_update(0, j->payload.p, j->payload.len) != j->payload_crc) {
        msg_error("block %llu: checksum mismatch in stored data (file is corrupt)",
                  (unsigned long long)j->index);
        return -1;
    }
    uint32_t crc = 0, *crcp = ds->checksums ? &crc : NULL;   /* no CRC work without checksums */
    int drc = ds->fastq
        ? fqb_decode(j->payload.p, j->payload.len, j->mode, ds->alpha, j->out_len, &j->out, crcp,
                     &((wscratch_t *)ctx)->f, &j->st, &why)
        : decode_block(j->payload.p, j->payload.len, j->mode, ds->alpha, j->out_len, &j->out, crcp, ctx, &j->st, &why);
    if (drc) {
        msg_error("block %llu: %s (file is corrupt)", (unsigned long long)j->index, why);
        return -1;
    }
    if (ds->checksums && crc != j->out_crc) {
        msg_error("block %llu: checksum mismatch in restored data", (unsigned long long)j->index);
        return -1;
    }
    return 0;
}

static int decompress_write(void *jp, void *user) {
    djob_t *j = jp;
    dstate_t *ds = user;
    if (ds->fd >= 0 && write_full(ds->fd, j->out.p, j->out.len)) {
        if (errno != EPIPE) msg_error("cannot write %s: %s", ds->out_name, strerror(errno));
        return -1;
    }
    ds->blocks++;
    ds->orig_bytes += j->out.len;
    ds->residues += j->st.residues;
    ds->records += j->st.records;
    return 0;
}

static int read_file_header(int fd, const char *name, uint32_t *block_size, int *fastq, int *alpha,
                            int *checksums) {
    uint8_t fh[GENZ_FILE_HDR_LEN];
    ssize_t r = read_full(fd, fh, sizeof fh);
    if (r < 0) { msg_error("cannot read %s: %s", name, strerror(errno)); return -1; }
    if ((size_t)r < GENZ_MAGIC_LEN || (memcmp(fh, GENZ_MAGIC, GENZ_MAGIC_LEN) != 0 &&
                                       memcmp(fh, GENZ_MAGIC_LEGACY, GENZ_MAGIC_LEN) != 0)) {
        msg_error("%s is not a genz file", name);
        return -1;
    }
    if (r != (ssize_t)sizeof fh) { msg_error("%s: truncated file header", name); return -1; }
    uint16_t ver = get_u16(fh + 8), flags = get_u16(fh + 10);
    int fq = (flags & GENZ_FLAG_FASTQ) != 0;
    if ((ver != GENZ_VERSION && ver != GENZ_VERSION_FASTQ) || fq != (ver == GENZ_VERSION_FASTQ)) {
        msg_error("%s: unsupported format version %u (this build reads versions %d and %d)", name, ver,
                  GENZ_VERSION, GENZ_VERSION_FASTQ);
        return -1;
    }
    if (flags & ~(GENZ_FLAG_FASTQ | GENZ_FLAG_RNA | GENZ_FLAG_NO_CRC)) {
        msg_error("%s uses features this build of GenZ does not know (header flags 0x%x); "
                  "use a newer GenZ", name, flags);
        return -1;
    }
    if (block_size) *block_size = get_u32(fh + 12);
    if (fastq) *fastq = fq;
    if (alpha) *alpha = (flags & GENZ_FLAG_RNA) ? ALPHA_RNA : ALPHA_DNA;
    if (checksums) *checksums = !(flags & GENZ_FLAG_NO_CRC);
    return 0;
}

typedef struct {
    uint64_t orig_bytes, residues, records, blocks;
} footer_t;

/* Reads a frame header.  Returns 1 = frame, 0 = clean EOF, -1 = error. */
static int read_frame_header(int fd, const char *name, uint8_t h[GENZ_FRAME_HDR_LEN]) {
    ssize_t r = read_full(fd, h, GENZ_FRAME_HDR_LEN);
    if (r < 0) { msg_error("cannot read %s: %s", name, strerror(errno)); return -1; }
    if (r == 0) return 0;
    if (r != GENZ_FRAME_HDR_LEN) { msg_error("%s: truncated file", name); return -1; }
    return 1;
}

static int read_footer(int fd, const char *name, const uint8_t h[GENZ_FRAME_HDR_LEN], footer_t *f) {
    uint8_t z[GENZ_END_PAYLOAD];
    if (h[1] || get_u16(h + 2) || get_u32(h + 4) != GENZ_END_PAYLOAD || get_u32(h + 12) || get_u32(h + 16)) {
        msg_error("%s: corrupt end record", name);
        return -1;
    }
    ssize_t r = read_full(fd, z, sizeof z);
    if (r != (ssize_t)sizeof z) { msg_error("%s: truncated file", name); return -1; }
    if (crc32_update(0, z, sizeof z) != get_u32(h + 8)) {
        msg_error("%s: checksum mismatch in end record", name);
        return -1;
    }
    f->orig_bytes = get_u64(z);
    f->residues = get_u64(z + 8);
    f->records = get_u64(z + 16);
    f->blocks = get_u64(z + 24);
    uint8_t extra;
    r = read_full(fd, &extra, 1);
    if (r > 0) msg_warn("%s: ignoring trailing data after end of archive", name);
    return 0;
}

static int decompress_read(int fd, const char *name, pipeline_t *pl, footer_t *f, int fastq) {
    uint8_t h[GENZ_FRAME_HDR_LEN];
    for (uint64_t idx = 0;; idx++) {
        int r = read_frame_header(fd, name, h);
        if (r < 0) return -1;
        if (r == 0) { msg_error("%s: truncated file (end record missing)", name); return -1; }
        if (h[0] == FRAME_END) return read_footer(fd, name, h, f);
        uint32_t plen = get_u32(h + 4);
        int mode_ok = fastq ? (h[1] == MODE_FQ || h[1] == MODE_FQ_RAW) : (h[1] == MODE_RAW || h[1] == MODE_2BIT);
        if (h[0] != FRAME_BLOCK || plen > GENZ_MAX_PAYLOAD || get_u16(h + 2) || !mode_ok) {
            msg_error("%s: corrupt block header at block %llu", name, (unsigned long long)idx);
            return -1;
        }
        djob_t *j = pl_acquire(pl);
        if (!j) return -1;
        j->index = idx;
        j->mode = h[1];
        j->payload_crc = get_u32(h + 8);
        j->out_len = get_u32(h + 12);
        j->out_crc = get_u32(h + 16);
        j->payload.len = 0;
        if (buf_reserve(&j->payload, plen)) { msg_error("out of memory"); return -1; }
        ssize_t got = read_full(fd, j->payload.p, plen);
        if (got < 0) { msg_error("cannot read %s: %s", name, strerror(errno)); return -1; }
        if ((uint32_t)got != plen) { msg_error("%s: truncated file", name); return -1; }
        j->payload.len = plen;
        pl_submit(pl);
    }
}

static int cmd_decompress(const opts_t *o_req, int test_only) {
    double t0 = now_seconds();
    opts_t o_eff = *o_req;
    const opts_t *o = &o_eff;
    const char *name = in_name(o->input);
    int in = input_open(o->input);
    if (in < 0) return 1;
    {
        struct stat st;
        uint8_t z[GENZ_END_PAYLOAD];
        uint64_t blocks = 0;
        if (fstat(in, &st) == 0 && S_ISREG(st.st_mode) && st.st_size > GENZ_END_PAYLOAD &&
            pread(in, z, sizeof z, st.st_size - GENZ_END_PAYLOAD) == (ssize_t)sizeof z) {
            blocks = get_u64(z + 24);
            if (blocks > (uint64_t)st.st_size / GENZ_FRAME_HDR_LEN) blocks = 0;
        }
        o_eff.threads = workers_for(o_req->threads, blocks, 32);
    }
    int fastq = 0, alpha = ALPHA_DNA;
    int checksums = 1;
    if (read_file_header(in, name, NULL, &fastq, &alpha, &checksums)) { if (in) close(in); return 1; }

    output_t out = {.fd = -1};
    if (!test_only && output_open(&out, o->output, o->force, 0)) { if (in) close(in); return 1; }

    dstate_t ds = {.fd = test_only ? -1 : out.fd, .fastq = fastq, .alpha = alpha, .checksums = checksums,
                   .out_name = out.path ? out.path : "(stdout)"};
    int nslots = job_slots(o->threads);
    djob_t *jobs = NULL;
    void **ptrs = NULL;
    footer_t f = {0};
    int ok = 0;

    if (alloc_jobs(&ptrs, (void **)&jobs, sizeof(djob_t), nslots)) { msg_error("out of memory"); goto done; }
    pipeline_t *pl = pl_start(o->threads, nslots, ptrs, decompress_work, scratch_new, scratch_free,
                              decompress_write, &ds);
    if (!pl) goto done;
    int read_rc = decompress_read(in, name, pl, &f, fastq);
    if (read_rc) pl_fail(pl);
    if (pl_finish(pl) || read_rc) goto done;

    if (f.blocks != ds.blocks || f.orig_bytes != ds.orig_bytes ||
        f.residues != ds.residues || f.records != ds.records) {
        msg_error("%s: totals do not match end record (file is corrupt)", name);
        goto done;
    }
    ok = 1;

done:
    if (jobs)
        for (int i = 0; i < nslots; i++) { buf_free(&jobs[i].payload); buf_free(&jobs[i].out); }
    free(jobs);
    free(ptrs);
    if (in > 0) close(in);
    if (!test_only && output_close(&out, ok)) ok = 0;
    if (ok) {
        double secs = now_seconds() - t0;
        if (test_only) {
            if (!g_quiet && !checksums)
                fprintf(stderr, "%s: structure OK, but this archive has no checksums (compressed without "
                        "--checksum), so damage inside the sequence data cannot be detected\n", name);
            else if (!g_quiet) fprintf(stderr, "%s: OK (%llu records, %llu residues)\n", name,
                                  (unsigned long long)ds.records, (unsigned long long)ds.residues);
            print_stats("tested", ds.orig_bytes, ds.orig_bytes, ds.orig_bytes, secs, o->threads);
        } else {
            print_stats("decompressed", ds.orig_bytes, ds.orig_bytes, ds.orig_bytes, secs, o->threads);
        }
    }
    return ok ? 0 : 1;
}

/* =====================================================================
 * Info
 * ===================================================================== */

static int skip_bytes(int fd, uint32_t n) {
    if (lseek(fd, n, SEEK_CUR) >= 0) return 0;
    uint8_t tmp[65536];
    while (n) {
        size_t want = n < sizeof tmp ? n : sizeof tmp;
        ssize_t r = read_full(fd, tmp, want);
        if (r != (ssize_t)want) return -1;
        n -= (uint32_t)want;
    }
    return 0;
}

static int cmd_info(const opts_t *o) {
    const char *name = in_name(o->input);
    int in = input_open(o->input);
    if (in < 0) return 1;
    uint32_t bs = 0;
    int rc = 1;
    uint64_t comp = GENZ_FILE_HDR_LEN, raw = 0, twobit = 0, sum_out = 0;
    footer_t f = {0};
    int fastq = 0;
    int alpha = ALPHA_DNA;
    int checksums = 1;
    if (read_file_header(in, name, &bs, &fastq, &alpha, &checksums)) goto out;
    for (;;) {
        uint8_t h[GENZ_FRAME_HDR_LEN];
        int r = read_frame_header(in, name, h);
        if (r < 0) goto out;
        if (r == 0) { msg_error("%s: truncated file (end record missing)", name); goto out; }
        comp += GENZ_FRAME_HDR_LEN;
        if (h[0] == FRAME_END) {
            if (read_footer(in, name, h, &f)) goto out;
            comp += GENZ_END_PAYLOAD;
            break;
        }
        if (h[0] != FRAME_BLOCK) { msg_error("%s: corrupt block header", name); goto out; }
        uint32_t plen = get_u32(h + 4);
        if (skip_bytes(in, plen)) { msg_error("%s: truncated file", name); goto out; }
        comp += plen;
        sum_out += get_u32(h + 12);
        if (h[1] == MODE_RAW || h[1] == MODE_FQ_RAW) raw++; else twobit++;
    }
    if (sum_out != f.orig_bytes || raw + twobit != f.blocks) {
        msg_error("%s: block headers do not match end record (file is corrupt)", name);
        goto out;
    }
    char a[32], b[32], c[32];
    format_size(a, sizeof a, f.orig_bytes);
    format_size(b, sizeof b, comp);
    format_size(c, sizeof c, bs);
    printf("file:              %s\n", name);
    printf("checksums:         %s\n", checksums ? "yes (every block)" : "no (compressed without --checksum)");
    printf("content:           %s, %s alphabet (A C G %c packed)\n", fastq ? "FASTQ" : "FASTA",
           alpha_name(alpha), alpha_t(alpha));
    printf("format version:    %d\n", fastq ? GENZ_VERSION_FASTQ : GENZ_VERSION);
    printf("block size:        %s (%u residues)\n", c, bs);
    printf("blocks:            %llu (%llu encoded, %llu stored)\n", (unsigned long long)f.blocks,
           (unsigned long long)twobit, (unsigned long long)raw);
    printf("records:           %llu\n", (unsigned long long)f.records);
    printf("%s          %llu\n", fastq ? "bases:   " : "residues:", (unsigned long long)f.residues);
    printf("original size:     %s (%llu bytes)\n", a, (unsigned long long)f.orig_bytes);
    printf("compressed size:   %s (%llu bytes)\n", b, (unsigned long long)comp);
    if (comp)
        printf("ratio:             %.3f (%.2f%% of original, %.3f bits/residue)\n",
               (double)f.orig_bytes / (double)comp, f.orig_bytes ? 100.0 * (double)comp / (double)f.orig_bytes : 0.0,
               f.residues ? 8.0 * (double)comp / (double)f.residues : 0.0);
    rc = 0;
out:
    if (in > 0) close(in);
    return rc;
}

/* =====================================================================
 * Tags files (fastq/fasta-encode --tags): shared reader and writer
 * ===================================================================== */

/* Converts a chunk's "<record within chunk>~<tag>" lines to the file-wide
 * "<skip>~<tag>" form and writes them.  *last is the global index after the
 * previous tagged record. */
static int side_write_chunk(int fd, const char *name, uint64_t *last, uint64_t first_rec,
                            const buf_t *side, buf_t *line) {
    if (!side->len) return 0;
    line->len = 0;
    const uint8_t *p = side->p, *end = side->p + side->len;
    while (p < end) {
        uint64_t local = 0;
        while (*p >= '0' && *p <= '9') local = local * 10 + (uint64_t)(*p++ - '0');
        const uint8_t *nl = memchr(p, '\n', (size_t)(end - p));
        uint64_t global = first_rec + local;
        char num[24];
        int k = snprintf(num, sizeof num, "%llu", (unsigned long long)(global - *last));
        if (buf_put(line, num, (size_t)k) || buf_put(line, p, (size_t)(nl - p) + 1)) {
            msg_error("out of memory");
            return -1;
        }
        *last = global + 1;
        p = nl + 1;
    }
    if (write_full(fd, line->p, line->len)) {
        msg_error("cannot write %s: %s", name, strerror(errno));
        return -1;
    }
    return 0;
}

/* Reader for a tags file. */
typedef struct {
    FILE *f;
    const char *name;
    char *line;
    size_t cap;
    uint64_t next;           /* global index of the pending entry */
    uint64_t after;          /* global index after the previous entry */
    const char *tag;         /* pending tag text (in line), with '\n' */
    size_t tag_len;
    int have, done;
    uint64_t total;          /* from "#records N" */
    uint64_t lineno;
} side_reader_t;

#define SIDE_MAGIC_FASTQ "#genz-fastq-tags 1"
#define SIDE_MAGIC_FASTA "#genz-fasta-tags 1"
/* tags files written before the GenZ name start with "#fazip-..." */
#define SIDE_LEGACY_PREFIX "#fazip-"

static int side_advance(side_reader_t *sr) {
    sr->have = 0;
    if (sr->done) return 0;
    ssize_t n = getline(&sr->line, &sr->cap, sr->f);
    sr->lineno++;
    if (n < 0) {
        if (ferror(sr->f)) msg_error("cannot read %s: %s", sr->name, strerror(errno));
        else msg_error("%s: truncated tags file (\"#records\" line missing)", sr->name);
        return -1;
    }
    if (strncmp(sr->line, "#records ", 9) == 0) {
        char *e;
        sr->total = strtoull(sr->line + 9, &e, 10);
        if (e == sr->line + 9 || (*e != '\n' && *e != 0)) goto bad;
        sr->done = 1;
        return 0;
    }
    char *p = sr->line, *e;
    if (*p < '0' || *p > '9') goto bad;
    unsigned long long skip = strtoull(p, &e, 10);
    if (*e != '~' || sr->line[n - 1] != '\n') goto bad;
    sr->next = sr->after + skip;
    sr->after = sr->next + 1;
    sr->tag = e + 1;
    sr->tag_len = (size_t)(sr->line + n - (e + 1));
    sr->have = 1;
    return 0;
bad:
    msg_error("%s: line %llu is not a valid tag line", sr->name, (unsigned long long)sr->lineno);
    return -1;
}

static int side_open(side_reader_t *sr, const char *path, const char *magic, const char *kind) {
    memset(sr, 0, sizeof *sr);
    sr->name = path;
    sr->f = fopen(path, "r");
    if (!sr->f) { msg_error("cannot open %s: %s", path, strerror(errno)); return -1; }
    ssize_t n = getline(&sr->line, &sr->cap, sr->f);
    sr->lineno = 1;
    size_t ml = strlen(magic);
    /* accept "#genz-<kind>-tags 1" and the pre-GenZ "#fazip-<kind>-tags 1" */
    char legacy[64];
    snprintf(legacy, sizeof legacy, "%s%s\n", SIDE_LEGACY_PREFIX, magic + strlen("#genz-"));
    int ok = n >= 0 && ((strncmp(sr->line, magic, ml) == 0 && sr->line[ml] == '\n') ||
                        strcmp(sr->line, legacy) == 0);
    if (!ok) {
        msg_error("%s is not a GenZ %s tags file", path, kind);
        return -1;
    }
    return side_advance(sr);
}

static void side_close(side_reader_t *sr) {
    if (sr->f) fclose(sr->f);
    free(sr->line);
}

/* Gives a chunk holding records [first, end) its tag lines, in the
 * chunk-local "<record>~<tag>" form; the last chunk takes all that remain. */
static int side_fill(side_reader_t *sr, buf_t *side, uint64_t first, uint64_t end, int last) {
    side->len = 0;
    while (sr->have && (last || sr->next < end)) {
        char num[24];
        int k = snprintf(num, sizeof num, "%llu", (unsigned long long)(sr->next - first));
        if (buf_put(side, num, (size_t)k) || buf_put(side, "~", 1) ||
            buf_put(side, sr->tag, sr->tag_len)) { msg_error("out of memory"); return -1; }
        if (side_advance(sr)) return -1;
    }
    return 0;
}

/* Opens the tags file for an encode (output) or decode (input) run. */
static int side_begin(const char *path, int decode, int force, const char *magic, const char *kind,
                      output_t *sout, side_reader_t *sr) {
    if (!path) return 0;
    if (decode) return side_open(sr, path, magic, kind);
    if (output_open(sout, path, force, 0)) return -1;
    char head[64];
    int k = snprintf(head, sizeof head, "%s\n", magic);
    if (write_full(sout->fd, head, (size_t)k)) {
        msg_error("cannot write %s: %s", path, strerror(errno));
        return -1;
    }
    return 0;
}

/* Writes the "#records" line (encode) or checks it (decode). */
static int side_end(const char *path, int decode, output_t *sout, side_reader_t *sr,
                    uint64_t records, const char *input, const char *unit) {
    if (!path) return 0;
    if (!decode) {
        char foot[48];
        int k = snprintf(foot, sizeof foot, "#records %llu\n", (unsigned long long)records);
        if (write_full(sout->fd, foot, (size_t)k)) {
            msg_error("cannot write %s: %s", path, strerror(errno));
            return -1;
        }
        return 0;
    }
    if (!sr->done) { msg_error("%s: truncated tags file", path); return -1; }
    if (sr->total != records) {
        msg_error("%s was written for %llu %s but %s has %llu; it belongs to another file",
                  path, (unsigned long long)sr->total, unit, input, (unsigned long long)records);
        return -1;
    }
    return 0;
}

/* =====================================================================
 * FASTQ encode / decode
 * ===================================================================== */

#define FQ_CHUNK (4u * 1024 * 1024)

typedef struct {
    buf_t in, out, check, side;
    uint64_t first_rec;
    fq_stats_t st;
    /* compress --fastq: out holds the block payload */
    uint8_t mode;
    uint32_t out_crc;
    uint64_t reads, bases;
} fqjob_t;

typedef struct {
    int fd;
    const char *out_name;
    int decode, verify, use_side, keep_case, alpha;
    uint64_t records, tagged, moved, tag_bytes, bytes_in, bytes_out;
    /* tags file output (fastq-encode --tags) */
    int side_fd;
    const char *side_name;
    uint64_t side_last;      /* global index of the last tagged read + 1 */
    buf_t side_line;
} fqstate_t;

static int fq_work(void *jp, void *ctx, void *user) {
    (void)ctx;
    fqjob_t *j = jp;
    fqstate_t *fs = user;
    fq_error_t e = {0, NULL};
    int rc = fs->decode
        ? fq_decode_chunk(j->in.p, j->in.len, &j->out, fs->use_side ? j->side.p : NULL, j->side.len, &j->st, &e)
        : fq_encode_chunk(j->in.p, j->in.len, fs->keep_case, fs->alpha, &j->out, fs->use_side ? &j->side : NULL,
                          &j->st, &e);
    if (rc) {
        uint64_t rec = j->first_rec + e.record;
        msg_error("record %llu (line %llu): %s", (unsigned long long)rec + 1,
                  (unsigned long long)rec * 4 + 1, e.why);
        return -1;
    }
    if (!fs->decode && fs->verify) {
        fq_stats_t st2;
        if (fq_decode_chunk(j->out.p, j->out.len, &j->check, fs->use_side ? j->side.p : NULL,
                            j->side.len, &st2, &e) ||
            j->check.len != j->in.len || memcmp(j->check.p, j->in.p, j->in.len) != 0) {
            msg_error("records %llu-%llu: verification failed; this is a bug, please report it",
                      (unsigned long long)j->first_rec + 1,
                      (unsigned long long)(j->first_rec + j->st.records));
            return -1;
        }
    }
    return 0;
}

static int fq_write(void *jp, void *user) {
    fqjob_t *j = jp;
    fqstate_t *fs = user;
    if (write_full(fs->fd, j->out.p, j->out.len)) {
        if (errno != EPIPE) msg_error("cannot write %s: %s", fs->out_name, strerror(errno));
        return -1;
    }
    if (fs->use_side && !fs->decode &&
        side_write_chunk(fs->side_fd, fs->side_name, &fs->side_last, j->first_rec, &j->side, &fs->side_line))
        return -1;
    fs->records += j->st.records;
    fs->tagged += j->st.tagged;
    fs->moved += j->st.moved_bases;
    fs->tag_bytes += j->st.tag_bytes;
    fs->bytes_in += j->in.len;
    fs->bytes_out += j->out.len;
    return 0;
}

/* Hands the pipeline chunks of about FQ_CHUNK bytes that end on a 4-line
 * record boundary.  A record larger than the chunk size grows its chunk.
 * With a tags file, each chunk also gets the tag lines of its own reads. */
static int fq_read(src_t *src, const char *name, pipeline_t *pl, side_reader_t *sr, size_t chunk) {
    buf_t carry = {0};
    uint64_t rec = 0;
    int eof = 0, rc = -1;
    while (!eof || carry.len) {
        fqjob_t *j = pl_acquire(pl);
        if (!j) goto out;
        j->in.len = 0;
        if (buf_put(&j->in, carry.p, carry.len)) { msg_error("out of memory"); goto out; }
        carry.len = 0;
        size_t scanned = 0, cut = 0;
        uint64_t lines = 0, lines_at_cut = 0;
        for (;;) {
            while (scanned < j->in.len) {
                uint8_t *nl = memchr(j->in.p + scanned, '\n', j->in.len - scanned);
                if (!nl) { scanned = j->in.len; break; }
                scanned = (size_t)(nl - j->in.p) + 1;
                if (++lines % 4 == 0) { cut = scanned; lines_at_cut = lines; }
            }
            if (eof) { cut = j->in.len; lines_at_cut = lines; break; }
            if (j->in.len >= chunk && cut) break;
            if (buf_reserve(&j->in, chunk)) { msg_error("out of memory"); goto out; }
            ssize_t r = src_read(src, j->in.p + j->in.len, chunk);
            if (r < 0) {
                if (errno == EINTR) continue;
                msg_error("cannot read %s: %s", name, strerror(errno));
                goto out;
            }
            if (r == 0) eof = 1;
            j->in.len += (size_t)r;
        }
        if (cut < j->in.len) {
            if (buf_put(&carry, j->in.p + cut, j->in.len - cut)) { msg_error("out of memory"); goto out; }
            j->in.len = cut;
        }
        if (j->in.len == 0) break;
        j->first_rec = rec;
        rec += lines_at_cut / 4;
        if (sr && side_fill(sr, &j->side, j->first_rec, rec, eof && carry.len == 0)) goto out;
        pl_submit(pl);
    }
    rc = 0;
out:
    buf_free(&carry);
    return rc;
}

/* compress: FASTQ input into .genz blocks (fqblock.c) */
static int fqz_work(void *jp, void *ctx, void *user) {
    const cstate_t *cs = user;
    fqjob_t *j = jp;
    if (j->in.len > UINT32_MAX - 1 || j->in.len > GENZ_MAX_PAYLOAD) {
        msg_error("a FASTQ record group is larger than 1 GiB");
        return -1;
    }
    if (fqb_encode(j->in.p, j->in.len, cs->alpha, &j->out, &j->mode, &((wscratch_t *)ctx)->f, &j->reads,
                   &j->bases)) {
        msg_error("out of memory while encoding");
        return -1;
    }
    j->out_crc = cs->checksum ? crc32_update(0, j->in.p, j->in.len) : 0;
    return 0;
}

static int fqz_write(void *jp, void *user) {
    fqjob_t *j = jp;
    cstate_t *cs = user;
    uint8_t h[GENZ_FRAME_HDR_LEN];
    h[0] = FRAME_BLOCK;
    h[1] = j->mode;
    put_u16(h + 2, 0);
    put_u32(h + 4, (uint32_t)j->out.len);
    put_u32(h + 8, cs->checksum ? crc32_update(0, j->out.p, j->out.len) : 0);
    put_u32(h + 12, (uint32_t)j->in.len);
    put_u32(h + 16, j->out_crc);
    if (write_full(cs->fd, h, sizeof h) || write_full(cs->fd, j->out.p, j->out.len)) {
        msg_error("cannot write %s: %s", cs->out_name, strerror(errno));
        return -1;
    }
    cs->blocks++;
    cs->orig_bytes += j->in.len;
    cs->residues += j->bases;
    cs->records += j->reads;
    cs->written += sizeof h + j->out.len;
    cs->raw_blocks += j->mode == MODE_FQ_RAW;
    return 0;
}

static int compress_fastq(const opts_t *o, src_t *src, cstate_t *cs) {
    int nslots = job_slots(o->threads), rc = -1;
    fqjob_t *jobs = NULL;
    void **ptrs = NULL;
    if (alloc_jobs(&ptrs, (void **)&jobs, sizeof(fqjob_t), nslots)) { msg_error("out of memory"); goto done; }
    pipeline_t *pl = pl_start(o->threads, nslots, ptrs, fqz_work, scratch_new, scratch_free, fqz_write, cs);
    if (!pl) goto done;
    int read_rc = fq_read(src, in_name(o->input), pl, NULL, o->block_size);
    if (read_rc) pl_fail(pl);
    if (pl_finish(pl) || read_rc) goto done;
    rc = 0;
done:
    if (jobs)
        for (int i = 0; i < nslots; i++) {
            buf_free(&jobs[i].in); buf_free(&jobs[i].out); buf_free(&jobs[i].check); buf_free(&jobs[i].side);
        }
    free(jobs);
    free(ptrs);
    return rc;
}

static int cmd_fastq(const opts_t *o, int decode) {
    double t0 = now_seconds();
    int in = input_open(o->input);
    if (in < 0) return 1;
    output_t out;
    if (output_open(&out, o->output, o->force, 0)) { if (in) close(in); return 1; }

    fqstate_t fs = {.fd = out.fd, .out_name = out.path ? out.path : "(stdout)",
                    .decode = decode, .verify = o->verify, .use_side = o->tags != NULL,
                    .side_fd = -1, .side_name = o->tags, .keep_case = o->keep_case, .alpha = o->alpha};
    int nslots = 2 * o->threads + 2, ok = 0;
    fqjob_t *jobs = NULL;
    void **ptrs = NULL;
    output_t sout = {.fd = -1};
    side_reader_t sr = {0};
    if (side_begin(o->tags, decode, o->force, SIDE_MAGIC_FASTQ, "FASTQ", &sout, &sr)) goto done;
    fs.side_fd = sout.fd;
    if (alloc_jobs(&ptrs, (void **)&jobs, sizeof(fqjob_t), nslots)) { msg_error("out of memory"); goto done; }
    pipeline_t *pl = pl_start(o->threads, nslots, ptrs, fq_work, NULL, NULL, fq_write, &fs);
    if (!pl) goto done;
    src_t src = {.fd = in};
    if (!decode) {
        int dummy;
        if (detect_fastq(&src, in_name(o->input), &dummy)) { free(src.pre); pl_fail(pl); pl_finish(pl); goto done; }
        check_alphabet(&src, 1, o->alpha, in_name(o->input));
    }
    int read_rc = fq_read(&src, in_name(o->input), pl, o->tags && decode ? &sr : NULL, FQ_CHUNK);
    free(src.pre);
    if (read_rc) pl_fail(pl);
    if (pl_finish(pl) || read_rc) goto done;
    if (side_end(o->tags, decode, &sout, &sr, fs.records, in_name(o->input), "reads")) goto done;
    ok = 1;

done:
    if (jobs)
        for (int i = 0; i < nslots; i++) {
            buf_free(&jobs[i].in); buf_free(&jobs[i].out); buf_free(&jobs[i].check);
            buf_free(&jobs[i].side);
        }
    free(jobs);
    free(ptrs);
    buf_free(&fs.side_line);
    side_close(&sr);
    if (in > 0) close(in);
    if (sout.path && output_close(&sout, ok)) ok = 0;
    if (output_close(&out, ok)) ok = 0;
    if (ok) {
        print_stats(decode ? "fastq-decode" : "fastq-encode", fs.bytes_in, fs.bytes_out,
                    fs.bytes_in, now_seconds() - t0, o->threads);
        msg_info("%llu records, %llu tagged, %llu bases %s, %llu tag bytes",
                 (unsigned long long)fs.records, (unsigned long long)fs.tagged,
                 (unsigned long long)fs.moved, decode ? "restored" : "moved into headers",
                 (unsigned long long)fs.tag_bytes);
    }
    return ok ? 0 : 1;
}

/* =====================================================================
 * FASTA text mode encode / decode
 * ===================================================================== */

#define FA_CHUNK (4u * 1024 * 1024)

typedef struct {
    buf_t in, out, check, side;
    fa_scratch_t sc;
    uint64_t first_rec;
    fa_stats_t st;
} fajob_t;

typedef struct {
    int fd;
    const char *out_name, *in_name;
    int decode, verify, warned, use_side, keep_case, alpha;
    uint64_t records, tagged, removed, lower_runs, tag_bytes, bytes_in, bytes_out;
    int side_fd;
    const char *side_name;
    uint64_t side_last;
    buf_t side_line;
} fastate_t;

static int fa_work(void *jp, void *ctx, void *user) {
    (void)ctx;
    fajob_t *j = jp;
    fastate_t *fs = user;
    fa_error_t e = {0, NULL};
    const uint8_t *side = fs->use_side ? j->side.p : NULL;
    int rc = fs->decode
        ? fa_decode_chunk(j->in.p, j->in.len, &j->out, side, j->side.len, &j->sc, &j->st, &e)
        : fa_encode_chunk(j->in.p, j->in.len, fs->keep_case, fs->alpha, &j->out, fs->use_side ? &j->side : NULL, &j->sc,
                          &j->st, &e);
    if (rc) {
        msg_error("record %llu: %s", (unsigned long long)(j->first_rec + e.record + 1), e.why);
        return -1;
    }
    if (!fs->decode && fs->verify) {
        fa_stats_t st2;
        if (fa_decode_chunk(j->out.p, j->out.len, &j->check, fs->use_side ? j->side.p : NULL,
                            j->side.len, &j->sc, &st2, &e) ||
            j->check.len != j->in.len || memcmp(j->check.p, j->in.p, j->in.len) != 0) {
            msg_error("records %llu-%llu: verification failed; this is a bug, please report it",
                      (unsigned long long)j->first_rec + 1,
                      (unsigned long long)(j->first_rec + j->st.records));
            return -1;
        }
    }
    return 0;
}

static int fa_write(void *jp, void *user) {
    fajob_t *j = jp;
    fastate_t *fs = user;
    if (write_full(fs->fd, j->out.p, j->out.len)) {
        if (errno != EPIPE) msg_error("cannot write %s: %s", fs->out_name, strerror(errno));
        return -1;
    }
    if (fs->use_side && !fs->decode &&
        side_write_chunk(fs->side_fd, fs->side_name, &fs->side_last, j->first_rec, &j->side, &fs->side_line))
        return -1;
    if (j->st.preamble && !fs->warned && !fs->decode) {
        msg_warn("%s: data before the first '>' header was copied unchanged", fs->in_name);
        fs->warned = 1;
    }
    fs->records += j->st.records;
    fs->tagged += j->st.tagged;
    fs->removed += j->st.removed;
    fs->lower_runs += j->st.lower_runs;
    fs->tag_bytes += j->st.tag_bytes;
    fs->bytes_in += j->in.len;
    fs->bytes_out += j->out.len;
    /* a slot that held a huge record gives its memory back, so -m bounds
     * resident memory and not only the data in flight */
    if (j->in.cap > 4 * FA_CHUNK) {
        buf_free(&j->in); buf_free(&j->out); buf_free(&j->check); buf_free(&j->side);
        fa_scratch_free(&j->sc);
    }
    return 0;
}

/* Hands the pipeline chunks of at least FA_CHUNK bytes that end where a
 * line starting with '>' begins, so every chunk holds whole records. */
static int fa_read(src_t *src, const char *name, pipeline_t *pl, side_reader_t *sr) {
    buf_t carry = {0};
    uint64_t rec = 0;
    int eof = 0, rc = -1;
    while (!eof || carry.len) {
        fajob_t *j = pl_acquire(pl);
        if (!j) goto out;
        j->in.len = 0;
        if (buf_put(&j->in, carry.p, carry.len)) { msg_error("out of memory"); goto out; }
        carry.len = 0;
        size_t scanned = 0, cut = 0;
        uint64_t headers = 0, headers_before_cut = 0;
        for (;;) {
            while (scanned < j->in.len) {
                uint8_t *g = memchr(j->in.p + scanned, '>', j->in.len - scanned);
                if (!g) { scanned = j->in.len; break; }
                size_t pos = (size_t)(g - j->in.p);
                scanned = pos + 1;
                if (pos == 0 || j->in.p[pos - 1] == '\n') {
                    if (pos > 0) { cut = pos; headers_before_cut = headers; }
                    headers++;
                }
            }
            if (eof) { cut = j->in.len; headers_before_cut = headers; break; }
            if (j->in.len >= FA_CHUNK && cut) break;
            if (buf_reserve(&j->in, FA_CHUNK)) { msg_error("out of memory"); goto out; }
            ssize_t r = src_read(src, j->in.p + j->in.len, FA_CHUNK);
            if (r < 0) {
                if (errno == EINTR) continue;
                msg_error("cannot read %s: %s", name, strerror(errno));
                goto out;
            }
            if (r == 0) eof = 1;
            j->in.len += (size_t)r;
        }
        if (cut < j->in.len) {
            if (buf_put(&carry, j->in.p + cut, j->in.len - cut)) { msg_error("out of memory"); goto out; }
            j->in.len = cut;
        }
        if (j->in.len == 0) break;
        j->first_rec = rec;
        rec += headers_before_cut;
        if (sr && side_fill(sr, &j->side, j->first_rec, rec, eof && carry.len == 0)) goto out;
        pl_submit_cost(pl, 2 * (uint64_t)j->in.len);
    }
    rc = 0;
out:
    buf_free(&carry);
    return rc;
}

static uint64_t default_memory(void) {
    long pages = sysconf(_SC_PHYS_PAGES), psize = sysconf(_SC_PAGESIZE);
    uint64_t m = (pages > 0 && psize > 0) ? (uint64_t)pages * (uint64_t)psize / 4 : (1ull << 30);
    return m < (256ull << 20) ? (256ull << 20) : m;
}

static int cmd_fasta_text(const opts_t *o, int decode) {
    double t0 = now_seconds();
    int in = input_open(o->input);
    if (in < 0) return 1;
    output_t out;
    if (output_open(&out, o->output, o->force, 0)) { if (in) close(in); return 1; }

    fastate_t fs = {.fd = out.fd, .out_name = out.path ? out.path : "(stdout)",
                    .in_name = in_name(o->input), .decode = decode, .verify = o->verify,
                    .use_side = o->tags != NULL, .side_fd = -1, .side_name = o->tags,
                    .keep_case = o->keep_case, .alpha = o->alpha};
    int nslots = 2 * o->threads + 2, ok = 0;
    fajob_t *jobs = NULL;
    void **ptrs = NULL;
    output_t sout = {.fd = -1};
    side_reader_t sr = {0};
    if (side_begin(o->tags, decode, o->force, SIDE_MAGIC_FASTA, "FASTA", &sout, &sr)) goto done;
    fs.side_fd = sout.fd;
    if (alloc_jobs(&ptrs, (void **)&jobs, sizeof(fajob_t), nslots)) { msg_error("out of memory"); goto done; }
    pipeline_t *pl = pl_start(o->threads, nslots, ptrs, fa_work, NULL, NULL, fa_write, &fs);
    if (!pl) goto done;
    pl_set_budget(pl, o->memory ? o->memory : default_memory());
    src_t src = {.fd = in};
    if (!decode) {
        int dummy;
        if (detect_fastq(&src, in_name(o->input), &dummy)) { free(src.pre); pl_fail(pl); pl_finish(pl); goto done; }
        check_alphabet(&src, 0, o->alpha, in_name(o->input));
    }
    int read_rc = fa_read(&src, in_name(o->input), pl, o->tags && decode ? &sr : NULL);
    free(src.pre);
    if (read_rc) pl_fail(pl);
    if (pl_finish(pl) || read_rc) goto done;
    if (side_end(o->tags, decode, &sout, &sr, fs.records, in_name(o->input), "records")) goto done;
    ok = 1;

done:
    if (jobs)
        for (int i = 0; i < nslots; i++) {
            buf_free(&jobs[i].in); buf_free(&jobs[i].out); buf_free(&jobs[i].check);
            buf_free(&jobs[i].side);
            fa_scratch_free(&jobs[i].sc);
        }
    free(jobs);
    free(ptrs);
    buf_free(&fs.side_line);
    side_close(&sr);
    if (in > 0) close(in);
    if (sout.path && output_close(&sout, ok)) ok = 0;
    if (output_close(&out, ok)) ok = 0;
    if (ok) {
        print_stats(decode ? "fasta-decode" : "fasta-encode", fs.bytes_in, fs.bytes_out,
                    fs.bytes_in, now_seconds() - t0, o->threads);
        msg_info("%llu records, %llu tagged, %llu bytes %s, %llu lowercase stretches, %llu tag bytes",
                 (unsigned long long)fs.records, (unsigned long long)fs.tagged,
                 (unsigned long long)fs.removed, decode ? "restored" : "moved into headers",
                 (unsigned long long)fs.lower_runs, (unsigned long long)fs.tag_bytes);
    }
    return ok ? 0 : 1;
}

/* =====================================================================
 * Command line
 * ===================================================================== */

enum { CMD_COMPRESS, CMD_DECOMPRESS, CMD_TEST, CMD_INFO, CMD_FQ_ENCODE, CMD_FQ_DECODE, CMD_FA_ENCODE, CMD_FA_DECODE };

/* ---------------------------------------------------------------------
 * Output names and directories
 * --------------------------------------------------------------------- */

/* mkdir -p for the directory part of path (or path itself when is_dir). */
static int make_dirs(const char *path, int is_dir) {
    char *d = strdup(path);
    if (!d) { msg_error("out of memory"); return -1; }
    if (!is_dir) {
        char *slash = strrchr(d, '/');
        if (!slash) { free(d); return 0; }
        *slash = 0;
    }
    for (char *p = d + 1; ; p++) {
        int last = *p == 0;
        if (*p == '/' || last) {
            char c = *p;
            *p = 0;
            if (*d && mkdir(d, 0777) != 0 && errno != EEXIST) {
                msg_error("cannot create directory %s: %s", d, strerror(errno));
                free(d);
                return -1;
            }
            *p = c;
        }
        if (last) break;
    }
    free(d);
    return 0;
}

static const char *const SEQ_EXT[] = {".fastq", ".fq", ".fasta", ".fa", ".fna", ".ffn", ".frn", ".fas", ".seq", NULL};

static int has_suffix(const char *s, const char *suf) {
    size_t a = strlen(s), b = strlen(suf);
    return a >= b && strcmp(s + a - b, suf) == 0;
}

/* Length of the base name without a known sequence extension. */
static size_t stem_len(const char *name) {
    for (int i = 0; SEQ_EXT[i]; i++)
        if (has_suffix(name, SEQ_EXT[i]) && strlen(name) > strlen(SEQ_EXT[i]))
            return strlen(name) - strlen(SEQ_EXT[i]);
    return strlen(name);
}

/* Output file name derived from the input file name for a command. */
static char *derived_name(int cmd, const char *input) {
    const char *base = strrchr(input, '/');
    base = base ? base + 1 : input;
    size_t n = strlen(base), stem = stem_len(base);
    char *r = malloc(n + 16);
    if (!r) return NULL;
    switch (cmd) {
        case CMD_COMPRESS:
            snprintf(r, n + 16, "%s.genz", base);
            break;
        case CMD_DECOMPRESS:
            if (has_suffix(base, ".genz") && n > 5) snprintf(r, n + 16, "%.*s", (int)(n - 5), base);
            else if (has_suffix(base, ".faz") && n > 4) snprintf(r, n + 16, "%.*s", (int)(n - 4), base);
            else snprintf(r, n + 16, "%s.out", base);
            break;
        case CMD_FQ_ENCODE: case CMD_FA_ENCODE:          /* reads.fq -> reads.acgtn.fq */
            snprintf(r, n + 16, "%.*s.acgtn%s", (int)stem, base, base + stem);
            break;
        default:                                          /* reads.acgtn.fq -> reads.fq */
            if (stem >= 6 && strncmp(base + stem - 6, ".acgtn", 6) == 0)
                snprintf(r, n + 16, "%.*s%s", (int)(stem - 6), base, base + stem);
            else
                snprintf(r, n + 16, "%.*s.decoded%s", (int)stem, base, base + stem);
            break;
    }
    return r;
}

/* Turns -o into a file path: a directory (existing, or ending in '/')
 * gets a name derived from the input; missing directories are created.
 * Returns 0 and sets *out (NULL = standard output), or -1. */
static int resolve_output(int cmd, const char *input, const char *output, char **out) {
    *out = NULL;
    if (!output || !strcmp(output, "-")) return 0;
    struct stat st;
    int is_dir = has_suffix(output, "/") || (stat(output, &st) == 0 && S_ISDIR(st.st_mode));
    if (!is_dir) {
        if (make_dirs(output, 0)) return -1;
        *out = strdup(output);
        return *out ? 0 : -1;
    }
    if (!input || !strcmp(input, "-")) {
        msg_error("-o %s is a directory; a file name cannot be derived from standard input", output);
        return -1;
    }
    if (make_dirs(output, 1)) return -1;
    char *name = derived_name(cmd, input);
    if (!name) return -1;
    size_t len = strlen(output) + strlen(name) + 2;
    *out = malloc(len);
    if (*out) snprintf(*out, len, "%s%s%s", output, has_suffix(output, "/") ? "" : "/", name);
    free(name);
    return *out ? 0 : -1;
}

/* --tags given as a directory: <original file name>.tags inside it. */
static int resolve_tags(int cmd, const char *input, const char *tags, char **out) {
    *out = NULL;
    if (!tags) return 0;
    struct stat st;
    int is_dir = has_suffix(tags, "/") || (stat(tags, &st) == 0 && S_ISDIR(st.st_mode));
    int encode = cmd == CMD_FQ_ENCODE || cmd == CMD_FA_ENCODE;
    if (!is_dir) {
        if (encode && make_dirs(tags, 0)) return -1;
        *out = strdup(tags);
        return *out ? 0 : -1;
    }
    if (!input || !strcmp(input, "-")) {
        msg_error("--tags %s is a directory; a file name cannot be derived from standard input", tags);
        return -1;
    }
    if (encode && make_dirs(tags, 1)) return -1;
    char *orig = encode ? strdup(strrchr(input, '/') ? strrchr(input, '/') + 1 : input)
                        : derived_name(cmd, input);
    if (!orig) return -1;
    size_t len = strlen(tags) + strlen(orig) + 8;
    *out = malloc(len);
    if (*out) snprintf(*out, len, "%s%s%s.tags", tags, has_suffix(tags, "/") ? "" : "/", orig);
    free(orig);
    return *out ? 0 : -1;
}

static int parse_threads(const char *s, int *out) {
    char *end;
    errno = 0;
    long v = strtol(s, &end, 10);
    if (errno || end == s || *end || v < 1 || v > MAX_THREADS) {
        msg_error("invalid thread count '%s' (expected 1-%d)", s, MAX_THREADS);
        return -1;
    }
    *out = (int)v;
    return 0;
}

static int parse_size(const char *s, uint32_t *out) {
    char *end;
    errno = 0;
    unsigned long long v = strtoull(s, &end, 10);
    if (errno || end == s || s[0] == '-') goto bad;
    unsigned long long mul = 1;
    if (*end) {
        switch (*end) {
            case 'k': case 'K': mul = 1ull << 10; break;
            case 'm': case 'M': mul = 1ull << 20; break;
            case 'g': case 'G': mul = 1ull << 30; break;
            default: goto bad;
        }
        end++;
        if (*end == 'i' || *end == 'I') end++;
        if (*end == 'b' || *end == 'B') end++;
        if (*end) goto bad;
    }
    if (v > (1ull << 40) / mul) goto bad;
    v *= mul;
    if (v < GENZ_MIN_BLOCK || v > GENZ_MAX_BLOCK) {
        msg_error("block size '%s' out of range (64K-256M)", s);
        return -1;
    }
    *out = (uint32_t)v;
    return 0;
bad:
    msg_error("invalid block size '%s' (examples: 4M, 512K, 16777216)", s);
    return -1;
}

static int parse_memory(const char *s, uint64_t *out) {
    char *end;
    errno = 0;
    unsigned long long v = strtoull(s, &end, 10);
    unsigned long long mul = 1;
    if (errno || end == s || s[0] == '-') goto bad;
    switch (*end) {
        case 0: break;
        case 'k': case 'K': mul = 1ull << 10; end++; break;
        case 'm': case 'M': mul = 1ull << 20; end++; break;
        case 'g': case 'G': mul = 1ull << 30; end++; break;
        case 't': case 'T': mul = 1ull << 40; end++; break;
        default: goto bad;
    }
    if (*end == 'i' || *end == 'I') end++;
    if (*end == 'b' || *end == 'B') end++;
    if (*end || v == 0 || v > (1ull << 50) / mul) goto bad;
    *out = v * mul;
    return 0;
bad:
    msg_error("invalid memory size '%s' (examples: 512M, 4G)", s);
    return -1;
}


static void print_cmd_help(int cmd, FILE *f) {
    switch (cmd) {
        case CMD_COMPRESS: print_compress_help(f); break;
        case CMD_DECOMPRESS: print_decompress_help(f); break;
        case CMD_TEST: print_test_help(f); break;
        case CMD_FQ_ENCODE: print_fastq_encode_help(f); break;
        case CMD_FQ_DECODE: print_fastq_decode_help(f); break;
        case CMD_FA_ENCODE: print_fasta_encode_help(f); break;
        case CMD_FA_DECODE: print_fasta_decode_help(f); break;
        default: print_info_help(f); break;
    }
}

static int lookup_cmd(const char *s) {
    if (!strcmp(s, "compress") || !strcmp(s, "c") || !strcmp(s, "-z") || !strcmp(s, "--compress")) return CMD_COMPRESS;
    if (!strcmp(s, "decompress") || !strcmp(s, "d") || !strcmp(s, "x") || !strcmp(s, "-d") || !strcmp(s, "--decompress")) return CMD_DECOMPRESS;
    if (!strcmp(s, "test") || !strcmp(s, "t")) return CMD_TEST;
    if (!strcmp(s, "info") || !strcmp(s, "i") || !strcmp(s, "list")) return CMD_INFO;
    if (!strcmp(s, "fastq-encode") || !strcmp(s, "fqe")) return CMD_FQ_ENCODE;
    if (!strcmp(s, "fastq-decode") || !strcmp(s, "fqd")) return CMD_FQ_DECODE;
    if (!strcmp(s, "fasta-encode") || !strcmp(s, "fae")) return CMD_FA_ENCODE;
    if (!strcmp(s, "fasta-decode") || !strcmp(s, "fad")) return CMD_FA_DECODE;
    return -1;
}

int main(int argc, char **argv) {
    crc32_init();
    fastq_init();
    fasta_text_init();
    fqb_init();
    codec_init();

    if (argc < 2) {
        print_main_help(stderr);
        return 2;
    }
    const char *c = argv[1];
    if (!strcmp(c, "-h") || !strcmp(c, "--help")) { print_main_help(stdout); return 0; }
    if (!strcmp(c, "-V") || !strcmp(c, "--version") || !strcmp(c, "version")) { print_version(); return 0; }
    if (!strcmp(c, "help")) {
        if (argc < 3) { print_main_help(stdout); return 0; }
        int hc = lookup_cmd(argv[2]);
        if (hc < 0) { msg_error("unknown command '%s'", argv[2]); return 2; }
        print_cmd_help(hc, stdout);
        return 0;
    }
    int cmd = lookup_cmd(c);
    if (cmd < 0) {
        msg_error("unknown command '%s' (run '%s --help')", c, g_prog);
        return 2;
    }

    long ncpu = sysconf(_SC_NPROCESSORS_ONLN);
    opts_t o = {.threads = ncpu < 1 ? 1 : (ncpu > MAX_THREADS ? MAX_THREADS : (int)ncpu),
                .block_size = GENZ_DEFAULT_BLOCK};

    static const struct option longopts[] = {
        {"input", required_argument, NULL, 'i'},
        {"output", required_argument, NULL, 'o'},
        {"threads", required_argument, NULL, 't'},
        {"block-size", required_argument, NULL, 'b'},
        {"force", no_argument, NULL, 'f'},
        {"verbose", no_argument, NULL, 'v'},
        {"quiet", no_argument, NULL, 'q'},
        {"help", no_argument, NULL, 'h'},
        {"verify", no_argument, NULL, 1000},
        {"memory", required_argument, NULL, 'm'},
        {"tags", required_argument, NULL, 1001},
        {"keep-case", no_argument, NULL, 1002},
        {"fasta", no_argument, NULL, 1003},
        {"fastq", no_argument, NULL, 1004},
        {"alphabet", required_argument, NULL, 1005},
        {"checksum", no_argument, NULL, 1006},
        {NULL, 0, NULL, 0},
    };
    optind = 2;
    opterr = 0;
    int ch;
    while ((ch = getopt_long(argc, argv, ":i:o:t:b:m:fvqh", longopts, NULL)) != -1) {
        switch (ch) {
            case 'i': o.input = optarg; break;
            case 'o': o.output = optarg; break;
            case 't': if (parse_threads(optarg, &o.threads)) return 2; break;
            case 'b':
                if (cmd != CMD_COMPRESS) { msg_error("--block-size only applies to 'compress'"); return 2; }
                if (parse_size(optarg, &o.block_size)) return 2;
                break;
            case 'm':
                if (cmd != CMD_FA_ENCODE && cmd != CMD_FA_DECODE) {
                    msg_error("--memory only applies to 'fasta-encode' and 'fasta-decode'");
                    return 2;
                }
                if (parse_memory(optarg, &o.memory)) return 2;
                break;
            case 1001:
                if (cmd != CMD_FQ_ENCODE && cmd != CMD_FQ_DECODE &&
                    cmd != CMD_FA_ENCODE && cmd != CMD_FA_DECODE) {
                    msg_error("--tags only applies to fastq-encode/decode and fasta-encode/decode");
                    return 2;
                }
                if (!strcmp(optarg, "-")) { msg_error("--tags needs a file name, not '-'"); return 2; }
                o.tags = optarg;
                break;
            case 1002:
                if (cmd != CMD_FQ_ENCODE && cmd != CMD_FA_ENCODE) {
                    msg_error("--keep-case only applies to 'fastq-encode' and 'fasta-encode'");
                    return 2;
                }
                o.keep_case = 1;
                break;
            case 1006:
                if (cmd != CMD_COMPRESS) {
                    msg_error("--checksum applies to 'compress' (decompress and test verify "
                              "checksums automatically when the archive has them)");
                    return 2;
                }
                o.checksum = 1;
                break;
            case 1005:
                if (cmd != CMD_COMPRESS && cmd != CMD_FQ_ENCODE && cmd != CMD_FA_ENCODE) {
                    msg_error("--alphabet applies to compress, fastq-encode and fasta-encode "
                              "(decoders read it from the file or need none)");
                    return 2;
                }
                if (!strcasecmp(optarg, "dna")) o.alpha = ALPHA_DNA;
                else if (!strcasecmp(optarg, "rna")) o.alpha = ALPHA_RNA;
                else { msg_error("invalid alphabet '%s' (expected dna or rna)", optarg); return 2; }
                break;
            case 1003:
            case 1004:
                if (cmd != CMD_COMPRESS) { msg_error("--fasta/--fastq only apply to 'compress'"); return 2; }
                o.format = ch == 1003 ? 1 : 2;
                break;
            case 'f': o.force = 1; break;
            case 'v': g_verbose = 1; break;
            case 'q': g_quiet = 1; break;
            case 'h': print_cmd_help(cmd, stdout); return 0;
            case 1000:
                if (cmd != CMD_FQ_ENCODE && cmd != CMD_FA_ENCODE) {
                    msg_error("--verify only applies to 'fastq-encode' and 'fasta-encode'");
                    return 2;
                }
                o.verify = 1;
                break;
            case ':': msg_error("option '%s' needs a value", argv[optind - 1]); return 2;
            default: msg_error("unknown option '%s' (run '%s help %s')", argv[optind - 1], g_prog, c); return 2;
        }
    }
    if (optind < argc) {
        if (o.input || optind + 1 < argc) {
            msg_error("only one input file may be given");
            return 2;
        }
        o.input = argv[optind];
    }
    if ((cmd == CMD_TEST || cmd == CMD_INFO) && o.output) {
        msg_error("'%s' does not write output; -o is not allowed", c);
        return 2;
    }
    char *out_path = NULL, *tags_path = NULL;
    if (resolve_output(cmd, o.input, o.output, &out_path)) return 1;
    if (out_path) { o.output = out_path; msg_info("output: %s", out_path); }
    if (resolve_tags(cmd, o.input, o.tags, &tags_path)) return 1;
    if (tags_path) { o.tags = tags_path; msg_info("tags file: %s", tags_path); }
    if (0) {
        msg_error("'%s' does not write output; -o is not allowed", c);
        return 2;
    }
    if (o.input && o.output && strcmp(o.input, "-") && strcmp(o.output, "-")) {
        struct stat a, b;
        if (stat(o.input, &a) == 0 && stat(o.output, &b) == 0 && a.st_dev == b.st_dev && a.st_ino == b.st_ino) {
            msg_error("input and output are the same file");
            return 2;
        }
    }
    install_signal_handlers();

    int rc;
    switch (cmd) {
        case CMD_COMPRESS: rc = cmd_compress(&o); break;
        case CMD_DECOMPRESS: rc = cmd_decompress(&o, 0); break;
        case CMD_TEST: rc = cmd_decompress(&o, 1); break;
        case CMD_FQ_ENCODE: rc = cmd_fastq(&o, 0); break;
        case CMD_FQ_DECODE: rc = cmd_fastq(&o, 1); break;
        case CMD_FA_ENCODE: rc = cmd_fasta_text(&o, 0); break;
        case CMD_FA_DECODE: rc = cmd_fasta_text(&o, 1); break;
        default: rc = cmd_info(&o); break;
    }
    free(out_path);
    free(tags_path);
    return rc;
}
