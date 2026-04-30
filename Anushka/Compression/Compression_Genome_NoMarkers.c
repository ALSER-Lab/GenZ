#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

#define LINE_BUF 1024
// Initial sequence buffer size, will grow as needed
#define SEQ_BUF_INIT 1000000

// Check if base is unambiguous
int normal_base(char c) {
    return c == 'A' || c == 'C' || c == 'G' || c == 'T' ||
           c == 'a' || c == 'c' || c == 'g' || c == 't';
}

// Check if base is ambiguous
int is_ambiguous(char c) {
    char amb[] = "NMKRYSWBDHVnmkryswbdhv";
    return strchr(amb, c) != NULL;
}

// Hashtable for 2-bit encoding
unsigned char encode_4bases(const char *bases) {
    unsigned char val = 0;
    for (int i = 0; i < 4; ++i) {
        char b = toupper(bases[i]);
        unsigned char bits = 0;
        switch (b) {
            case 'A': bits = 0; break;
            case 'C': bits = 1; break;
            case 'G': bits = 2; break;
            case 'T': bits = 3; break;
            default: bits = 0; break;
        }
        val |= (bits << (6 - 2*i));
    }
    return val;
}

void flush_block(FILE *w, const char *header, char *seq, int seq_len) {
    if (!header) return;
    // Write header
    fprintf(w, "%s\n", header);
    // Find ambiguous blocks and write annotations
    int i = 0;
    while (i < seq_len) {
        if (is_ambiguous(seq[i])) {
            char amb = toupper(seq[i]);
            int start = i;
            while (i < seq_len && toupper(seq[i]) == amb) ++i;
            int length = i - start;
            fprintf(w, "#%c,%d,%d\n", amb, start, length);
        } else {
            ++i;
        }
    }
    // Write filtered sequence (ACTG only)
    int out_count = 0;
    for (i = 0; i < seq_len; ++i) {
        if (normal_base(seq[i])) {
            fputc(toupper(seq[i]), w);
            out_count++;
            if (out_count % 80 == 0) fputc('\n', w);
        }
    }
    if (out_count % 80 != 0) fputc('\n', w);
}

void encode_and_write(FILE *w, char *seq, int seq_len) {
    // Remove whitespace
    char *filtered = malloc(seq_len+1);
    int fidx = 0;
    for (int i = 0; i < seq_len; ++i) {
        if (!isspace(seq[i])) filtered[fidx++] = toupper(seq[i]);
    }
    filtered[fidx] = '\0';
    int pad = (4 - (fidx % 4)) % 4;
    int out_len = fidx + pad;
    // Write PAD and LEN
    fprintf(w, "PAD=%d LEN=%d\n", pad, fidx);
    // Pad with T
    for (int i = fidx; i < out_len; ++i) filtered[i] = 'T';
    // Write encoded bytes
    for (int i = 0; i < out_len; i += 4) {
        unsigned char byte = encode_4bases(&filtered[i]);
        fwrite(&byte, 1, 1, w);
    }
    fputc('\n', w);
    free(filtered);
}


int main(int argc, char *argv[]) {
    char *input = argc > 1 ? argv[1] : "GCF_000001405.40_GRCh38.p14_genomic.fna";
    char *tempfile = argc > 2 ? argv[2] : "GCF_000001405.40_GRCh38.p14_genomic_File1.fna";
    char *output = argc > 3 ? argv[3] : "GCF_000001405.40_GRCh38.p14_genomic_FileNM.fna";

    // Step 1: Extract ambiguous blocks and write cleaned sequence
    FILE *fin = fopen(input, "r");
    FILE *ftmp = fopen(tempfile, "w");
    if (!fin || !ftmp) { fprintf(stderr, "File open error\n"); return 1; }
    char line[LINE_BUF];
    char *header = NULL;
    size_t seq_cap = SEQ_BUF_INIT;
    char *seq = malloc(seq_cap);
    if (!seq) { fprintf(stderr, "Memory allocation error\n"); return 1; }
    int seq_len = 0;
    while (fgets(line, LINE_BUF, fin)) {
        if (line[0] == '>') {
            if (header) {
                flush_block(ftmp, header, seq, seq_len);
                free(header);
            }
            header = strdup(strtok(line, "\n"));
            seq_len = 0;
        } else {
            int llen = strlen(line);
            for (int i = 0; i < llen; ++i) {
                if (line[i] != '\n' && line[i] != '\r') {
                    if (seq_len + 1 >= seq_cap) {
                        seq_cap *= 2;
                        char *tmp = realloc(seq, seq_cap);
                        if (!tmp) { free(seq); fprintf(stderr, "Memory allocation error\n"); return 1; }
                        seq = tmp;
                    }
                    seq[seq_len++] = line[i];
                }
            }
        }
    }
    if (header) {
        flush_block(ftmp, header, seq, seq_len);
        free(header);
    }
    free(seq);
    fclose(fin);
    fclose(ftmp);

    // Step 2: Encode cleaned sequence
    fin = fopen(tempfile, "r");
    FILE *fout = fopen(output, "wb");
    if (!fin || !fout) { fprintf(stderr, "File open error\n"); return 1; }
    header = NULL;
    seq_cap = SEQ_BUF_INIT;
    seq = malloc(seq_cap);
    if (!seq) { fprintf(stderr, "Memory allocation error\n"); return 1; }
    seq_len = 0;
    while (fgets(line, LINE_BUF, fin)) {
        if (line[0] == '>' || line[0] == '#') {
            if (seq_len > 0) {
                encode_and_write(fout, seq, seq_len);
                seq_len = 0;
            }
            fputs(line, fout);
        } else if (line[0] == '\n' || line[0] == '\r' || line[0] == '\0') {
            continue;
        } else {
            int llen = strlen(line);
            for (int i = 0; i < llen; ++i) {
                if (line[i] != '\n' && line[i] != '\r') {
                    if (seq_len + 1 >= seq_cap) {
                        seq_cap *= 2;
                        char *tmp = realloc(seq, seq_cap);
                        if (!tmp) { free(seq); fprintf(stderr, "Memory allocation error\n"); return 1; }
                        seq = tmp;
                    }
                    seq[seq_len++] = line[i];
                }
            }
        }
    }
    if (seq_len > 0) {
        encode_and_write(fout, seq, seq_len);
    }
    free(seq);
    fclose(fin);
    fclose(fout);
    return 0;
}
