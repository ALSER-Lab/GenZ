
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

#define LINE_BUF 1024
#define ANN_BUF 128
#define SEQ_BUF_INIT 1000000

// Reverse hashtable for 2-bit decoding
void create_reverse_hashtable(char table[256][5]) {
    const char bases[4] = {'A', 'C', 'G', 'T'};
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            for (int c = 0; c < 4; ++c) {
                for (int d = 0; d < 4; ++d) {
                    unsigned char val = (a << 6) | (b << 4) | (c << 2) | d;
                    table[val][0] = bases[a];
                    table[val][1] = bases[b];
                    table[val][2] = bases[c];
                    table[val][3] = bases[d];
                    table[val][4] = '\0';
                }
            }
        }
    }
}

// Decompress binary to cleaned FASTA (header, annotation, sequence)
void decompress_fasta(const char *infile, const char *outfile, char table[256][5]) {
    FILE *fin = fopen(infile, "rb");
    FILE *fout = fopen(outfile, "w");
    if (!fin || !fout) { fprintf(stderr, "File open error\n"); exit(1); }
    char line[LINE_BUF];
    while (fgets(line, LINE_BUF, fin)) {
        // fprintf(stderr, "[DEBUG] Read line: %s", line);
        if (line[0] == '>') {
            fputs(line, fout);
            // Write annotation lines
            long pos = ftell(fin);
            char padlen_line[LINE_BUF] = {0};
            int padlen_found = 0;
            while (fgets(line, LINE_BUF, fin)) {
                // fprintf(stderr, "[DEBUG] Annotation/seq line: %s", line);
                if (line[0] == '#') {
                    fputs(line, fout);
                    pos = ftell(fin);
                } else {
                    // This is the PAD/LEN line, do not read again
                    strncpy(padlen_line, line, LINE_BUF-1);
                    padlen_line[LINE_BUF-1] = '\0';
                    padlen_found = 1;
                    break;
                }
            }
            if (!padlen_found) {
                /* fprintf(stderr, "[DEBUG] No PAD/LEN line found after header.\n"); */
                break;
            }
            // Trim trailing whitespace from PAD/LEN line
            size_t padlen_len = strlen(padlen_line);
            while (padlen_len > 0 && (padlen_line[padlen_len-1] == '\n' || padlen_line[padlen_len-1] == '\r' || padlen_line[padlen_len-1] == ' ' || padlen_line[padlen_len-1] == '\t')) {
                padlen_line[--padlen_len] = '\0';
            }
            /* fprintf(stderr, "[DEBUG] PAD/LEN line: %s\n", padlen_line); */
            /* fprintf(stderr, "[DEBUG] PAD/LEN ASCII:");
            for (size_t ai = 0; ai < padlen_len; ++ai) fprintf(stderr, " %d", (unsigned char)padlen_line[ai]);
            fprintf(stderr, "\n"); */
            if (strncmp(padlen_line, "PAD=", 4) != 0) {
                /* fprintf(stderr, "[DEBUG] PAD/LEN line does not start with PAD=\n"); */
                break;
            }
            int pad = 0, seq_len = 0;
            sscanf(padlen_line, "PAD=%d LEN=%d", &pad, &seq_len);
            /* fprintf(stderr, "[DEBUG] Parsed pad=%d, seq_len=%d\n", pad, seq_len); */
            int num_bytes = (seq_len + 3) / 4;
            unsigned char *seq_bytes = malloc(num_bytes);
            if (!seq_bytes) { fprintf(stderr, "Memory error\n"); exit(1); }
            int nread = fread(seq_bytes, 1, num_bytes, fin);
            /* fprintf(stderr, "[DEBUG] Read %d bytes for sequence block.\n", nread); */
            if (nread < num_bytes) { free(seq_bytes); break; }
            // Remove trailing newline if present
            int c = fgetc(fin);
            if (c != '\n' && c != '\r' && c != EOF) ungetc(c, fin);
            // Decode
            char *seq = malloc(seq_len + 5);
            if (!seq) { fprintf(stderr, "Memory error\n"); exit(1); }
            int idx = 0;
            for (int i = 0; i < num_bytes; ++i) {
                char *quad = table[seq_bytes[i]];
                for (int j = 0; j < 4 && idx < seq_len; ++j) {
                    seq[idx++] = quad[j];
                }
            }
            seq[seq_len] = '\0';
            /* fprintf(stderr, "[DEBUG] Decoded sequence length: %d\n", seq_len);
            if (seq_len > 0) {
                fprintf(stderr, "[DEBUG] First 80 bases: %.80s\n", seq);
            } */
            // Write sequence in 80-char lines
            for (int i = 0; i < seq_len; i += 80) {
                int n = (seq_len - i < 80) ? seq_len - i : 80;
                fwrite(seq + i, 1, n, fout);
                fputc('\n', fout);
            }
            free(seq_bytes);
            free(seq);
        }
    }
    fclose(fin);
    fclose(fout);
}

// Insert ambiguous blocks (N, etc.) into cleaned sequence
void process_fasta_decompress_N(const char *infile, const char *outfile) {
    FILE *fin = fopen(infile, "r");
    FILE *fout = fopen(outfile, "w");
    if (!fin || !fout) { fprintf(stderr, "File open error\n"); exit(1); }
    char line[LINE_BUF];
    char *header = NULL;
    char **annotations = malloc(ANN_BUF * sizeof(char*));
    int ann_count = 0, ann_cap = ANN_BUF;
    size_t seq_cap = SEQ_BUF_INIT;
    char *seq = malloc(seq_cap);
    int seq_len = 0;
    while (fgets(line, LINE_BUF, fin)) {
        if (line[0] == '>') {
            if (header) {
                // Reconstruct sequence with ambiguous blocks
                int n_ann = ann_count;
                int *starts = malloc(n_ann * sizeof(int));
                int *lengths = malloc(n_ann * sizeof(int));
                char *chars = malloc(n_ann);
                for (int i = 0; i < n_ann; ++i) {
                    char c;
                    int st, ln;
                    sscanf(annotations[i], "#%c,%d,%d", &c, &st, &ln);
                    chars[i] = c;
                    starts[i] = st;
                    lengths[i] = ln;
                }
                // Sort annotations by start
                for (int i = 0; i < n_ann-1; ++i) {
                    for (int j = i+1; j < n_ann; ++j) {
                        if (starts[j] < starts[i]) {
                            int t = starts[i]; starts[i] = starts[j]; starts[j] = t;
                            t = lengths[i]; lengths[i] = lengths[j]; lengths[j] = t;
                            char tc = chars[i]; chars[i] = chars[j]; chars[j] = tc;
                        }
                    }
                }
                int orig_len = seq_len;
                for (int i = 0; i < n_ann; ++i) orig_len += lengths[i];
                char *recon = malloc(orig_len + 5);
                if (!recon) { fprintf(stderr, "Memory error\n"); exit(1); }
                int pos = 0, seq_idx = 0, ann_idx = 0;
                while (pos < orig_len) {
                    if (ann_idx < n_ann && pos == starts[ann_idx]) {
                        for (int k = 0; k < lengths[ann_idx]; ++k) recon[pos++] = chars[ann_idx];
                        ann_idx++;
                    } else {
                        if (seq_idx < seq_len)
                            recon[pos++] = seq[seq_idx++];
                        else
                            break;
                    }
                }
                // Write header
                fprintf(fout, "%s\n", header);
                // Write sequence in 80-char lines
                for (int i = 0; i < orig_len; i += 80) {
                    int n = (orig_len - i < 80) ? orig_len - i : 80;
                    fwrite(recon + i, 1, n, fout);
                    fputc('\n', fout);
                }
                free(recon);
                free(starts); free(lengths); free(chars);
                for (int i = 0; i < ann_count; ++i) free(annotations[i]);
                ann_count = 0;
                seq_len = 0;
            }
            if (header) free(header);
            header = strdup(strtok(line, "\n"));
        } else if (line[0] == '#') {
            if (ann_count >= ann_cap) {
                ann_cap *= 2;
                annotations = realloc(annotations, ann_cap * sizeof(char*));
                if (!annotations) { fprintf(stderr, "Memory error\n"); exit(1); }
            }
            annotations[ann_count++] = strdup(line);
        } else if (line[0] != '\n' && line[0] != '\r') {
            int llen = strlen(line);
            for (int i = 0; i < llen; ++i) {
                if (line[i] != '\n' && line[i] != '\r') {
                    if (seq_len + 1 >= seq_cap) {
                        seq_cap *= 2;
                        char *tmp = realloc(seq, seq_cap);
                        if (!tmp) { free(seq); fprintf(stderr, "Memory error\n"); exit(1); }
                        seq = tmp;
                    }
                    seq[seq_len++] = line[i];
                }
            }
        }
    }
    // Final block
    if (header) {
        int n_ann = ann_count;
        int *starts = malloc(n_ann * sizeof(int));
        int *lengths = malloc(n_ann * sizeof(int));
        char *chars = malloc(n_ann);
        for (int i = 0; i < n_ann; ++i) {
            char c;
            int st, ln;
            sscanf(annotations[i], "#%c,%d,%d", &c, &st, &ln);
            chars[i] = c;
            starts[i] = st;
            lengths[i] = ln;
        }
        for (int i = 0; i < n_ann-1; ++i) {
            for (int j = i+1; j < n_ann; ++j) {
                if (starts[j] < starts[i]) {
                    int t = starts[i]; starts[i] = starts[j]; starts[j] = t;
                    t = lengths[i]; lengths[i] = lengths[j]; lengths[j] = t;
                    char tc = chars[i]; chars[i] = chars[j]; chars[j] = tc;
                }
            }
        }
        int orig_len = seq_len;
        for (int i = 0; i < n_ann; ++i) orig_len += lengths[i];
        char *recon = malloc(orig_len + 5);
        if (!recon) { fprintf(stderr, "Memory error\n"); exit(1); }
        int pos = 0, seq_idx = 0, ann_idx = 0;
        while (pos < orig_len) {
            if (ann_idx < n_ann && pos == starts[ann_idx]) {
                for (int k = 0; k < lengths[ann_idx]; ++k) recon[pos++] = chars[ann_idx];
                ann_idx++;
            } else {
                if (seq_idx < seq_len)
                    recon[pos++] = seq[seq_idx++];
                else
                    break;
            }
        }
        fprintf(fout, "%s\n", header);
        for (int i = 0; i < orig_len; i += 80) {
            int n = (orig_len - i < 80) ? orig_len - i : 80;
            fwrite(recon + i, 1, n, fout);
            fputc('\n', fout);
        }
        free(recon);
        free(starts); free(lengths); free(chars);
        for (int i = 0; i < ann_count; ++i) free(annotations[i]);
    }
    free(seq);
    free(annotations);
    if (header) free(header);
    fclose(fin);
    fclose(fout);
}

int main(int argc, char *argv[]) {
    const char *input = argc > 1 ? argv[1] : "GCF_000001405.40_GRCh38.p14_genomic_FileNM.fna";
//    const char *input = argc > 1 ? argv[1] : "test_FileNM.fna";
    const char *tempfile = argc > 2 ? argv[2] : "Regen_Genome_File1.fna";
    const char *output = argc > 3 ? argv[3] : "Regen_Genome.fna";
    char table[256][5];
    create_reverse_hashtable(table);
    decompress_fasta(input, tempfile, table);
    printf("Wrote %s\n", tempfile);
    process_fasta_decompress_N(tempfile, output);
    printf("Wrote %s\n", output);
    return 0;
}
