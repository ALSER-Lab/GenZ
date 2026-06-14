
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <pthread.h>
#include "chrom_thread.h"

#define LINE_BUF 1024
// Initial sequence buffer size, will grow as needed
#define SEQ_BUF_INIT 1000000
#define THREAD_BATCH 25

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
    char *output = argc > 2 ? argv[2] : "GCF_000001405.40_GRCh38.p14_genomic_MT.fna";
    FILE *fin = fopen(input, "r");
    FILE *fout = fopen(output, "wb");
    if (!fin || !fout) { fprintf(stderr, "File open error\n"); return 1; }

    // Prepare for batching chromosomes
    // We will read up to 25 chromosomes at a time, process them in parallel, and write outputs in order
    struct ChromosomeTask chroms[THREAD_BATCH];
    pthread_t threads[THREAD_BATCH];
    int chrom_count = 0;
    char line[LINE_BUF];
    char *header = NULL;
    size_t seq_cap = 0;
    char *seq = NULL;
    int seq_len = 0;

    while (fgets(line, LINE_BUF, fin)) {
        if (line[0] == '>') {
            // If we have a chromosome in progress, store it
            if (header) {
                chroms[chrom_count].header = header;
                chroms[chrom_count].sequence = seq;
                chroms[chrom_count].seq_len = seq_len;
                chroms[chrom_count].output = NULL;
                chroms[chrom_count].output_len = 0;
                chrom_count++;
                // If batch full, process
                if (chrom_count == THREAD_BATCH) {
                    for (int i = 0; i < chrom_count; ++i)
                        pthread_create(&threads[i], NULL, process_chromosome, &chroms[i]);
                    for (int i = 0; i < chrom_count; ++i)
                        pthread_join(threads[i], NULL);
                    // Write outputs in order
                    for (int i = 0; i < chrom_count; ++i) {
                        fwrite(chroms[i].output, 1, chroms[i].output_len, fout);
                        free(chroms[i].header);
                        free(chroms[i].sequence);
                        free(chroms[i].output);
                    }
                    chrom_count = 0;
                }
            }
            // Start new chromosome
            header = strdup(strtok(line, "\n"));
            if (!header) { fprintf(stderr, "Memory allocation error\n"); return 1; }
            seq_cap = SEQ_BUF_INIT;
            seq = malloc(seq_cap);
            if (!seq) { free(header); fprintf(stderr, "Memory allocation error\n"); return 1; }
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
    // Handle last chromosome in file
    if (header) {
        chroms[chrom_count].header = header;
        chroms[chrom_count].sequence = seq;
        chroms[chrom_count].seq_len = seq_len;
        chroms[chrom_count].output = NULL;
        chroms[chrom_count].output_len = 0;
        chrom_count++;
    }
    // Process any remaining chromosomes (less than 10)
    if (chrom_count > 0) {
        for (int i = 0; i < chrom_count; ++i)
            pthread_create(&threads[i], NULL, process_chromosome, &chroms[i]);
        for (int i = 0; i < chrom_count; ++i)
            pthread_join(threads[i], NULL);
        for (int i = 0; i < chrom_count; ++i) {
            fwrite(chroms[i].output, 1, chroms[i].output_len, fout);
            free(chroms[i].header);
            free(chroms[i].sequence);
            free(chroms[i].output);
        }
    }
    fclose(fin);
    fclose(fout);
    return 0;
}
