
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <limits.h>
#include <pthread.h>
#include "chrom_thread.h"
#include "output_util.h"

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

static void print_usage(const char *program_name) {
    fprintf(stderr, "FASTA Genome Compressor (Multithreaded)\n\n");

    fprintf(stderr, "Usage:\n");
    fprintf(stderr, "  %s -i <input.fna> -t <thread_count> [-o <output_file>]\n", program_name);
    fprintf(stderr, "  %s -h\n", program_name);
    fprintf(stderr, "  %s --help\n\n", program_name);

    fprintf(stderr, "Required options:\n");
    fprintf(stderr, "  -i <input.fna>    Path to the input FASTA genome file.\n");
    fprintf(stderr, "  -t <thread_count> Number of threads to use; must be greater than 0.\n\n");

    fprintf(stderr, "Optional options:\n");
    fprintf(stderr, "  -o <file>         Write the compressed result to the specified file.\n");
    fprintf(stderr, "                    Existing files are not overwritten; a name such as\n");
    fprintf(stderr, "                    out_1.ext is used instead if needed.\n");
    fprintf(stderr, "  -o -              Write the result to standard output.\n");
    fprintf(stderr, "  -h, --help        Display this help message and exit.\n\n");

    fprintf(stderr, "Examples:\n");
    fprintf(stderr, "  %s -i genome.fna -t 4 -o genome.mt\n", program_name);
    fprintf(stderr, "  %s -i genome.fna -t 4 > genome.mt\n\n", program_name);

    fprintf(stderr, "If -o is omitted, the compressed result is written to standard output.\n");
    fprintf(stderr, "You can redirect standard output to save the result to a file.\n");
}


int main(int argc, char *argv[]) {
    char *input = NULL;
    char *output = NULL;
    int thread_batch = 0;

    for (int i = 1; i < argc; ++i) {

        if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
         print_usage(argv[0]);
         return 0;
        }

        if (strcmp(argv[i], "-i") == 0) {
            if (i + 1 >= argc) {
                fprintf(stderr, "Missing value for -i\n");
                print_usage(argv[0]);
                return 1;
            }
            input = argv[++i];
            continue;
        }

        if (strcmp(argv[i], "-o") == 0) {
            if (i + 1 >= argc) {
                fprintf(stderr, "Missing value for -o\n");
                print_usage(argv[0]);
                return 1;
            }
            output = argv[++i];
            continue;
        }

        if (strcmp(argv[i], "-t") == 0) {
            char *endptr = NULL;
            long parsed_threads;
            if (i + 1 >= argc) {
                fprintf(stderr, "Missing value for -t\n");
                print_usage(argv[0]);
                return 1;
            }
            parsed_threads = strtol(argv[++i], &endptr, 10);
            if (argv[i][0] == '\0' || (endptr && *endptr != '\0') || parsed_threads <= 0 || parsed_threads > INT_MAX) {
                fprintf(stderr, "Invalid thread count: %s\n", argv[i]);
                return 1;
            }
            thread_batch = (int)parsed_threads;
            continue;
        }

        fprintf(stderr, "Unknown option: %s\n", argv[i]);
        print_usage(argv[0]);
        return 1;
    }

    if (!input || thread_batch <= 0) {
        print_usage(argv[0]);
        return 1;
    }

    FILE *fin = fopen(input, "r");
    FILE *fout = stdout;
    if (!fin) { fprintf(stderr, "File open error\n"); return 1; }

    // Prepare for batching chromosomes
    // We will read up to the requested number of chromosomes at a time, process them in parallel, and write outputs in order
    struct ChromosomeTask *chroms = malloc((size_t)thread_batch * sizeof(struct ChromosomeTask));
    pthread_t *threads = malloc((size_t)thread_batch * sizeof(pthread_t));
    if (!chroms || !threads) {
        fprintf(stderr, "Memory allocation error\n");
        free(chroms);
        free(threads);
        fclose(fin);
        return 1;
    }
    if (output) {
        char chosen_output[4096];
        fout = open_unique_output(output, chosen_output, sizeof(chosen_output));
        if (!fout) {
            fprintf(stderr, "Could not open output file for writing: %s\n", output);
            free(chroms);
            free(threads);
            fclose(fin);
            return 1;
        }
        if (strcmp(chosen_output, output) != 0) {
            fprintf(stderr, "Note: %s already exists, writing to %s instead\n", output, chosen_output);
        }
    }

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
                if (chrom_count == thread_batch) {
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
            if (!header) {
                fprintf(stderr, "Memory allocation error\n");
                free(chroms);
                free(threads);
                fclose(fin);
                return 1;
            }
            seq_cap = SEQ_BUF_INIT;
            seq = malloc(seq_cap);
            if (!seq) {
                free(header);
                fprintf(stderr, "Memory allocation error\n");
                free(chroms);
                free(threads);
                fclose(fin);
                return 1;
            }
            seq_len = 0;
        } else {
            int llen = strlen(line);
            for (int i = 0; i < llen; ++i) {
                if (line[i] != '\n' && line[i] != '\r') {
                    if (seq_len + 1 >= seq_cap) {
                        seq_cap *= 2;
                        char *tmp = realloc(seq, seq_cap);
                        if (!tmp) {
                            free(seq);
                            fprintf(stderr, "Memory allocation error\n");
                            free(chroms);
                            free(threads);
                            fclose(fin);
                            return 1;
                        }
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
    free(chroms);
    free(threads);
    fflush(fout);
    if (fout != stdout) fclose(fout);
    return 0;
}
