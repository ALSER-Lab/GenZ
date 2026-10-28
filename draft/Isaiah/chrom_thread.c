#include "chrom_thread.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <ctype.h>
#include <limits.h>


// Forward declarations for annotation and encoding logic
int normal_base(char c);
int is_ambiguous(char c);
unsigned char encode_4bases(const char *bases);
void encode_and_write(FILE *w, char *seq, int seq_len);

static char *build_filtered_and_write_annotations(FILE *w, const char *header, const char *seq, int seq_len, int *filtered_len) {
    if (!header) return NULL;
    fprintf(w, "%s\n", header);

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

    size_t cap = (seq_len > 0) ? (size_t)seq_len : 1;
    char *filtered = malloc(cap + 1);
    if (!filtered) return NULL;

    int out_count = 0;
    for (i = 0; i < seq_len; ++i) {
        if (normal_base(seq[i])) {
            if ((size_t)out_count + 1 >= cap) {
                cap *= 2;
                char *tmp = realloc(filtered, cap + 1);
                if (!tmp) {
                    free(filtered);
                    return NULL;
                }
                filtered = tmp;
            }
            filtered[out_count] = (char)toupper(seq[i]);
            out_count++;
        }
    }
    filtered[out_count] = '\0';
    *filtered_len = out_count;
    return filtered;
}

void *process_chromosome(void *arg) {
    struct ChromosomeTask *task = (struct ChromosomeTask *)arg;
    size_t output_size = 0;
    char *output_buf = NULL;
    FILE *memstream = tmpfile();
    if (!memstream) {
        pthread_exit(NULL);
    }

    int filtered_len = 0;
    char *filtered = build_filtered_and_write_annotations(memstream, task->header, task->sequence, task->seq_len, &filtered_len);
    if (!filtered) {
        fclose(memstream);
        free(output_buf);
        pthread_exit(NULL);
    }

    encode_and_write(memstream, filtered, filtered_len);

    if (fflush(memstream) != 0 || fseek(memstream, 0, SEEK_END) != 0) {
        fclose(memstream);
        free(filtered);
        pthread_exit(NULL);
    }

    long file_size = ftell(memstream);
    if (file_size < 0 || fseek(memstream, 0, SEEK_SET) != 0) {
        fclose(memstream);
        free(filtered);
        pthread_exit(NULL);
    }

    output_size = (size_t)file_size;
    output_buf = malloc(output_size + 1);
    if (!output_buf ||
        (output_size > 0 && fread(output_buf, 1, output_size, memstream) != output_size)) {
        free(output_buf);
        fclose(memstream);
        free(filtered);
        pthread_exit(NULL);
    }
    output_buf[output_size] = '\0';
    fclose(memstream);

    free(filtered);
    task->output = output_buf;
    task->output_len = output_size > (size_t)INT_MAX ? INT_MAX : (int)output_size;
    pthread_exit(NULL);
}
