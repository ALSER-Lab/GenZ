#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <pthread.h>
#include <limits.h>

#define LINE_BUF 1024
#define ANN_BUF_INIT 32
#define OUT_BUF_SIZE (64 * 1024)

struct DecompressTask {
    char *header;
    char **annotations;
    int ann_count;
    int ann_cap;
    unsigned char *seq_bytes;
    int num_bytes;
    int seq_len;
    FILE *output_tmp;
    int error;
};

struct BoundedWriter {
    FILE *fp;
    unsigned char buf[OUT_BUF_SIZE];
    size_t used;
    int error;
};

static int read_line_binary_safe(FILE *fin, char *line, size_t line_cap) {
    if (!fin || !line || line_cap < 2) return -1;
    size_t len = 0;
    int c;
    while ((c = fgetc(fin)) != EOF && (unsigned char)c != '\n' && (unsigned char)c != '\r') {
        if (len + 1 < line_cap) line[len++] = (char)c;
    }
    line[len] = '\0';
    if (c == '\r') {
        int c2 = fgetc(fin);
        if (c2 != '\n' && c2 != EOF) ungetc(c2, fin);
    }
    return (c == EOF && len == 0) ? 0 : 1;
}

static void create_reverse_hashtable(char table[256][5]) {
    const char bases[4] = {'A', 'C', 'G', 'T'};
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            for (int c = 0; c < 4; ++c) {
                for (int d = 0; d < 4; ++d) {
                    unsigned char val = (unsigned char)((a << 6) | (b << 4) | (c << 2) | d);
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

static int parse_annotation(const char *line, char *base, int *start, int *length) {
    return sscanf(line, "#%c,%d,%d", base, start, length) == 3;
}

static void free_task(struct DecompressTask *task) {
    if (!task) return;
    free(task->header);
    for (int i = 0; i < task->ann_count; ++i) free(task->annotations[i]);
    free(task->annotations);
    free(task->seq_bytes);
    if (task->output_tmp) fclose(task->output_tmp);
    memset(task, 0, sizeof(*task));
}

static int add_annotation(struct DecompressTask *task, const char *line) {
    if (task->ann_count >= task->ann_cap) {
        int new_cap = (task->ann_cap == 0) ? ANN_BUF_INIT : task->ann_cap * 2;
        char **tmp = realloc(task->annotations, (size_t)new_cap * sizeof(char *));
        if (!tmp) return 0;
        task->annotations = tmp;
        task->ann_cap = new_cap;
    }
    task->annotations[task->ann_count] = strdup(line);
    if (!task->annotations[task->ann_count]) return 0;
    task->ann_count++;
    return 1;
}

static void print_usage(const char *program_name) {
    fprintf(stderr, "Usage: %s -i <input.mt> -t <thread_count>\n", program_name);
    fprintf(stderr, "       %s -h\n", program_name);
}

static int parse_chromosome_block(FILE *fin, const char *first_header, struct DecompressTask *task) {
    memset(task, 0, sizeof(*task));
    task->header = strdup(first_header);
    if (!task->header) return 0;

    char line[LINE_BUF];
    while (read_line_binary_safe(fin, line, sizeof(line)) > 0) {
        if (line[0] == '#') {
            if (!add_annotation(task, line)) return 0;
        } else if (strncmp(line, "PAD=", 4) == 0) {
            int pad = 0, seq_len = 0;
            if (sscanf(line, "PAD=%d LEN=%d", &pad, &seq_len) != 2) return 0;
            if (pad < 0 || pad > 3 || seq_len < 0) return 0;

            int num_bytes = (seq_len + 3) / 4;
            task->seq_bytes = malloc((size_t)num_bytes);
            if (num_bytes > 0 && !task->seq_bytes) return 0;

            int nread = (int)fread(task->seq_bytes, 1, (size_t)num_bytes, fin);
            if (nread != num_bytes) {
                fprintf(stderr, "Short read: expected %d, got %d\n", num_bytes, nread);
                return 0;
            }

            int c = fgetc(fin);
            if (c == '\r') {
                int c2 = fgetc(fin);
                if (c2 != '\n' && c2 != EOF) ungetc(c2, fin);
            } else if (c != '\n' && c != EOF) {
                ungetc(c, fin);
            }

            task->num_bytes = num_bytes;
            task->seq_len = seq_len;
            return 1;
        }
    }
    return 0;
}

static int bw_flush(struct BoundedWriter *w) {
    if (w->error) return 0;
    if (w->used && fwrite(w->buf, 1, w->used, w->fp) != w->used) {
        w->error = 1;
        return 0;
    }
    w->used = 0;
    return 1;
}

static int bw_putc(struct BoundedWriter *w, unsigned char c) {
    if (w->used == sizeof(w->buf) && !bw_flush(w)) return 0;
    w->buf[w->used++] = c;
    return 1;
}

static void *process_chromosome_decompress(void *arg) {
    struct DecompressTask *task = (struct DecompressTask *)arg;
    task->error = 0;

    char table[256][5];
    create_reverse_hashtable(table);

    int n_ann = task->ann_count;
    int *starts = NULL;
    int *lengths = NULL;
    char *ann_chars = NULL;
    int orig_len = task->seq_len;

    if (n_ann > 0) {
        starts = malloc((size_t)n_ann * sizeof(int));
        lengths = malloc((size_t)n_ann * sizeof(int));
        ann_chars = malloc((size_t)n_ann);
        if (!starts || !lengths || !ann_chars) {
            free(starts); free(lengths); free(ann_chars);
            task->error = 1;
            return NULL;
        }

        for (int i = 0; i < n_ann; ++i) {
            char base = 'N';
            int start = 0, length = 0;
            if (!parse_annotation(task->annotations[i], &base, &start, &length) || start < 0 || length < 0 || length > INT_MAX - orig_len) {
                free(starts); free(lengths); free(ann_chars);
                task->error = 1;
                return NULL;
            }
            ann_chars[i] = base;
            starts[i] = start;
            lengths[i] = length;
            orig_len += length;
        }

        /* Keep the original version's sorting behavior to isolate D4+D5+D6. */
        for (int i = 0; i < n_ann - 1; ++i) {
            for (int j = i + 1; j < n_ann; ++j) {
                if (starts[j] < starts[i]) {
                    int ts = starts[i], tl = lengths[i];
                    char tc = ann_chars[i];
                    starts[i] = starts[j]; lengths[i] = lengths[j]; ann_chars[i] = ann_chars[j];
                    starts[j] = ts; lengths[j] = tl; ann_chars[j] = tc;
                }
            }
        }
    }

    /* D6: no open_memstream/full output heap buffer. Use an OS temporary stream. */
    FILE *tmp = tmpfile();
    if (!tmp) {
        free(starts); free(lengths); free(ann_chars);
        task->error = 1;
        return NULL;
    }
    task->output_tmp = tmp;

    if (fprintf(tmp, "%s\n", task->header) < 0) {
        free(starts); free(lengths); free(ann_chars);
        task->error = 1;
        return NULL;
    }

    struct BoundedWriter out = {.fp = tmp, .used = 0, .error = 0};

    /* D4+D5: decode directly from packed bytes and reconstruct incrementally.
       No full clean_seq and no full recon allocation. */
    int pos = 0;
    int seq_idx = 0;
    int ann_idx = 0;
    int col = 0;

    while (pos < orig_len) {
        if (ann_idx < n_ann && pos == starts[ann_idx]) {
            char base = ann_chars[ann_idx];
            int length = lengths[ann_idx];
            for (int k = 0; k < length; ++k) {
                if (!bw_putc(&out, (unsigned char)base)) break;
                pos++;
                if (++col == 80) {
                    if (!bw_putc(&out, '\n')) break;
                    col = 0;
                }
            }
            if (out.error) break;
            ann_idx++;
        } else if (seq_idx < task->seq_len) {
            unsigned char byte = task->seq_bytes[seq_idx >> 2];
            char base = table[byte][seq_idx & 3];
            if (!bw_putc(&out, (unsigned char)base)) break;
            seq_idx++;
            pos++;
            if (++col == 80) {
                if (!bw_putc(&out, '\n')) break;
                col = 0;
            }
        } else {
            task->error = 1;
            break;
        }
    }

    if (!task->error && (pos != orig_len || seq_idx != task->seq_len || ann_idx != n_ann)) task->error = 1;
    if (!task->error && col != 0 && !bw_putc(&out, '\n')) task->error = 1;
    if (!task->error && !bw_flush(&out)) task->error = 1;
    if (!task->error && fflush(tmp) != 0) task->error = 1;
    if (!task->error) rewind(tmp);

    free(starts); free(lengths); free(ann_chars);
    return NULL;
}

static int copy_tmp_output(FILE *tmp, FILE *fout) {
    unsigned char buf[64 * 1024];
    rewind(tmp);
    for (;;) {
        size_t n = fread(buf, 1, sizeof(buf), tmp);
        if (n > 0 && fwrite(buf, 1, n, fout) != n) return 0;
        if (n < sizeof(buf)) {
            if (ferror(tmp)) return 0;
            break;
        }
    }
    return 1;
}

int main(int argc, char *argv[]) {
    const char *input = NULL;
    int thread_batch = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "-h") == 0) {
            print_usage(argv[0]);
            return 0;
        }
        if (strcmp(argv[i], "-i") == 0) {
            if (i + 1 >= argc) { fprintf(stderr, "Missing value for -i\n"); print_usage(argv[0]); return 1; }
            input = argv[++i];
            continue;
        }
        if (strcmp(argv[i], "-t") == 0) {
            char *endptr = NULL;
            if (i + 1 >= argc) { fprintf(stderr, "Missing value for -t\n"); print_usage(argv[0]); return 1; }
            long parsed_threads = strtol(argv[++i], &endptr, 10);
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

    if (!input || thread_batch <= 0) { print_usage(argv[0]); return 1; }

    FILE *fin = fopen(input, "rb");
    FILE *fout = stdout;
    if (!fin) { fprintf(stderr, "File open error\n"); return 1; }

    struct DecompressTask *tasks = calloc((size_t)thread_batch, sizeof(*tasks));
    pthread_t *threads = malloc((size_t)thread_batch * sizeof(*threads));
    if (!tasks || !threads) {
        fprintf(stderr, "Memory allocation error\n");
        free(tasks); free(threads); fclose(fin);
        return 1;
    }

    int batch_count = 0;
    int had_error = 0;
    char line[LINE_BUF];

    while (1) {
        if (read_line_binary_safe(fin, line, sizeof(line)) <= 0) break;
        if (line[0] != '>') { fprintf(stderr, "Expected header but got: %.50s\n", line); had_error = 1; break; }
        if (!parse_chromosome_block(fin, line, &tasks[batch_count])) { had_error = 1; break; }
        batch_count++;

        if (batch_count == thread_batch) {
            for (int i = 0; i < batch_count; ++i) pthread_create(&threads[i], NULL, process_chromosome_decompress, &tasks[i]);
            for (int i = 0; i < batch_count; ++i) {
                pthread_join(threads[i], NULL);
                if (tasks[i].error) had_error = 1;
            }
            if (had_error) break;
            for (int i = 0; i < batch_count; ++i) {
                if (!copy_tmp_output(tasks[i].output_tmp, fout)) { had_error = 1; break; }
                free_task(&tasks[i]);
            }
            if (had_error) break;
            batch_count = 0;
        }
    }

    if (!had_error && batch_count > 0) {
        for (int i = 0; i < batch_count; ++i) pthread_create(&threads[i], NULL, process_chromosome_decompress, &tasks[i]);
        for (int i = 0; i < batch_count; ++i) {
            pthread_join(threads[i], NULL);
            if (tasks[i].error) had_error = 1;
        }
        if (!had_error) {
            for (int i = 0; i < batch_count; ++i) {
                if (!copy_tmp_output(tasks[i].output_tmp, fout)) { had_error = 1; break; }
                free_task(&tasks[i]);
            }
            if (!had_error) batch_count = 0;
        }
    }

    if (had_error) {
        for (int i = 0; i < batch_count; ++i) free_task(&tasks[i]);
        fprintf(stderr, "Decompression error\n");
    }

    free(tasks); free(threads); fclose(fin); fflush(fout);
    return had_error ? 1 : 0;
}
