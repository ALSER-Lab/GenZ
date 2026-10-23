#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <pthread.h>
#include <limits.h>
#include "output_util.h"

#define LINE_BUF 1024
#define ANN_BUF_INIT 32

struct DecompressTask {
    char *header;
    char **annotations;
    int ann_count;
    int ann_cap;
    unsigned char *seq_bytes;
    int num_bytes;
    int seq_len;
    char *output;
    int output_len;
    int error;
};

// Forward declarations

static int read_line_binary_safe(FILE *fin, char *line, size_t line_cap) {
    if (!fin || !line || line_cap < 2) return -1;
    size_t len = 0;
    int c;
    while ((c = fgetc(fin)) != EOF && (unsigned char)c != '\n' && (unsigned char)c != '\r') {
        if (len + 1 < line_cap) {
            line[len++] = (char)c;
        }
    }
    line[len] = '\0';
    if (c == '\r') {
        int c2 = fgetc(fin);
        if (c2 != '\n' && c2 != EOF) {
            ungetc(c2, fin);
        }
    }
    return (c == EOF && len == 0) ? 0 : 1;
}

static void create_reverse_hashtable(char table[256][5]) {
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

static int parse_annotation(const char *line, char *base, int *start, int *length) {
    return sscanf(line, "#%c,%d,%d", base, start, length) == 3;
}

static void free_task(struct DecompressTask *task) {
    if (!task) return;
    free(task->header);
    for (int i = 0; i < task->ann_count; ++i) {
        free(task->annotations[i]);
    }
    free(task->annotations);
    free(task->seq_bytes);
    free(task->output);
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
    fprintf(stderr, "FASTA Genome Decompressor (Multithreaded)\n\n");

    fprintf(stderr, "Usage:\n");
    fprintf(stderr, "  %s -i <input.mt> -t <thread_count> [-o <output_file>]\n", program_name);
    fprintf(stderr, "  %s -h\n", program_name);
    fprintf(stderr, "  %s --help\n\n", program_name);

    fprintf(stderr, "Required options:\n");
    fprintf(stderr, "  -i <input.mt>     Path to the compressed input file.\n");
    fprintf(stderr, "  -t <thread_count> Number of threads to use; must be greater than 0.\n\n");

    fprintf(stderr, "Optional options:\n");
    fprintf(stderr, "  -o <file>         Write the decompressed FASTA result to the specified file.\n");
    fprintf(stderr, "                    Existing files are not overwritten; a name such as\n");
    fprintf(stderr, "                    out_1.ext is used instead if needed.\n");
    fprintf(stderr, "  -o -              Write the result to standard output.\n");
    fprintf(stderr, "  -h, --help        Display this help message and exit.\n\n");

    fprintf(stderr, "Examples:\n");
    fprintf(stderr, "  %s -i genome.mt -t 4 -o restored.fasta\n", program_name);
    fprintf(stderr, "  %s -i genome.mt -t 4 > restored.fasta\n\n", program_name);

    fprintf(stderr, "If -o is omitted, the decompressed FASTA result is written to standard output.\n");
    fprintf(stderr, "You can redirect standard output to save the result to a file.\n");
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

static void *process_chromosome_decompress(void *arg) {
    struct DecompressTask *task = (struct DecompressTask *)arg;
    task->error = 0;

    char table[256][5];
    create_reverse_hashtable(table);

    char *clean_seq = malloc((size_t)task->seq_len + 1);
    if (!clean_seq) {
        task->error = 1;
        pthread_exit(NULL);
    }

    int idx = 0;
    for (int i = 0; i < task->num_bytes && idx < task->seq_len; ++i) {
        char *quad = table[task->seq_bytes[i]];
        for (int j = 0; j < 4 && idx < task->seq_len; ++j) {
            clean_seq[idx++] = quad[j];
        }
    }
    clean_seq[task->seq_len] = '\0';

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
            free(clean_seq);
            free(starts);
            free(lengths);
            free(ann_chars);
            task->error = 1;
            pthread_exit(NULL);
        }

        for (int i = 0; i < n_ann; ++i) {
            char base = 'N';
            int start = 0;
            int length = 0;
            if (!parse_annotation(task->annotations[i], &base, &start, &length)) {
                free(clean_seq);
                free(starts);
                free(lengths);
                free(ann_chars);
                task->error = 1;
                pthread_exit(NULL);
            }
            ann_chars[i] = base;
            starts[i] = start;
            lengths[i] = length;
            orig_len += length;
        }

        for (int i = 0; i < n_ann - 1; ++i) {
            for (int j = i + 1; j < n_ann; ++j) {
                if (starts[j] < starts[i]) {
                    int ts = starts[i];
                    int tl = lengths[i];
                    char tc = ann_chars[i];
                    starts[i] = starts[j];
                    lengths[i] = lengths[j];
                    ann_chars[i] = ann_chars[j];
                    starts[j] = ts;
                    lengths[j] = tl;
                    ann_chars[j] = tc;
                }
            }
        }
    }

    char *recon = malloc((size_t)orig_len + 1);
    if (!recon) {
        free(clean_seq);
        free(starts);
        free(lengths);
        free(ann_chars);
        task->error = 1;
        pthread_exit(NULL);
    }

    int pos = 0;
    int seq_idx = 0;
    int ann_idx = 0;
    while (pos < orig_len) {
        if (ann_idx < n_ann && pos == starts[ann_idx]) {
            int length = lengths[ann_idx];
            char base = ann_chars[ann_idx];
            for (int k = 0; k < length && pos < orig_len; ++k) {
                recon[pos++] = base;
            }
            ann_idx++;
        } else {
            if (seq_idx < task->seq_len) {
                recon[pos++] = clean_seq[seq_idx++];
            } else {
                break;
            }
        }
    }
    recon[orig_len] = '\0';

    FILE *mem = tmpfile();
    if (!mem) {
        free(clean_seq);
        free(starts);
        free(lengths);
        free(ann_chars);
        free(recon);
        task->error = 1;
        pthread_exit(NULL);
    }

    fprintf(mem, "%s\n", task->header);
    for (int i = 0; i < orig_len; i += 80) {
        int n = (orig_len - i < 80) ? (orig_len - i) : 80;
        fwrite(recon + i, 1, (size_t)n, mem);
        fputc('\n', mem);
    }

    /* tmpfile() gives us a real (temporary) file, not an in-memory buffer,
       so unlike open_memstream we have to explicitly read the bytes back
       into memory ourselves before we can hand them off as task->output. */
    if (fflush(mem) != 0 || fseek(mem, 0, SEEK_END) != 0) {
        fclose(mem);
        free(clean_seq);
        free(starts);
        free(lengths);
        free(ann_chars);
        free(recon);
        task->error = 1;
        pthread_exit(NULL);
    }

    long file_size = ftell(mem);
    if (file_size < 0 || fseek(mem, 0, SEEK_SET) != 0) {
        fclose(mem);
        free(clean_seq);
        free(starts);
        free(lengths);
        free(ann_chars);
        free(recon);
        task->error = 1;
        pthread_exit(NULL);
    }

    size_t out_size = (size_t)file_size;
    char *out_buf = malloc(out_size + 1);
    if (!out_buf || (out_size > 0 && fread(out_buf, 1, out_size, mem) != out_size)) {
        free(out_buf);
        fclose(mem);
        free(clean_seq);
        free(starts);
        free(lengths);
        free(ann_chars);
        free(recon);
        task->error = 1;
        pthread_exit(NULL);
    }
    out_buf[out_size] = '\0';
    fclose(mem);

    free(clean_seq);
    free(starts);
    free(lengths);
    free(ann_chars);
    free(recon);

    task->output = out_buf;
    task->output_len = out_size > (size_t)INT_MAX ? INT_MAX : (int)out_size;
    pthread_exit(NULL);
}



int main(int argc, char *argv[]) {
    const char *input = NULL;
    const char *output = NULL;
    int thread_batch = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "-h") == 0 ||
          strcmp(argv[i], "--help") == 0) {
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

    FILE *fin = fopen(input, "rb");
    FILE *fout = stdout;
    if (!fin) {
        fprintf(stderr, "File open error\n");
        return 1;
    }

    struct DecompressTask *tasks = malloc((size_t)thread_batch * sizeof(struct DecompressTask));
    pthread_t *threads = malloc((size_t)thread_batch * sizeof(pthread_t));
    if (!tasks || !threads) {
        fprintf(stderr, "Memory allocation error\n");
        free(tasks);
        free(threads);
        fclose(fin);
        return 1;
    }
    if (output) {
        char chosen_output[4096];
        fout = open_unique_output(output, chosen_output, sizeof(chosen_output));
        if (!fout) {
            fprintf(stderr, "Could not open output file for writing: %s\n", output);
            free(tasks);
            free(threads);
            fclose(fin);
            return 1;
        }
        if (strcmp(chosen_output, output) != 0) {
            fprintf(stderr, "Note: %s already exists, writing to %s instead\n", output, chosen_output);
        }
    }

    int batch_count = 0;
    int had_error = 0;

    char line[LINE_BUF];
    while (1) {
        if (read_line_binary_safe(fin, line, sizeof(line)) <= 0) break;
        
        if (line[0] != '>') {
            fprintf(stderr, "Expected header but got: %.50s\n", line);
            had_error = 1;
            break;
        }

        if (!parse_chromosome_block(fin, line, &tasks[batch_count])) {
            had_error = 1;
            break;
        }
        batch_count++;

        if (batch_count == thread_batch) {
            for (int i = 0; i < batch_count; ++i) {
                pthread_create(&threads[i], NULL, process_chromosome_decompress, &tasks[i]);
            }
            for (int i = 0; i < batch_count; ++i) {
                pthread_join(threads[i], NULL);
                if (tasks[i].error) {
                    fprintf(stderr, "worker: failed for %s\n", tasks[i].header ? tasks[i].header : "(unknown)");
                    had_error = 1;
                }
            }
            if (had_error) break;

            for (int i = 0; i < batch_count; ++i) {
                fwrite(tasks[i].output, 1, (size_t)tasks[i].output_len, fout);
                free_task(&tasks[i]);
            }
            batch_count = 0;
        }
    }

    if (!had_error && batch_count > 0) {
        for (int i = 0; i < batch_count; ++i) {
            pthread_create(&threads[i], NULL, process_chromosome_decompress, &tasks[i]);
        }
        for (int i = 0; i < batch_count; ++i) {
            pthread_join(threads[i], NULL);
            if (tasks[i].error) {
                fprintf(stderr, "worker: failed for %s\n", tasks[i].header ? tasks[i].header : "(unknown)");
                had_error = 1;
            }
        }
        if (!had_error) {
            for (int i = 0; i < batch_count; ++i) {
                fwrite(tasks[i].output, 1, (size_t)tasks[i].output_len, fout);
                free_task(&tasks[i]);
            }
        }
    }

    if (had_error) {
        for (int i = 0; i < batch_count; ++i) {
            free_task(&tasks[i]);
        }
        fprintf(stderr, "Decompression error\n");
    }

    free(tasks);
    free(threads);
    fclose(fin);
    fflush(fout);
    if (fout != stdout) fclose(fout);
    return had_error ? 1 : 0;
}
