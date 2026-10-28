#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <pthread.h>
#include <limits.h>

#define LINE_BUF (64 * 1024)
#define ANN_BUF_INIT 32
#define IO_BUF_SIZE (1024 * 1024)
#define WINDOW_MULTIPLIER 2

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
    int ready;
};

struct WorkPool {
    pthread_t *threads;
    int nthreads;
    int *queue;
    int qcap;
    int qhead;
    int qtail;
    int qcount;
    int shutdown;
    struct DecompressTask *tasks;
    pthread_mutex_t mutex;
    pthread_cond_t work_cv;
    pthread_cond_t done_cv;
};

/* D7: use libc buffered line input instead of one fgetc call per character. */
static int read_line_fast(FILE *fin, char *line, size_t cap) {
    if (!fin || !line || cap < 2) return -1;
    if (!fgets(line, (int)cap, fin)) return 0;

    size_t len = strlen(line);
    int got_eol = 0;
    while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) {
        line[--len] = '\0';
        got_eol = 1;
    }

    if (!got_eol && !feof(fin)) {
        int c;
        while ((c = fgetc(fin)) != EOF && c != '\n' && c != '\r') {}
        if (c == '\r') {
            int c2 = fgetc(fin);
            if (c2 != '\n' && c2 != EOF) ungetc(c2, fin);
        }
    }
    return 1;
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
    fprintf(stderr, "Usage: %s -i <input.mt> -t <thread_count>\n", program_name);
    fprintf(stderr, "       %s -h\n", program_name);
}

static int parse_chromosome_block(FILE *fin, const char *first_header, struct DecompressTask *task) {
    memset(task, 0, sizeof(*task));
    task->header = strdup(first_header);
    if (!task->header) return 0;

    char *line = malloc(LINE_BUF);
    if (!line) return 0;

    int ok = 0;
    while (read_line_fast(fin, line, LINE_BUF) > 0) {
        if (line[0] == '#') {
            if (!add_annotation(task, line)) break;
        } else if (strncmp(line, "PAD=", 4) == 0) {
            int pad = 0, seq_len = 0;
            if (sscanf(line, "PAD=%d LEN=%d", &pad, &seq_len) != 2 || pad < 0 || pad > 3 || seq_len < 0) break;

            int num_bytes = (seq_len + 3) / 4;
            task->seq_bytes = malloc((size_t)num_bytes);
            if (num_bytes > 0 && !task->seq_bytes) break;

            int nread = (int)fread(task->seq_bytes, 1, (size_t)num_bytes, fin);
            if (nread != num_bytes) {
                fprintf(stderr, "Short read: expected %d, got %d\n", num_bytes, nread);
                break;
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
            ok = 1;
            break;
        }
    }

    free(line);
    return ok;
}

/* Same decompression algorithm as D0; only refactored to return normally so a
   persistent worker can process more than one task. */
static void process_task_original(struct DecompressTask *task) {
    task->error = 0;

    char table[256][5];
    create_reverse_hashtable(table);

    char *clean_seq = malloc((size_t)task->seq_len + 1);
    if (!clean_seq) { task->error = 1; return; }

    int idx = 0;
    for (int i = 0; i < task->num_bytes && idx < task->seq_len; ++i) {
        char *quad = table[task->seq_bytes[i]];
        for (int j = 0; j < 4 && idx < task->seq_len; ++j) clean_seq[idx++] = quad[j];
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
            free(clean_seq); free(starts); free(lengths); free(ann_chars);
            task->error = 1; return;
        }

        for (int i = 0; i < n_ann; ++i) {
            char base = 'N';
            int start = 0, length = 0;
            if (!parse_annotation(task->annotations[i], &base, &start, &length) || length < 0 || length > INT_MAX - orig_len) {
                free(clean_seq); free(starts); free(lengths); free(ann_chars);
                task->error = 1; return;
            }
            ann_chars[i] = base;
            starts[i] = start;
            lengths[i] = length;
            orig_len += length;
        }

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

    char *recon = malloc((size_t)orig_len + 1);
    if (!recon) {
        free(clean_seq); free(starts); free(lengths); free(ann_chars);
        task->error = 1; return;
    }

    int pos = 0, seq_idx = 0, ann_idx = 0;
    while (pos < orig_len) {
        if (ann_idx < n_ann && pos == starts[ann_idx]) {
            int length = lengths[ann_idx];
            char base = ann_chars[ann_idx];
            for (int k = 0; k < length && pos < orig_len; ++k) recon[pos++] = base;
            ann_idx++;
        } else if (seq_idx < task->seq_len) {
            recon[pos++] = clean_seq[seq_idx++];
        } else {
            break;
        }
    }
    recon[orig_len] = '\0';

    size_t out_size = 0;
    char *out_buf = NULL;
    FILE *mem = open_memstream(&out_buf, &out_size);
    if (!mem) {
        free(clean_seq); free(starts); free(lengths); free(ann_chars); free(recon);
        task->error = 1; return;
    }

    fprintf(mem, "%s\n", task->header);
    for (int i = 0; i < orig_len; i += 80) {
        int n = (orig_len - i < 80) ? (orig_len - i) : 80;
        fwrite(recon + i, 1, (size_t)n, mem);
        fputc('\n', mem);
    }

    if (fclose(mem) != 0 || out_size > (size_t)INT_MAX) {
        free(out_buf);
        out_buf = NULL;
        task->error = 1;
    }

    free(clean_seq); free(starts); free(lengths); free(ann_chars); free(recon);
    if (!task->error) {
        task->output = out_buf;
        task->output_len = (int)out_size;
    }
}

static void *pool_worker(void *arg) {
    struct WorkPool *pool = (struct WorkPool *)arg;
    for (;;) {
        pthread_mutex_lock(&pool->mutex);
        while (pool->qcount == 0 && !pool->shutdown) pthread_cond_wait(&pool->work_cv, &pool->mutex);
        if (pool->shutdown && pool->qcount == 0) {
            pthread_mutex_unlock(&pool->mutex);
            return NULL;
        }
        int idx = pool->queue[pool->qhead];
        pool->qhead = (pool->qhead + 1) % pool->qcap;
        pool->qcount--;
        pthread_mutex_unlock(&pool->mutex);

        process_task_original(&pool->tasks[idx]);

        pthread_mutex_lock(&pool->mutex);
        pool->tasks[idx].ready = 1;
        pthread_cond_broadcast(&pool->done_cv);
        pthread_mutex_unlock(&pool->mutex);
    }
}

static int pool_init(struct WorkPool *pool, int nthreads, int qcap, struct DecompressTask *tasks) {
    memset(pool, 0, sizeof(*pool));
    pool->nthreads = nthreads;
    pool->qcap = qcap;
    pool->tasks = tasks;
    pool->threads = malloc((size_t)nthreads * sizeof(*pool->threads));
    pool->queue = malloc((size_t)qcap * sizeof(*pool->queue));
    if (!pool->threads || !pool->queue) return 0;
    if (pthread_mutex_init(&pool->mutex, NULL) != 0 ||
        pthread_cond_init(&pool->work_cv, NULL) != 0 ||
        pthread_cond_init(&pool->done_cv, NULL) != 0) return 0;

    for (int i = 0; i < nthreads; ++i) {
        if (pthread_create(&pool->threads[i], NULL, pool_worker, pool) != 0) return 0;
    }
    return 1;
}

static int pool_enqueue(struct WorkPool *pool, int idx) {
    pthread_mutex_lock(&pool->mutex);
    if (pool->qcount >= pool->qcap) {
        pthread_mutex_unlock(&pool->mutex);
        return 0;
    }
    pool->queue[pool->qtail] = idx;
    pool->qtail = (pool->qtail + 1) % pool->qcap;
    pool->qcount++;
    pthread_cond_signal(&pool->work_cv);
    pthread_mutex_unlock(&pool->mutex);
    return 1;
}

static void pool_wait_ready(struct WorkPool *pool, int idx) {
    pthread_mutex_lock(&pool->mutex);
    while (!pool->tasks[idx].ready) pthread_cond_wait(&pool->done_cv, &pool->mutex);
    pthread_mutex_unlock(&pool->mutex);
}

static void pool_destroy(struct WorkPool *pool) {
    pthread_mutex_lock(&pool->mutex);
    pool->shutdown = 1;
    pthread_cond_broadcast(&pool->work_cv);
    pthread_mutex_unlock(&pool->mutex);
    for (int i = 0; i < pool->nthreads; ++i) pthread_join(pool->threads[i], NULL);
    pthread_mutex_destroy(&pool->mutex);
    pthread_cond_destroy(&pool->work_cv);
    pthread_cond_destroy(&pool->done_cv);
    free(pool->threads);
    free(pool->queue);
}

int main(int argc, char *argv[]) {
    const char *input = NULL;
    int thread_count = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "-h") == 0) { print_usage(argv[0]); return 0; }
        if (strcmp(argv[i], "-i") == 0) {
            if (i + 1 >= argc) { fprintf(stderr, "Missing value for -i\n"); return 1; }
            input = argv[++i];
            continue;
        }
        if (strcmp(argv[i], "-t") == 0) {
            char *endptr = NULL;
            if (i + 1 >= argc) { fprintf(stderr, "Missing value for -t\n"); return 1; }
            long v = strtol(argv[++i], &endptr, 10);
            if (argv[i][0] == '\0' || (endptr && *endptr != '\0') || v <= 0 || v > INT_MAX) {
                fprintf(stderr, "Invalid thread count: %s\n", argv[i]); return 1;
            }
            thread_count = (int)v;
            continue;
        }
        fprintf(stderr, "Unknown option: %s\n", argv[i]);
        return 1;
    }

    if (!input || thread_count <= 0) { print_usage(argv[0]); return 1; }

    FILE *fin = fopen(input, "rb");
    FILE *fout = stdout;
    if (!fin) { fprintf(stderr, "File open error\n"); return 1; }

    /* D7: larger stdio buffers for both compressed input and decompressed output. */
    char *inbuf = malloc(IO_BUF_SIZE);
    char *outbuf = malloc(IO_BUF_SIZE);
    if (inbuf) setvbuf(fin, inbuf, _IOFBF, IO_BUF_SIZE);
    if (outbuf) setvbuf(fout, outbuf, _IOFBF, IO_BUF_SIZE);

    int capacity = thread_count * WINDOW_MULTIPLIER;
    if (capacity < thread_count) capacity = thread_count;
    struct DecompressTask *tasks = calloc((size_t)capacity, sizeof(*tasks));
    if (!tasks) {
        fprintf(stderr, "Memory allocation error\n");
        fclose(fin); free(inbuf); free(outbuf); return 1;
    }

    struct WorkPool pool;
    if (!pool_init(&pool, thread_count, capacity, tasks)) {
        fprintf(stderr, "Thread pool initialization failed\n");
        free(tasks); fclose(fin); free(inbuf); free(outbuf); return 1;
    }

    char *line = malloc(LINE_BUF);
    if (!line) {
        fprintf(stderr, "Memory allocation error\n");
        pool_destroy(&pool); free(tasks); fclose(fin); free(inbuf); free(outbuf); return 1;
    }

    long long next_read = 0;
    long long next_write = 0;
    int inflight = 0;
    int eof = 0;
    int had_error = 0;

    while (!eof || inflight > 0) {
        /* D9: bounded dynamic task queue. Reader keeps feeding workers while
           completed tasks are retired in original sequence order. */
        while (!eof && !had_error && inflight < capacity) {
            int r = read_line_fast(fin, line, LINE_BUF);
            if (r <= 0) { eof = 1; break; }
            if (line[0] != '>') {
                fprintf(stderr, "Expected header but got: %.50s\n", line);
                had_error = 1;
                eof = 1;
                break;
            }

            int slot = (int)(next_read % capacity);
            if (!parse_chromosome_block(fin, line, &tasks[slot])) {
                had_error = 1;
                eof = 1;
                break;
            }
            tasks[slot].ready = 0;
            if (!pool_enqueue(&pool, slot)) {
                had_error = 1;
                eof = 1;
                break;
            }
            next_read++;
            inflight++;
        }

        if (inflight > 0) {
            int slot = (int)(next_write % capacity);
            pool_wait_ready(&pool, slot);
            if (tasks[slot].error) had_error = 1;
            if (!had_error) {
                if (fwrite(tasks[slot].output, 1, (size_t)tasks[slot].output_len, fout) != (size_t)tasks[slot].output_len) had_error = 1;
            }
            free_task(&tasks[slot]);
            next_write++;
            inflight--;
        } else if (had_error) {
            break;
        }
    }

    /* If an input/output error occurred, make sure all already queued work has
       finished before freeing task storage. */
    while (next_write < next_read) {
        int slot = (int)(next_write % capacity);
        pool_wait_ready(&pool, slot);
        free_task(&tasks[slot]);
        next_write++;
    }

    pool_destroy(&pool);
    if (had_error) fprintf(stderr, "Decompression error\n");

    free(line);
    free(tasks);
    fclose(fin);
    fflush(fout);
    free(inbuf);
    free(outbuf);
    return had_error ? 1 : 0;
}
