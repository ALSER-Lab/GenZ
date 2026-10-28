#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <pthread.h>
#include <limits.h>

#define LINE_BUF (64 * 1024)
#define ANN_BUF_INIT 32
#define IO_BUF_SIZE (1024 * 1024)
#define OUT_BUF_SIZE (64 * 1024)
#define WINDOW_MULTIPLIER 2

struct Annotation {
    char base;
    int start;
    int length;
};

struct DecompressTask {
    char *header;
    struct Annotation *annotations;
    int ann_count;
    int ann_cap;
    unsigned char *seq_bytes;
    int num_bytes;
    int seq_len;
    FILE *output_tmp;
    int error;
    int ready;
};

struct BoundedWriter {
    FILE *fp;
    unsigned char buf[OUT_BUF_SIZE];
    size_t used;
    int error;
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

static char reverse_table[256][5];

static void create_reverse_hashtable(void) {
    const char bases[4] = {'A', 'C', 'G', 'T'};
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            for (int c = 0; c < 4; ++c) {
                for (int d = 0; d < 4; ++d) {
                    unsigned char val = (unsigned char)((a << 6) | (b << 4) | (c << 2) | d);
                    reverse_table[val][0] = bases[a];
                    reverse_table[val][1] = bases[b];
                    reverse_table[val][2] = bases[c];
                    reverse_table[val][3] = bases[d];
                    reverse_table[val][4] = '\0';
                }
            }
        }
    }
}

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

static int annotation_cmp(const void *pa, const void *pb) {
    const struct Annotation *a = (const struct Annotation *)pa;
    const struct Annotation *b = (const struct Annotation *)pb;
    if (a->start < b->start) return -1;
    if (a->start > b->start) return 1;
    return 0;
}

static void free_task(struct DecompressTask *task) {
    if (!task) return;
    free(task->header);
    free(task->annotations);
    free(task->seq_bytes);
    if (task->output_tmp) fclose(task->output_tmp);
    memset(task, 0, sizeof(*task));
}

static int add_annotation(struct DecompressTask *task, const char *line) {
    char base = 'N';
    int start = 0, length = 0;
    if (sscanf(line, "#%c,%d,%d", &base, &start, &length) != 3 || start < 0 || length < 0) return 0;

    if (task->ann_count >= task->ann_cap) {
        int new_cap = (task->ann_cap == 0) ? ANN_BUF_INIT : task->ann_cap * 2;
        struct Annotation *tmp = realloc(task->annotations, (size_t)new_cap * sizeof(*tmp));
        if (!tmp) return 0;
        task->annotations = tmp;
        task->ann_cap = new_cap;
    }

    task->annotations[task->ann_count].base = base;
    task->annotations[task->ann_count].start = start;
    task->annotations[task->ann_count].length = length;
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

static void process_task_all(struct DecompressTask *task) {
    task->error = 0;

    if (task->ann_count > 1) {
        qsort(task->annotations, (size_t)task->ann_count, sizeof(task->annotations[0]), annotation_cmp);
    }

    int orig_len = task->seq_len;
    for (int i = 0; i < task->ann_count; ++i) {
        if (task->annotations[i].length > INT_MAX - orig_len) {
            task->error = 1;
            return;
        }
        orig_len += task->annotations[i].length;
    }

    FILE *tmp = tmpfile();
    if (!tmp) {
        task->error = 1;
        return;
    }
    task->output_tmp = tmp;

    if (fprintf(tmp, "%s\n", task->header) < 0) {
        task->error = 1;
        return;
    }

    struct BoundedWriter out = {.fp = tmp, .used = 0, .error = 0};
    int pos = 0, seq_idx = 0, ann_idx = 0, col = 0;

    while (pos < orig_len) {
        if (ann_idx < task->ann_count && pos == task->annotations[ann_idx].start) {
            char base = task->annotations[ann_idx].base;
            int length = task->annotations[ann_idx].length;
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
            char base = reverse_table[byte][seq_idx & 3];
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

    if (!task->error && (pos != orig_len || seq_idx != task->seq_len || ann_idx != task->ann_count)) task->error = 1;
    if (!task->error && col != 0 && !bw_putc(&out, '\n')) task->error = 1;
    if (!task->error && !bw_flush(&out)) task->error = 1;
    if (!task->error && fflush(tmp) != 0) task->error = 1;
    if (!task->error) rewind(tmp);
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

        process_task_all(&pool->tasks[idx]);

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

    create_reverse_hashtable();

    FILE *fin = fopen(input, "rb");
    FILE *fout = stdout;
    if (!fin) { fprintf(stderr, "File open error\n"); return 1; }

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
        while (!eof && !had_error && inflight < capacity) {
            int r = read_line_fast(fin, line, LINE_BUF);
            if (r <= 0) { eof = 1; break; }
            if (line[0] != '>') {
                fprintf(stderr, "Expected header but got: %.50s\n", line);
                had_error = 1; eof = 1; break;
            }

            int slot = (int)(next_read % capacity);
            if (!parse_chromosome_block(fin, line, &tasks[slot])) {
                had_error = 1; eof = 1; break;
            }
            tasks[slot].ready = 0;
            if (!pool_enqueue(&pool, slot)) {
                had_error = 1; eof = 1; break;
            }
            next_read++;
            inflight++;
        }

        if (inflight > 0) {
            int slot = (int)(next_write % capacity);
            pool_wait_ready(&pool, slot);
            if (tasks[slot].error) had_error = 1;
            if (!had_error && !copy_tmp_output(tasks[slot].output_tmp, fout)) had_error = 1;
            free_task(&tasks[slot]);
            next_write++;
            inflight--;
        } else if (had_error) {
            break;
        }
    }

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
