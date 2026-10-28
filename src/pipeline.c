#define _POSIX_C_SOURCE 200809L
#include "pipeline.h"

#include <pthread.h>
#include <time.h>
#include <stdint.h>
#include <stdlib.h>

#include "util.h"

enum { SLOT_FREE, SLOT_QUEUED, SLOT_WORKING, SLOT_DONE };

typedef struct {
    pipeline_t *pl;
    void *ctx;
    double cpu;              /* CPU seconds used by this worker */
} worker_arg_t;

static double thread_cpu(void) {
    struct timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
}

struct pipeline {
    pthread_mutex_t mu;
    pthread_cond_t cv_work;   /* workers: new job or shutdown */
    pthread_cond_t cv_done;   /* writer: head job finished or shutdown */
    pthread_cond_t cv_free;   /* reader: slot recycled or failure */

    void **jobs;
    int *state;
    uint64_t *cost;
    uint64_t budget, inflight;
    int nslots;
    uint64_t submitted, dispatched, written;
    int eof, failed;

    pl_work_fn work;
    pl_write_fn write;
    pl_ctx_free_fn ctx_free;
    void *user;

    int nworkers;
    pthread_t *workers;
    worker_arg_t *wargs;
    pthread_t writer;
    int writer_started;
    double reader_cpu0, writer_cpu, wall0;
};

static void fail_locked(pipeline_t *pl) {
    pl->failed = 1;
    pthread_cond_broadcast(&pl->cv_work);
    pthread_cond_broadcast(&pl->cv_done);
    pthread_cond_broadcast(&pl->cv_free);
}

static void *worker_main(void *arg) {
    worker_arg_t *wa = arg;
    pipeline_t *pl = wa->pl;
    for (;;) {
        pthread_mutex_lock(&pl->mu);
        while (!pl->failed && pl->dispatched == pl->submitted && !pl->eof)
            pthread_cond_wait(&pl->cv_work, &pl->mu);
        if (pl->failed || pl->dispatched == pl->submitted) {   /* failed, or eof and drained */
            pthread_mutex_unlock(&pl->mu);
            wa->cpu = thread_cpu();
            return NULL;
        }
        int idx = (int)(pl->dispatched++ % (uint64_t)pl->nslots);
        pl->state[idx] = SLOT_WORKING;
        pthread_mutex_unlock(&pl->mu);

        int rc = pl->work(pl->jobs[idx], wa->ctx, pl->user);

        pthread_mutex_lock(&pl->mu);
        pl->state[idx] = SLOT_DONE;
        if (rc) fail_locked(pl);
        else if ((uint64_t)idx == pl->written % (uint64_t)pl->nslots)
            pthread_cond_signal(&pl->cv_done);
        pthread_mutex_unlock(&pl->mu);
    }
}

static void *writer_main(void *arg) {
    pipeline_t *pl = arg;
    pthread_mutex_lock(&pl->mu);
    for (;;) {
        int idx = (int)(pl->written % (uint64_t)pl->nslots);
        while (!pl->failed &&
               !(pl->written < pl->submitted && pl->state[idx] == SLOT_DONE) &&
               !(pl->eof && pl->written == pl->submitted))
            pthread_cond_wait(&pl->cv_done, &pl->mu);
        if (pl->failed || pl->written == pl->submitted) break;
        pthread_mutex_unlock(&pl->mu);

        int rc = pl->write(pl->jobs[idx], pl->user);

        pthread_mutex_lock(&pl->mu);
        if (rc) { fail_locked(pl); break; }
        pl->state[idx] = SLOT_FREE;
        pl->inflight -= pl->cost[idx];
        pl->cost[idx] = 0;
        pl->written++;
        pthread_cond_signal(&pl->cv_free);
    }
    pthread_mutex_unlock(&pl->mu);
    pl->writer_cpu = thread_cpu();
    return NULL;
}

static void destroy(pipeline_t *pl) {
    if (pl->wargs && pl->ctx_free)
        for (int i = 0; i < pl->nworkers; i++)
            if (pl->wargs[i].ctx) pl->ctx_free(pl->wargs[i].ctx);
    pthread_mutex_destroy(&pl->mu);
    pthread_cond_destroy(&pl->cv_work);
    pthread_cond_destroy(&pl->cv_done);
    pthread_cond_destroy(&pl->cv_free);
    free(pl->state);
    free(pl->cost);
    free(pl->workers);
    free(pl->wargs);
    free(pl);
}

pipeline_t *pl_start(int nworkers, int nslots, void **jobs,
                     pl_work_fn work, pl_ctx_new_fn ctx_new, pl_ctx_free_fn ctx_free,
                     pl_write_fn write, void *user) {
    pipeline_t *pl = calloc(1, sizeof *pl);
    if (!pl) return NULL;
    pl->reader_cpu0 = thread_cpu();
    pl->wall0 = now_seconds();
    pthread_mutex_init(&pl->mu, NULL);
    pthread_cond_init(&pl->cv_work, NULL);
    pthread_cond_init(&pl->cv_done, NULL);
    pthread_cond_init(&pl->cv_free, NULL);
    pl->jobs = jobs;
    pl->nslots = nslots;
    pl->work = work;
    pl->write = write;
    pl->ctx_free = ctx_free;
    pl->user = user;
    pl->state = calloc((size_t)nslots, sizeof *pl->state);
    pl->cost = calloc((size_t)nslots, sizeof *pl->cost);
    pl->workers = calloc((size_t)nworkers, sizeof *pl->workers);
    pl->wargs = calloc((size_t)nworkers, sizeof *pl->wargs);
    if (!pl->state || !pl->cost || !pl->workers || !pl->wargs) { destroy(pl); return NULL; }

    for (int i = 0; i < nworkers; i++) {
        pl->wargs[i].pl = pl;
        pl->wargs[i].ctx = ctx_new ? ctx_new() : NULL;
        if (ctx_new && !pl->wargs[i].ctx) { msg_error("out of memory"); goto fail; }
        if (pthread_create(&pl->workers[i], NULL, worker_main, &pl->wargs[i])) {
            msg_error("cannot create worker thread %d", i + 1);
            goto fail;
        }
        pl->nworkers++;
    }
    if (pthread_create(&pl->writer, NULL, writer_main, pl)) {
        msg_error("cannot create writer thread");
        goto fail;
    }
    pl->writer_started = 1;
    return pl;

fail:
    pthread_mutex_lock(&pl->mu);
    fail_locked(pl);
    pthread_mutex_unlock(&pl->mu);
    for (int i = 0; i < pl->nworkers; i++) pthread_join(pl->workers[i], NULL);
    pl->nworkers = nworkers;   /* free every allocated ctx */
    destroy(pl);
    return NULL;
}

void *pl_acquire(pipeline_t *pl) {
    pthread_mutex_lock(&pl->mu);
    while (!pl->failed && (pl->submitted - pl->written >= (uint64_t)pl->nslots ||
                           (pl->budget && pl->inflight >= pl->budget && pl->submitted > pl->written)))
        pthread_cond_wait(&pl->cv_free, &pl->mu);
    void *job = pl->failed ? NULL : pl->jobs[pl->submitted % (uint64_t)pl->nslots];
    pthread_mutex_unlock(&pl->mu);
    return job;
}

void pl_set_budget(pipeline_t *pl, uint64_t budget) {
    pthread_mutex_lock(&pl->mu);
    pl->budget = budget;
    pthread_mutex_unlock(&pl->mu);
}

void pl_submit(pipeline_t *pl) { pl_submit_cost(pl, 0); }

void pl_submit_cost(pipeline_t *pl, uint64_t cost) {
    pthread_mutex_lock(&pl->mu);
    int idx = (int)(pl->submitted % (uint64_t)pl->nslots);
    pl->cost[idx] = cost;
    pl->inflight += cost;
    pl->state[idx] = SLOT_QUEUED;
    pl->submitted++;
    pthread_cond_signal(&pl->cv_work);
    pthread_mutex_unlock(&pl->mu);
}

void pl_fail(pipeline_t *pl) {
    pthread_mutex_lock(&pl->mu);
    fail_locked(pl);
    pthread_mutex_unlock(&pl->mu);
}

int pl_finish(pipeline_t *pl) {
    pthread_mutex_lock(&pl->mu);
    pl->eof = 1;
    pthread_cond_broadcast(&pl->cv_work);
    pthread_cond_broadcast(&pl->cv_done);
    pthread_mutex_unlock(&pl->mu);
    for (int i = 0; i < pl->nworkers; i++) pthread_join(pl->workers[i], NULL);
    if (pl->writer_started) pthread_join(pl->writer, NULL);
    int ok = !pl->failed && pl->written == pl->submitted;
    if (ok && g_verbose) {
        /* where the CPU time went: the reader and writer are single threads,
         * so their share bounds the speedup more worker threads can give */
        double reader = thread_cpu() - pl->reader_cpu0, workers = 0;
        for (int i = 0; i < pl->nworkers; i++) workers += pl->wargs[i].cpu;
        double total = reader + workers + pl->writer_cpu;
        msg_info("CPU: reader %.2f s, %d worker%s %.2f s, writer %.2f s (serial share %.0f%%), wall %.2f s",
                 reader, pl->nworkers, pl->nworkers == 1 ? "" : "s", workers, pl->writer_cpu,
                 total > 0 ? 100.0 * (reader + pl->writer_cpu) / total : 0.0, now_seconds() - pl->wall0);
    }
    destroy(pl);
    return ok ? 0 : -1;
}
