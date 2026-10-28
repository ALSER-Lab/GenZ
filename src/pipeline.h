/* pipeline.h - ordered parallel pipeline.
 *
 *   reader (caller thread) --> N workers (any order) --> writer thread (in order)
 *
 * Jobs live in a ring of `nslots` reusable slots, so memory is bounded and
 * buffers are recycled instead of reallocated.  Each block is handed to the
 * first idle worker, so one slow block (e.g. a long chromosome) never stalls
 * the others; the writer only waits for the block it must emit next while
 * workers keep consuming the queue behind it.
 */
#ifndef GENZ_PIPELINE_H
#define GENZ_PIPELINE_H

#include <stdint.h>

typedef struct pipeline pipeline_t;

typedef int  (*pl_work_fn)(void *job, void *worker_ctx, void *user);  /* 0 = ok */
typedef int  (*pl_write_fn)(void *job, void *user);                   /* 0 = ok */
typedef void *(*pl_ctx_new_fn)(void);
typedef void (*pl_ctx_free_fn)(void *);

pipeline_t *pl_start(int nworkers, int nslots, void **jobs,
                     pl_work_fn work, pl_ctx_new_fn ctx_new, pl_ctx_free_fn ctx_free,
                     pl_write_fn write, void *user);

/* Reader side.  pl_acquire returns the next free slot (blocking while the
 * ring is full) or NULL once the pipeline has failed. */
void *pl_acquire(pipeline_t *pl);
void  pl_submit(pipeline_t *pl);

/* Optional memory budget: pl_submit_cost() charges `cost` bytes to the job
 * until the writer has finished it, and pl_acquire() waits while the
 * charged total is at or above `budget` (one job is always allowed, so a
 * single job larger than the budget still runs).  0 disables the budget. */
void  pl_set_budget(pipeline_t *pl, uint64_t budget);
void  pl_submit_cost(pipeline_t *pl, uint64_t cost);
void  pl_fail(pipeline_t *pl);

/* Signals end of input, waits for every thread, frees the pipeline.
 * Returns 0 if every job was processed and written, -1 otherwise. */
int pl_finish(pipeline_t *pl);

#endif
