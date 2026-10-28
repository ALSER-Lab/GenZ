#ifndef CHROM_THREAD_H
#define CHROM_THREAD_H

#include <pthread.h>

// Structure to hold chromosome data for a thread
struct ChromosomeTask {
    char *header;
    char *sequence;
    int seq_len;
    // Add more fields as needed for counters, locations, etc.
    // Output buffer for recombination
    char *output;
    int output_len;
};

void *process_chromosome(void *arg);

#endif // CHROM_THREAD_H
