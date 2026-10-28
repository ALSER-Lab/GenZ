#ifndef OUTPUT_UTIL_H
#define OUTPUT_UTIL_H

#include <stdio.h>
#include <string.h>

/* Returns 1 if a file with this name already exists, 0 otherwise. */
static int output_file_exists(const char *path) {
    FILE *f = fopen(path, "rb");
    if (f) {
        fclose(f);
        return 1;
    }
    return 0;
}

/*
 * Opens an output file for binary writing without ever overwriting an
 * existing file.
 *
 *   requested  the name the user asked for with -o ("-" means stdout)
 *   chosen     buffer that receives the name actually used
 *   chosen_cap size of that buffer
 *
 * If "requested" already exists, this tries name_1.ext, name_2.ext, ...
 * (so out.cmp becomes out_1.cmp) until it finds a free name.
 * Returns NULL if the file cannot be opened.
 */
static FILE *open_unique_output(const char *requested, char *chosen, size_t chosen_cap) {
    if (strcmp(requested, "-") == 0) {
        snprintf(chosen, chosen_cap, "-");
        return stdout;
    }
    if (snprintf(chosen, chosen_cap, "%s", requested) >= (int)chosen_cap) return NULL;

    if (output_file_exists(chosen)) {
        /* Find where the file name starts, ignoring any folders before it. */
        const char *name_start = requested;
        const char *slash = strrchr(requested, '/');
        const char *bslash = strrchr(requested, '\\');
        if (slash && bslash) name_start = (slash > bslash ? slash : bslash) + 1;
        else if (slash) name_start = slash + 1;
        else if (bslash) name_start = bslash + 1;

        /* Split into stem and extension, e.g. "out" + ".cmp". */
        const char *dot = strrchr(name_start, '.');
        size_t stem_len = (dot && dot != name_start) ? (size_t)(dot - requested) : strlen(requested);
        const char *ext = requested + stem_len;

        int found = 0;
        for (int n = 1; n < 10000 && !found; ++n) {
            if (snprintf(chosen, chosen_cap, "%.*s_%d%s", (int)stem_len, requested, n, ext) >= (int)chosen_cap) return NULL;
            if (!output_file_exists(chosen)) found = 1;
        }
        if (!found) return NULL;
    }
    return fopen(chosen, "wb");
}

#endif /* OUTPUT_UTIL_H */
