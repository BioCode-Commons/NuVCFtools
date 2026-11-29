#ifndef NUVCFTOOLS_BGZF_PARALLEL_H
#define NUVCFTOOLS_BGZF_PARALLEL_H

#include "bgzf.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The budget includes the caller and N-1 compression workers.
 * Call bgzf_flush before querying a parallel writer's virtual file offset. */
enum { BGZF_PARALLEL_MAX_THREADS = 256 };
int bgzf_set_threads(BGZF *fp, int threads);
int bgzf_parallel_queue(BGZF *fp);
int bgzf_parallel_flush(BGZF *fp);
void bgzf_parallel_destroy(BGZF *fp);

/* Reuse the serial encoder, including its exact zlib settings and framing. */
int bgzf_compress_block(void *dst, int *dlen, void *src, int slen, int level);

#ifdef __cplusplus
}
#endif
#endif
