#pragma once

#include <mpi.h>

extern struct sync {
    MPI_Comm comm;
    int rank;
    int size;
} sync;

// Initialize MPI.
void sync_init(int *argc, char ***argv);

// Finalize MPI.
void sync_deinit(void);

// Replace the communicator and refresh rank/size; takes ownership of `comm`.
void sync_reinit(MPI_Comm comm);

// In-place global minimum of each array element.
void sync_min(void *buf, int num, MPI_Datatype type);

// In-place global maximum of each array element.
void sync_max(void *buf, int num, MPI_Datatype type);

// In-place global sum of each array element.
void sync_sum(void *buf, int num, MPI_Datatype type);

// Global dot product of two distributed double arrays.
double sync_dot(const double *lhs, const double *rhs, int num);

// Global L2 norm of a distributed double array.
double sync_norm(const double *buf, int num);

// In-place exclusive prefix sum over the ranks; rank 0 receives zeros.
void sync_prefix(void *buf, int num, MPI_Datatype type);

// Build rank offsets with first entry zero and last entry equal to the global total;
// `buf` must hold `(sync.size + 1) * num` values.
void sync_offsets(const void *val, void *buf, int num, MPI_Datatype type);

// Gather `num` items of `len` values from each rank into `buf` on all ranks.
void sync_gather(const void *val, void *buf, int num, MPI_Datatype type, int len);

// Send a buffer of `num` items to the next rank and replace it with the buffer of the
// previous rank; `cap` is the capacity of the buffer and must be equal on all ranks.
void sync_rotate(void *buf, int *num, int cap, MPI_Datatype type, int len);

// Send to rank `dst` and receive from rank `src` in a single blocking exchange.
void sync_exchange(const void *send, void *recv, int num_send, int num_recv, int dst,
                   int src, MPI_Datatype type, int len);

// Collect the items at the given global indices from an array distributed over all
// ranks in rank order.
void sync_collect(const void *send, void *recv, const long *global, int num_send,
                  int num_recv, MPI_Datatype type, int len);

// Post a non-blocking receive of `num` items of `len` values.
void sync_irecv(MPI_Request *request, void *buf, int num, int rank, int tag,
                MPI_Datatype type, int len);

// Post a non-blocking send of `num` items of `len` values; `buf` must stay unchanged
// until the request completes.
void sync_isend(MPI_Request *request, const void *buf, int num, int rank, int tag,
                MPI_Datatype type, int len);

// Return a committed datatype with the given extent in bytes; frees the input datatype.
MPI_Datatype sync_resized(MPI_Datatype type, MPI_Aint extent);
