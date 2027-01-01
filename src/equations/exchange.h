#pragma once

#include <mpi.h>

#include "equations.h"

typedef struct {
    void *send;
    MPI_Request *req_recv;
    MPI_Request *req_send;
} Exchange;

// Start updating the ghost cells of periodic sides and neighboring ranks with items of
// `len` values; complete with both wait functions.
Exchange equations_exchange(const Equations *eqns, void *buf, int len);

// Wait until the ghost cells are updated.
void equations_exchange_wait_recv(const Equations *eqns, Exchange exchange);

// Wait until the send buffer can be reused, then free it.
void equations_exchange_wait_send(const Equations *eqns, Exchange exchange);
