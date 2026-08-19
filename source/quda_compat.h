#ifndef QUDA_COMPAT_H
#define QUDA_COMPAT_H

#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include "quda.h"
#include "enum_quda.h"

// 1. Verbosity Management
inline QudaVerbosity& get_global_quda_verbosity_state() {
    static QudaVerbosity v = QUDA_SUMMARIZE;
    return v;
}

inline void setVerbosity(QudaVerbosity v) {
    get_global_quda_verbosity_state() = v;
    setVerbosityQuda(v, "", stdout);
}

inline QudaVerbosity getVerbosity() {
    return get_global_quda_verbosity_state();
}

// 2. quda namespace shims and declarations from libquda.so
namespace quda {
    // Mangled C++ symbols from libquda.so
    int comm_coord(int dir);
    int comm_dim(int dir);

    inline int commCoords(int dir) {
        return comm_coord(dir);
    }

    inline void comm_finalize() {
        endQuda();
    }

    inline void comm_barrier() {
        MPI_Barrier(MPI_COMM_WORLD);
    }

    inline int comm_size() {
        int s = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &s);
        return s;
    }

    inline int comm_rank() {
        int r = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &r);
        return r;
    }

    inline void comm_broadcast(void *data, size_t nbytes, int root = 0) {
        MPI_Bcast(data, static_cast<int>(nbytes), MPI_BYTE, root, MPI_COMM_WORLD);
    }
}

// 3. Error macro
#ifndef errorQuda
#define errorQuda(...) do { \
    fprintf(stderr, "ERROR [QUDA/LAPH]: " __VA_ARGS__); \
    fprintf(stderr, "\n"); \
    exit(EXIT_FAILURE); \
} while(0)
#endif

#endif // QUDA_COMPAT_H
