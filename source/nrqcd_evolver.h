#ifndef LAPH_NRQCD_EVOLVER_H
#define LAPH_NRQCD_EVOLVER_H

#include "latt_field.h"
#include "quark_action_info.h"
#include <vector>

namespace LaphEnv {

// CPU reference implementation of the NRQCD initial-value evolution.
// This is intentionally separated from the perambulator plumbing so the
// evolution core can later be replaced by GPU kernels without changing I/O.
void evolveNRQCDReference(LattField& prop,
                          const LattField& source,
                          const std::vector<LattField>& gauge,
                          const QuarkActionInfo& qaction,
                          int source_time);

// QUDA-resident GPU implementation.  The gauge field must already be resident
// in QUDA and the host fields retain the existing LapH/QDP layout.
void evolveNRQCDQuda(LattField& prop,
                     const LattField& source,
                     const QuarkActionInfo& qaction,
                     int source_time,
                     QudaInvertParam& invert_param);

// QUDA-resident GPU multi-source batched implementation.
void evolveNRQCDQudaMultiSrc(std::vector<LattField>& props,
                             const std::vector<LattField>& sources,
                             int num_src,
                             const QuarkActionInfo& qaction,
                             int source_time,
                             QudaInvertParam& invert_param);

}

#endif
