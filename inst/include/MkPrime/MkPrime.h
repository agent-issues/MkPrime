#ifndef MKPRIME_MKPRIME_H
#define MKPRIME_MKPRIME_H

// MkPrime likelihood kernels for downstream packages.
//
// In DESCRIPTION, `LinkingTo: MkPrime`; then `#include <MkPrime/MkPrime.h>`.
// Everything is header-only C++11 in namespace MkPrime and needs neither R,
// Rcpp nor MkPrime's compiled code. MkPrime's own src/ uses these headers,
// so results agree with MkPrime bit for bit on a given build.
//
//   transition.h     JC(k) / Mk(k) / Mk', MkN and F81 transition kernels
//   models.h         JCModel, JCLumpedModel, MkNModel, F81Model
//   pruning.h        Pruner<Model>: cached pruning, checkpoint / reject,
//                    node marginals (upward pass), edge-aware models
//   scaling.h        CL rescaling: rescale_cl(), add_scaled(), log_scaled()
//   acrv.h           lognormal_rates()
//   corrections.h    relabel_log(), ascertainment_log_correction()
//   ascertainment.h  constant_patterns()
//
// MKPRIME_HEADER_API_VERSION increases on any change to these signatures or
// to their numerical results.
//
// Version 2 (additive; version 1 code compiles and gives the same results):
// edge-aware models (transition_edge()), Pruner::invalidate_edge(),
// Pruner::update_marginals() / node_up() / node_marginals(), and
// transition_transpose() on JCModel, MkNModel and F81Model.
//
// Version 3: Pruner rescales a character's CLs once they fall below 2^-256,
// so log_likelihood() stays finite where version 2 underflowed to -Inf.
// node_cl() and node_up() return the rescaled CLs, with shifts from
// node_shift() and node_up_shift(); log_site_likelihoods() is new.
//
// Version 4 (no change of signature): Pruner::reject() restores the state at
// checkpoint() after an evaluation followed by a change in the number of rate
// categories or nodes; set_tree() keeps set_tip_partials() CLs when the number
// of nodes changes; edges detached from the root, and negative or NaN edge
// lengths, throw std::invalid_argument; lognormal_rates() is finite at any
// finite sd, with results unchanged below an sd of about 37.

#define MKPRIME_HEADER_API_VERSION 4

#include "transition.h"
#include "models.h"
#include "scaling.h"
#include "pruning.h"
#include "acrv.h"
#include "corrections.h"
#include "ascertainment.h"

#endif  // MKPRIME_MKPRIME_H
