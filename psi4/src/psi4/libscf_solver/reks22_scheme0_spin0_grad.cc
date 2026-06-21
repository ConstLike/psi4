#include "reks22_scheme0_spin0_grad.h"

namespace psi {
namespace reks {
namespace studio {
namespace grad {
namespace {

// reks22_scheme0_spin0: 3 configs, 4 microstates, 2 nonzero off-diagonal pairs.

// Global product-interned FON pool: every term's (fon_off, fon_n)
// indexes a contiguous window of this array (P1 unify-tables).
constexpr GradFonFactor FON_POOL[] = {
    {kFonSqrt, 0, 0, 0},
    {kFonSqrt, 0, 0, 1},
};

// -- H[0,1]  PPS1 | OSS1
constexpr GradLagrTerm LAGR_0_1[] = {
    {0, 1.0, 0, 1},
    {0, -1.0, 1, 1},
};

// -- H[1,2]  OSS1 | DES1
constexpr GradLagrTerm LAGR_1_2[] = {
    {0, 1.0, 1, 1},
    {0, 1.0, 0, 1},
};

constexpr GradPairEntry GRAD_PAIRS[] = {
    {0, 1, 0, nullptr, 0, nullptr, 0, LAGR_0_1, 2, nullptr, 0, nullptr, 0},
    {1, 2, 0, nullptr, 0, nullptr, 0, LAGR_1_2, 2, nullptr, 0, nullptr, 0},
};

constexpr int N_GRAD_PAIRS = 2;
constexpr int N_FON_POOL = 2;

}  // namespace

GradCatalog make_grad_catalog_reks22_scheme0_spin0() {
    return {2, 3, 4, N_GRAD_PAIRS, GRAD_PAIRS, FON_POOL, N_FON_POOL};
}

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi
