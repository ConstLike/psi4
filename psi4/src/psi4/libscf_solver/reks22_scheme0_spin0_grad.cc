#include "reks22_scheme0_spin0_grad.h"

namespace psi {
namespace reks {
namespace studio {
namespace grad {
namespace {

// reks22_scheme0_spin0: 3 configs, 4 microstates, 2 nonzero off-diagonal pairs.

// -- H[0,1]  PPS1 | OSS1
constexpr GradFonFactor FONS_0_1[] = {
    {kFonSqrt, 0, 0, 0},
    {kFonSqrt, 0, 0, 1},
};
constexpr GradLagrTerm LAGR_0_1[] = {
    {0, 1.0, 0, 1},
    {0, -1.0, 1, 1},
};

// -- H[1,2]  OSS1 | DES1
constexpr GradFonFactor FONS_1_2[] = {
    {kFonSqrt, 0, 0, 1},
    {kFonSqrt, 0, 0, 0},
};
constexpr GradLagrTerm LAGR_1_2[] = {
    {0, 1.0, 0, 1},
    {0, 1.0, 1, 1},
};

constexpr GradPairEntry GRAD_PAIRS[] = {
    {0, 1, 0, FONS_0_1, nullptr, 0, nullptr, 0, LAGR_0_1, 2, nullptr, 0, nullptr, 0},
    {1, 2, 0, FONS_1_2, nullptr, 0, nullptr, 0, LAGR_1_2, 2, nullptr, 0, nullptr, 0},
};

constexpr int N_GRAD_PAIRS = 2;

}  // namespace

GradCatalog make_grad_catalog_reks22_scheme0_spin0() {
    return {3, 4, N_GRAD_PAIRS, GRAD_PAIRS};
}

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi
