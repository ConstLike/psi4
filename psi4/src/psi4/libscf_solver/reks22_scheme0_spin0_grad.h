#ifndef REKS22_SCHEME0_SPIN0_GRAD_H
#define REKS22_SCHEME0_SPIN0_GRAD_H

#include "reks_studio_grad_types.h"

namespace psi {
namespace reks {
namespace studio {
namespace grad {

// GRADIENT catalog of reks22_scheme0_spin0: off-diagonal SI-element term tables
// (E / Fock / ERI / S channels).  K-order and microstate L-order
// match the reks22_scheme0_spin0 energy catalog.
GradCatalog make_grad_catalog_reks22_scheme0_spin0();

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi

#endif  // REKS22_SCHEME0_SPIN0_GRAD_H
