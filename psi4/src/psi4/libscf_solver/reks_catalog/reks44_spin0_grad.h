#ifndef REKS44_SPIN0_GRAD_H
#define REKS44_SPIN0_GRAD_H

#include "reks_studio_grad_types.h"

namespace psi {
namespace reks {
namespace studio {
namespace grad {

// GRADIENT catalog of reks44_spin0: off-diagonal SI-element term tables
// (E / Fock / ERI / S channels).  K-order and microstate L-order
// match the reks44_spin0 energy catalog.
GradCatalog make_grad_catalog_reks44_spin0();

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi

#endif  // REKS44_SPIN0_GRAD_H
