/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2025 The Psi4 Developers.
 *
 * The copyrights for code used from other parties are included in
 * the corresponding files.
 *
 * This file is part of Psi4.
 *
 * Psi4 is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * Psi4 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License along
 * with Psi4; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *
 * @END LICENSE
 */

#ifndef REKS_INPUT_H
#define REKS_INPUT_H

// REKS input reading: the active space, the SA / SI pools and the per-cassette lists resolved from the
// options over a catalog, with the config-pool grammar (config names, bulk tokens, scheme tokens,
// default SA / SI pools).
#include "reks_arch.h"
#include "reks_cassette.h"

#include <vector>

namespace psi {

class Options;

namespace reks {

/// Active space and the catalog load switches.
struct ActiveSpace {
    int N = 0;                 ///< active electrons, REKS [N, M]
    int M = 0;                 ///< active orbitals
    studio::UnitSpec units;    ///< REKS_GEMINAL_WIDTHS; empty = 2-orbital electron geminals
    bool extras_only = false;  ///< SA / SI_REKS_CONFIGS set with every entry empty, SA_REKS_EXTRA set
    bool dress = false;        ///< SI_REKS_DH: the dressed shelf is loaded
};

/// REKS [N, M], molecule multiplicity, REKS_GEMINAL_WIDTHS, extras-only detection and SI_REKS_DH.
ActiveSpace parse_active_space(Options& options, int multiplicity);

/// SA and SI pools of a run resolved against its catalog.
struct InputPlan {
    std::vector<int> run_to_blob;          ///< run sector s -> blob sector; sectors ascend in 2S
    std::vector<int> blob_to_run_sector;   ///< blob sector b -> run sector, -1 outside the run
    std::vector<int> declared_2S;          ///< run sector s -> 2S of its manifold
    std::vector<int> sa_Ks;                ///< SA pool, global K, blocks by ascending manifold
    std::vector<double> sa_weights;        ///< weight of each sa_Ks entry
    std::vector<int> sa_sector_counts;     ///< run sector s -> its number of SA configs
    std::vector<studio::Microstate> extra_microstates;  ///< SA extra determinants [alpha(M) | beta(M)]
    std::vector<double> extra_weights;     ///< weight of each extra determinant
    std::vector<std::vector<int>> si_lists;  ///< SI cassette i -> global K, canonical order
    std::vector<int> si_sectors;           ///< SI cassette i -> run sector
    std::vector<int> si_print_order;       ///< typed cassette t -> canonical cassette
    std::vector<int> si_store;             ///< SI cassette i -> stored-state count; empty when unset
    std::vector<studio::HeffSource> si_source;  ///< SI cassette i -> H_eff source
    std::vector<int> si_window;            ///< SI cassette i -> Spectral window k (0 for Scalar)
};

/// SA_ / SI_REKS_2SPIN, SA_ / SI_REKS_CONFIGS, SA_REKS_EXTRA, SA_REKS_WEIGHTS, SI_REKS_STORE_STATES and
/// SI_REKS_DH_SOURCE / DH_ROOTS (with their REKS_SA_* / REKS_SI_* aliases) over cat, the (N, M) shelf of
/// active. Zero-weight SA members leave the pool, each named at report level 2.
InputPlan resolve_input(Options& options, const studio::Catalog& cat, const ActiveSpace& active);

}  // namespace reks
}  // namespace psi

#endif  // REKS_INPUT_H
