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

#include "reks_cassette.h"

#include "reks_studio_eval.h"
#include "reks_math.h"

#include "psi4/libpsi4util/exception.h"

#include <algorithm>
#include <cstdint>
#include <memory>
#include <mutex>
#include <numeric>
#include <set>
#include <unordered_map>
#include <utility>

namespace psi {
namespace reks {
namespace studio {

namespace {

template <class T>
std::vector<T> sorted_unique_from_set(const std::set<T>& s) {
    return std::vector<T>(s.begin(), s.end());
}

// Ids stamped in a dense byte map, read out ascending; ids are bounded by the
// catalog (geminals by n_geminals, tiles by n_tile_palette).
std::vector<int> sorted_unique_from_stamps(const std::vector<uint8_t>& stamps) {
    std::vector<int> out;
    for (size_t i = 0; i < stamps.size(); ++i)
        if (stamps[i]) out.push_back(static_cast<int>(i));
    return out;
}

void merge_stamps(std::vector<uint8_t>& dst, const std::vector<uint8_t>& src) {
    for (size_t i = 0; i < dst.size(); ++i) dst[i] |= src[i];
}

// The run-L image of n file microstate ids, sorted ascending, into dst.
void translate_writes(const int* l_run, const int* src, int n, int* dst) {
    for (int j = 0; j < n; ++j) dst[j] = l_run[src[j]];
    std::sort(dst, dst + n);
}

// The diagonal overlap ids of file config k of f, appended to dst.
void append_overlap_rows(const CatalogFile& f, int k, std::vector<int64_t>& dst) {
    const int64_t* rp = f.diag_overlap_row_ptr();
    const size_t at = dst.size();
    const int n = static_cast<int>(rp[k + 1] - rp[k]);
    dst.resize(at + static_cast<size_t>(n));
    f.diag_overlap_ref().gather(rp[k], n, 0, dst.data() + at);
}

// Jet context of a snapshot: widths per FON cell with families, per geminal slot without.
DerivCtx deriv_ctx(double delta, const FONSnapshot& fons, const std::vector<int>& geminal_widths) {
    DerivCtx ctx{ delta, {} };
    for (int gen = 0; gen < kMaxGen; ++gen) ctx.width[gen] = fon_cell_widths(fons, geminal_widths, gen).data();
    return ctx;
}

}  // namespace

void Cassette::install_fon_families(std::vector<std::shared_ptr<const FonFamilies>> per_sector) {
    fon_families_ = std::move(per_sector);
    for (int s = 0; s < n_sectors(); ++s) {
        const FonFamilies& F = *fon_families_[s];
        std::array<std::set<int>, kMaxGen> cells;
        for (int pos : sector_config_pos[s]) {
            const FonFamilies::Family& f = F.of(K_indices[pos]);
            for (int i = f.cell_off; i < f.cell_off + f.cell_n; ++i) cells[F.cells[i].gen].insert(F.cells[i].c);
        }
        for (int gen = 0; gen < kMaxGen; ++gen) sector_gem_active_[s][gen] = sorted_unique_from_set(cells[gen]);
    }
}

/// Records of configs outside the cassette, resolved on first request; each owns its
/// translated writes, so the spans stay valid for the cassette's lifetime.
struct Cassette::MissCache {
    std::mutex                                       mtx;
    std::unordered_map<int, ConfigRecord>            records;
    std::unordered_map<int, std::vector<int>>        writes;
};

Cassette::ConfigRecord Cassette::resolve_record_(const Catalog& cat, int K) {
    const CatalogFile& f = cat.file_of_config(K);
    const int          k = K - f.k_shift;
    ConfigRecord r;
    r.file   = static_cast<int>(&f - cat.shelf().files.data());
    r.weight = f.weight_cell() != nullptr ? f.weight_cell() + k : nullptr;
    r.dep    = resolve_config_dep(f.base, f.config_dep[k]);
    return r;
}

Cassette::ConfigRecord Cassette::record_(int K) const {
    const int i = local_index(K);
    if (i >= 0) return records_[i];
    ConfigRecord r = resolve_record_(catalog_, K);
    const int* l_run = catalog_.shelf().files[r.file].l_run_map();
    if (l_run == nullptr) return r;
    std::lock_guard<std::mutex> lock(miss_->mtx);
    auto it = miss_->records.find(K);
    if (it != miss_->records.end()) return it->second;
    std::vector<int>& w = miss_->writes[K];
    w.resize(r.dep.microstate_writes.size());
    translate_writes(l_run, r.dep.microstate_writes.data(), static_cast<int>(w.size()), w.data());
    r.dep.microstate_writes = IntSpan(w);
    miss_->records.emplace(K, r);
    return r;
}

const int* Cassette::file_l_run() const {
    require_one_sector_("file_l_run");
    return catalog_.file().l_run_map();
}

int Cassette::file_n_microstates() const {
    require_one_sector_("file_n_microstates");
    return static_cast<int>(catalog_.file().n_file_microstates);
}

void Cassette::require_one_sector_(const char* what) const {
    if (sector_span_ < 0)
        throw PSIEXCEPTION(std::string("REKS Cassette::") + what + ": the cassette's configs span "
                           "several spin manifolds, and this reads the pools of one.");
}

namespace {

// Ut[b][a] = prod_u R^u[state_u(x_mem a), state_u(p_mem b)] over the closed units of p, with the unit k_d (if
// >= 0) taking Rd (column-major, order 1 + w(w-1)/2) in place of its R^u.
std::vector<double> family_rotation_t(const FamilyBlocks& F, int p, const FONSnapshot& fons,
                                      const GeminalTemplate* T, int k_d, const std::vector<double>& Rd) {
    const int mx = F.x_size(p), mp = F.p_size(p);
    std::vector<double> Ut(static_cast<size_t>(mx) * mp, 1.0);
    const FamilyFons v = family_fons(fons, F.root[p]);
    for (int k = F.unit_off[p]; k < F.unit_off[p + 1]; ++k) {
        const FamilyBlocks::Unit& u = F.units[k];
        const GeminalTemplate& t = T[u.g];
        const int nc = 1 + u.w * (u.w - 1) / 2;
        const std::vector<double> R =
            k == k_d ? Rd
                     : unit_rotation(reference_fon(t), fons.layers[u.gen][v.id(u.gen, u.g)], default_root_signs(t), u.w);
        const size_t ku = static_cast<size_t>(k - F.unit_off[p]);
        for (int b = 0; b < mp; ++b) {
            const int sb = F.state[static_cast<size_t>(F.p_mem[F.p_off[p] + b]) * FamilyBlocks::kMaxUnits + ku];
            for (int a = 0; a < mx; ++a) {
                const int sa = F.state[static_cast<size_t>(F.x_mem[F.x_off[p] + a]) * FamilyBlocks::kMaxUnits + ku];
                Ut[static_cast<size_t>(b) * mx + a] *= R[static_cast<size_t>(sb) * nc + sa];
            }
        }
    }
    return Ut;
}

}  // namespace

std::vector<double> FamilyBlocks::rotation_t(int p, const FONSnapshot& fons, const GeminalTemplate* T) const {
    return family_rotation_t(*this, p, fons, T, -1, {});
}

std::vector<double> FamilyBlocks::rotation_t_deriv(int p, int k, int comp, const FONSnapshot& fons,
                                                   const GeminalTemplate* T) const {
    const Unit& u = units[k];
    const GeminalTemplate& t = T[u.g];
    const GeminalFON& x = fons.layers[u.gen][unit_cell(p, k, fons)];
    const int nc = 1 + u.w * (u.w - 1) / 2;
    std::vector<double> Rd(static_cast<size_t>(nc) * nc, 0.0);
    for (const int j : {comp, u.w - 1}) {
        GeminalFON e;
        e.n[j] = 1.0;
        e.s.fill(1.0);
        const std::vector<double> Rj = unit_rotation(reference_fon(t), e, default_root_signs(t), u.w);
        const double scale = (j == comp ? 1.0 : -1.0) * x.s[j] / (2.0 * std::sqrt(x.n[j]));
        for (size_t r = 0; r < Rd.size(); ++r) Rd[r] += scale * Rj[r];
    }
    return family_rotation_t(*this, p, fons, T, k, Rd);
}

namespace {

// FamilyBlocks of an SI cassette bound to one sector, over its pool and rotation partners (ascending).
std::shared_ptr<const FamilyBlocks> make_family_blocks(const Cassette& c, const std::vector<int>& partners) {
    const Catalog& cat = c.sector_catalog();
    auto fb = std::make_shared<FamilyBlocks>();
    FamilyBlocks& F = *fb;
    const int n = static_cast<int>(c.K_indices.size());
    F.n = n;
    F.ext_K = c.K_indices;
    F.ext_K.insert(F.ext_K.end(), partners.begin(), partners.end());
    F.n_x = static_cast<int>(F.ext_K.size());
    F.K0 = cat.sector_config_start();
    F.ext_of.assign(static_cast<size_t>(cat.sector_config_count()), -1);
    for (int x = 0; x < F.n_x; ++x) F.ext_of[F.ext_K[x] - F.K0] = x;

    // Families ascend by root; members ascend by K.
    std::vector<int> root_of(static_cast<size_t>(F.n_x));
    for (int x = 0; x < F.n_x; ++x) root_of[x] = cat.family_root(F.ext_K[x]);
    F.root = root_of;
    std::sort(F.root.begin(), F.root.end());
    F.root.erase(std::unique(F.root.begin(), F.root.end()), F.root.end());
    const int nf = F.n_family();
    F.fam.resize(static_cast<size_t>(F.n_x));
    for (int x = 0; x < F.n_x; ++x)
        F.fam[x] = static_cast<int>(std::lower_bound(F.root.begin(), F.root.end(), root_of[x]) - F.root.begin());
    std::vector<int> order(static_cast<size_t>(F.n_x));
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        return F.fam[a] != F.fam[b] ? F.fam[a] < F.fam[b] : F.ext_K[a] < F.ext_K[b];
    });
    F.x_off.assign(static_cast<size_t>(nf) + 1, 0);
    F.p_off.assign(static_cast<size_t>(nf) + 1, 0);
    F.xpos.resize(static_cast<size_t>(F.n_x));
    F.ppos.resize(static_cast<size_t>(n));
    for (int x : order) {
        F.xpos[x] = F.x_off[F.fam[x] + 1]++;
        F.x_mem.push_back(x);
        if (x < n) {
            F.ppos[x] = F.p_off[F.fam[x] + 1]++;
            F.p_mem.push_back(x);
        }
    }
    for (int p = 0; p < nf; ++p) {
        F.x_off[p + 1] += F.x_off[p];
        F.p_off[p + 1] += F.p_off[p];
    }

    // Closed units of a family: the geminal templates of the root's scheme the root holds closed, each at the
    // generation the root reads it in; the states of every member over them.
    const GeminalTemplate* T = cat.geminal_templates();
    F.unit_off.assign(static_cast<size_t>(nf) + 1, 0);
    F.state.assign(static_cast<size_t>(F.n_x) * FamilyBlocks::kMaxUnits, ConfigFamily::kOpenUnit);
    for (int p = 0; p < nf; ++p) {
        const int r = F.root[p];
        const int scheme = cat.config_meta(r).scheme;
        std::vector<int> u_of;
        if (scheme >= 0) {
            const ConfigFamily& rf = cat.config_family(r);
            const ConfigDepView dep = c.config_dep(r);
            int u = 0;
            for (int g = 0; g < cat.n_geminals(); ++g) {
                if (T[g].scheme != scheme) continue;
                if (rf.state[u] != ConfigFamily::kOpenUnit) {
                    int gen = 0;
                    while (std::find(dep.geminal_reads[gen].begin(), dep.geminal_reads[gen].end(), g) ==
                           dep.geminal_reads[gen].end())
                        ++gen;
                    F.units.push_back(FamilyBlocks::Unit{g, gen, T[g].orb_n});
                    u_of.push_back(u);
                }
                ++u;
            }
        }
        F.unit_off[p + 1] = static_cast<int>(F.units.size());
        for (int m = F.x_off[p]; m < F.x_off[p + 1]; ++m) {
            const int x = F.x_mem[m];
            const ConfigFamily& cf = cat.config_family(F.ext_K[x]);
            for (size_t k = 0; k < u_of.size(); ++k)
                F.state[static_cast<size_t>(x) * FamilyBlocks::kMaxUnits + k] = cf.state[u_of[k]];
        }
    }

    // One walk over the ext rows: intra-family pool pairs per row, coupled family pairs (bits p nf + q, p < q)
    // with their damped and overlap flags, pool pairs with an overlap channel.
    const size_t n_bits = static_cast<size_t>(nf) * nf;
    std::vector<uint64_t> coupled((n_bits + 63) / 64, 0), damped(coupled.size(), 0), overlap(coupled.size(), 0);
    std::vector<size_t> n_in(static_cast<size_t>(n), 0);
    std::vector<std::vector<int>> s_partners(static_cast<size_t>(n));
    const PairRowCursor cur0 = c.pair_cursor(0u);
#pragma omp parallel
    {
        PairRowCursor cur = cur0;
#pragma omp for schedule(dynamic, 64)
        for (int x = 0; x < F.n_x; ++x) {
            cur.seek_row(F.ext_K[x]);
            while (cur.next()) {
                const int y = F.ext_index(cur.key_j());
                if (y < 0) continue;
                const coupling::PairShape& sh = cur.shape();
                if (x < n && y < n && sh.n_overlap_ref != 0) s_partners[x].push_back(y);
                if (F.fam[x] == F.fam[y]) {
                    if (x < n && y < n) ++n_in[x];
                    continue;
                }
                const size_t bit = static_cast<size_t>(std::min(F.fam[x], F.fam[y])) * nf + std::max(F.fam[x], F.fam[y]);
                const uint64_t mask = uint64_t{1} << (bit & 63);
#pragma omp atomic update
                coupled[bit >> 6] |= mask;
                if (sh.damped) {
#pragma omp atomic update
                    damped[bit >> 6] |= mask;
                }
                if (sh.n_overlap_ref != 0) {
#pragma omp atomic update
                    overlap[bit >> 6] |= mask;
                }
            }
        }
    }

    // Coupled blocks of each family p, their slot offsets in a row of p and n_ref block offsets.
    F.blk_off.assign(static_cast<size_t>(nf) + 1, 0);
    std::vector<size_t> cross_len(static_cast<size_t>(nf), 0);
    for (int p = 0; p < nf; ++p) {
        for (int q = p + 1; q < nf; ++q) {
            const size_t bit = static_cast<size_t>(p) * nf + q;
            const uint64_t mask = uint64_t{1} << (bit & 63);
            if (!(coupled[bit >> 6] & mask)) continue;
            F.blk_q.push_back(q);
            F.blk_coff.push_back(cross_len[p]);
            F.blk_damped.push_back((damped[bit >> 6] & mask) != 0);
            F.blk_overlap.push_back((overlap[bit >> 6] & mask) != 0);
            F.blk_ref.push_back(F.ref_n);
            F.ref_n += static_cast<size_t>(F.x_size(p)) * F.x_size(q);
            cross_len[p] += static_cast<size_t>(F.p_size(q));
        }
        F.blk_off[p + 1] = F.blk_q.size();
    }
    F.row_ptr.assign(static_cast<size_t>(n) + 1, 0);
    F.cross0.resize(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        F.cross0[i] = F.row_ptr[i] + n_in[i];
        F.row_ptr[i + 1] = F.cross0[i] + cross_len[F.fam[i]];
    }

    // Overlap components of the pool, numbered by the first index they claim.
    std::vector<int> parent(static_cast<size_t>(n));
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&parent](int a) {
        while (parent[a] != a) {
            parent[a] = parent[parent[a]];
            a = parent[a];
        }
        return a;
    };
    for (int i = 0; i < n; ++i)
        for (int j : s_partners[i]) {
            const int ri = find(i), rj = find(j);
            if (ri != rj) parent[ri] = rj;
        }
    std::vector<int> comp_of(static_cast<size_t>(n), -1);
    for (int i = 0; i < n; ++i) {
        const int r = find(i);
        if (comp_of[r] < 0) {
            comp_of[r] = static_cast<int>(F.overlap_comps.size());
            F.overlap_comps.emplace_back();
        }
        F.overlap_comps[comp_of[r]].push_back(i);
    }

    // n_ref: reference_fon of every geminal slot in every generation of the sector.
    for (int gen = 0; gen < cat.sector_n_generations(); ++gen) {
        F.ref_fons.layers[gen].resize(static_cast<size_t>(cat.n_geminals()));
        for (int g = 0; g < cat.n_geminals(); ++g) F.ref_fons.layers[gen][g] = reference_fon(T[g]);
    }
    build_fon_cache(c.factor(), c.n_factor(), c.fon_value(), c.fon_value_ref(), F.ref_fons, c.fon_delta(),
                    F.ref_cache);
    return fb;
}

}  // namespace

// Dependency closure of K_indices: diagonal H[K,K] deps for every K, plus
// (SI role only) off-diagonal H[K_i,K_j] pair deps for every K_i<K_j pair
// present in the catalog. Also folds in any runtime extra determinants and
// builds the sparse w_configs weight table.
Cassette make_cassette(Catalog                 catalog,
                       std::vector<int>          K_indices,
                       std::vector<double>       K_weights,
                       CassetteRole              role,
                       double                    fon_delta,
                       std::vector<Microstate>   extra_microstates,
                       std::vector<double>       extra_weights) {
    Cassette c;
    c.catalog_   = catalog;
    c.fon_delta_ = fon_delta;
    c.K_indices = std::move(K_indices);
    c.K_weights = std::move(K_weights);
    c.extra_microstates = std::move(extra_microstates);
    c.extra_weights     = std::move(extra_weights);

    if (!c.K_indices.empty()) {
        const auto mm = std::minmax_element(c.K_indices.begin(), c.K_indices.end());
        c.K_lo_ = *mm.first;
        c.local_of_.assign(static_cast<size_t>(*mm.second - c.K_lo_ + 1), -1);
        for (int i = 0; i < static_cast<int>(c.K_indices.size()); ++i)
            c.local_of_[c.K_indices[i] - c.K_lo_] = i;
    }

    // The cassette binds the sector its configs lie in; an empty cassette keeps the
    // catalog's, and configs spanning several sectors leave sector_span_ at -1.
    c.sector_span_ = catalog.active_sector();
    if (!c.K_indices.empty()) {
        c.sector_span_ = catalog.sector_of_config(c.K_indices.front());
        for (int K : c.K_indices)
            if (catalog.sector_of_config(K) != c.sector_span_) {
                c.sector_span_ = -1;
                break;
            }
        if (c.sector_span_ >= 0) c.catalog_.bind(c.sector_span_);
    }
    // SI role: weight and pair sections of the configs are loaded into memory up front.
    if (role == CassetteRole::SI) {
        c.prefetch(CatalogFile::Need::weights);
        c.prefetch(CatalogFile::Need::pairs);
    }
    const std::vector<CatalogFile>& files = catalog.shelf().files;
    for (const CatalogFile& f : files) c.file_pools_.push_back(f.block_pools());
    c.miss_ = std::make_shared<Cassette::MissCache>();
    c.records_.reserve(c.K_indices.size());
    for (int K : c.K_indices) c.records_.push_back(Cassette::resolve_record_(catalog, K));
    for (const Cassette::ConfigRecord& r : c.records_)
        if (r.weight)
            raise_weight_depth(c.file_pools_[r.file], r.weight->cell_off, r.weight->cell_n, c.weight_depth_);
    // Microstate writes of configs from a file with its own microstate numbering, in run
    // L and ascending, in one buffer the cassette owns.
    size_t n_translated = 0;
    for (const Cassette::ConfigRecord& r : c.records_)
        if (files[r.file].l_run_map() != nullptr) n_translated += r.dep.microstate_writes.size();
    if (n_translated > 0) {
        auto buf = std::make_shared<std::vector<int>>(n_translated);
        int* at = buf->data();
        for (Cassette::ConfigRecord& r : c.records_) {
            const int* l_run = files[r.file].l_run_map();
            if (l_run == nullptr) continue;
            const int n_w = static_cast<int>(r.dep.microstate_writes.size());
            translate_writes(l_run, r.dep.microstate_writes.data(), n_w, at);
            r.dep.microstate_writes = IntSpan(at, n_w);
            at += n_w;
        }
        c.writes_run_ = std::move(buf);
    }
    // Diagonal overlap ids of every config, in one buffer the cassette owns.
    {
        auto buf = std::make_shared<std::vector<int64_t>>();
        std::vector<size_t> at(c.records_.size() + 1, 0);
        for (size_t i = 0; i < c.records_.size(); ++i) {
            const CatalogFile& f = files[c.records_[i].file];
            append_overlap_rows(f, c.K_indices[i] - f.k_shift, *buf);
            at[i + 1] = buf->size();
        }
        for (size_t i = 0; i < c.records_.size(); ++i)
            c.records_[i].overlap_rows = I64Span(buf->data() + at[i], at[i + 1] - at[i]);
        c.overlap_rows_ = std::move(buf);
    }

    // ms_seen[L] stamps microstate L active; ids are dense in [0, n_microstates). Geminals
    // and tiles stamp the same way over their own catalog-declared universes.
    const size_t n_ms_stamps   = static_cast<size_t>(catalog.n_microstates());
    const size_t n_gem_stamps  = static_cast<size_t>(catalog.n_geminals());
    const size_t n_tile_stamps = static_cast<size_t>(catalog.n_tile_palette());
    std::vector<uint8_t> ms_seen(n_ms_stamps, 0);
    std::array<std::vector<uint8_t>, kMaxGen> gem_seen;
    for (auto& stamps : gem_seen) stamps.assign(n_gem_stamps, 0);
    std::vector<uint8_t> tile_seen(n_tile_stamps, 0);

    // Diagonal contributions: every K in K_indices participates as H[K,K].
    for (const Cassette::ConfigRecord& r : c.records_) {
        const ConfigDepView& d = r.dep;
        for (int L : d.microstate_writes) ms_seen[L] = 1;
        for (int gen = 0; gen < kMaxGen; ++gen)
            for (int g : d.geminal_reads[gen]) gem_seen[gen][g] = 1;
    }

    // SI role, one sector: the rotation partners, members of the pool's families outside the pool, ascending.
    // Their diagonal microstates (a family root's energy) and the microstates and tiles of the pairs that reach
    // them join the dependency union; the geminals they read are the pool's own families' FON cells.
    std::vector<int> partners;
    if (role == CassetteRole::SI && c.sector_span_ >= 0 && !c.K_indices.empty()) {
        const ShelfSector& sec = catalog.sector_entry(c.sector_span_);
        std::vector<int> roots;
        for (int K : c.K_indices) roots.push_back(catalog.family_root(K));
        std::sort(roots.begin(), roots.end());
        roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
        for (int K = sec.config_start; K < sec.config_start + sec.config_count; ++K)
            if (c.local_index(K) < 0 && std::binary_search(roots.begin(), roots.end(), catalog.family_root(K)))
                partners.push_back(K);
        for (int K : partners) {
            const Cassette::ConfigRecord r = Cassette::resolve_record_(catalog, K);
            const int* l_run = files[r.file].l_run_map();
            for (int L : r.dep.microstate_writes) ms_seen[l_run ? l_run[L] : L] = 1;
        }
    }
    auto is_partner = [&partners](int K) { return std::binary_search(partners.begin(), partners.end(), K); };

    // SI role: pair entries H[K_i,K_j] read their dependency microstates, geminals and
    // tiles. Pairs are stored once, in the CSR row of the lower key; one pass over the
    // rows of K_indices and of the partners reaches every pair with both ends among them.
    if (role == CassetteRole::SI) {
        const int n = static_cast<int>(c.K_indices.size());
        const int n_x = n + static_cast<int>(partners.size());
        const size_t n_files = files.size();
        // Pair windows name microstates and tiles in their file's numbering: they are
        // stamped per file in file ids and mapped to run ids once, after the region.
        std::vector<std::vector<uint8_t>> ms_file(n_files);
        std::vector<std::vector<uint8_t>> tile_file(n_files);

        // A row's pairs are independent and every pair is reached once, so rows split
        // across threads; each thread stamps its own maps and folds them in at the end.
        // Row lengths vary by more than an order of magnitude, hence dynamic scheduling.
#pragma omp parallel
        {
            std::vector<std::vector<uint8_t>> ms_local(n_files);
            std::vector<std::vector<uint8_t>> tile_local(n_files);
            std::array<std::vector<uint8_t>, kMaxGen> gem_local;
            for (auto& stamps : gem_local) stamps.assign(n_gem_stamps, 0);
            // Dependency windows are varint-coded in the blob; one cursor per file serves
            // every row of that file, made when the thread first meets the file.
            std::vector<std::unique_ptr<PairRowCursor>> cur(n_files);

#pragma omp for schedule(dynamic, 8)
            for (int x = 0; x < n_x; ++x) {
                const int K = x < n ? c.K_indices[x] : partners[x - n];
                const int fi = x < n ? c.records_[x].file : Cassette::resolve_record_(catalog, K).file;
                if (!cur[fi]) {
                    const CatalogFile& f = files[fi];
                    cur[fi] = std::make_unique<PairRowCursor>(
                        Catalog(&catalog.shelf(), f.sector_begin), PairRowCursor::kDeps);
                    ms_local[fi].assign(static_cast<size_t>(f.n_file_microstates), 0);
                    tile_local[fi].assign(static_cast<size_t>(f.n_file_tiles), 0);
                }
                PairRowCursor& cu = *cur[fi];
                uint8_t* ms = ms_local[fi].data();
                uint8_t* tl = tile_local[fi].data();
                cu.seek_row(K);
                while (cu.next()) {
                    const bool j_pool = c.local_index(cu.key_j()) >= 0;
                    const bool pool_pair = x < n && j_pool;
                    if (!j_pool && !is_partner(cu.key_j())) continue;
                    const PairDepsView& pd = cu.deps();
                    for (int L : pd.microstate_dep) ms[L] = 1;
                    if (pool_pair)
                        for (int gen = 0; gen < kMaxGen; ++gen)
                            for (int g : pd.geminal_dep[gen]) gem_local[gen][g] = 1;
                    for (int t : pd.tile_dep) tl[t] = 1;
                }
            }

#pragma omp critical
            {
                for (size_t f = 0; f < n_files; ++f) {
                    if (ms_local[f].empty()) continue;
                    if (ms_file[f].empty()) {
                        ms_file[f].assign(ms_local[f].size(), 0);
                        tile_file[f].assign(tile_local[f].size(), 0);
                    }
                    merge_stamps(ms_file[f], ms_local[f]);
                    merge_stamps(tile_file[f], tile_local[f]);
                }
                for (int gen = 0; gen < kMaxGen; ++gen)
                    merge_stamps(gem_seen[gen], gem_local[gen]);
            }
        }

        // Dressed SI (dress_hq cells carry no FON factor): a file whose dressing record holds Q determinants and
        // C entries for some config of the cassette adds the microstates and tiles of its dress cells and q_ms,
        // and the FON geminals of those configs' C factors.
        if (catalog.dress()) {
            // win_seen[fi][w]: factor window w of file fi named by a C entry of a cassette config (empty: file
            // not dressed for this cassette).
            std::vector<std::vector<uint8_t>> win_seen(n_files);
            std::vector<ForPool> ce_file(n_files);
            for (int i = 0; i < n; ++i) {
                const size_t fi = static_cast<size_t>(c.records_[i].file);
                const CatalogFile& f = files[fi];
                if (f.hdr.n_dress_q == 0) continue;
                const int64_t* crp = f.dress_c_row_ptr();
                const int k = c.K_indices[i] - f.k_shift;
                if (crp[k + 1] == crp[k]) continue;
                if (win_seen[fi].empty()) {
                    win_seen[fi].assign(static_cast<size_t>(f.hdr.n_dress_factor_window), 0);
                    ce_file[fi] = f.dress_c_entry();
                }
                for (int64_t e = crp[k]; e < crp[k + 1]; ++e) win_seen[fi][ce_file[fi].at(e, 2)] = 1;
            }
            for (size_t fi = 0; fi < n_files; ++fi) {
                if (win_seen[fi].empty()) continue;
                c.has_dressing = true;
                const CatalogFile& f = files[fi];
                const coupling::CouplingPools cp = f.dress_coupling_pools();
                auto stamp = [&](int r) {
                    const FonValue& v = cp.fon_value[cp.fon_value_ref[r]];
                    gem_seen[v.generation][v.geminal] = 1;
                };
                for (size_t w = 0; w < win_seen[fi].size(); ++w) {
                    if (!win_seen[fi][w]) continue;
                    for (int64_t x = cp.factor_window[w]; x < cp.factor_window[w + 1]; ++x) {
                        const OccupationFactor& fac = cp.factor[cp.factor_ref[x]];
                        if (fac.kind == kFactorLinear) stamp(fac.value_ref);
                        for (int j = 0; j < fac.window_n; ++j) stamp(fac.window_off + j);
                    }
                }
                if (ms_file[fi].empty()) {
                    ms_file[fi].assign(static_cast<size_t>(f.n_file_microstates), 0);
                    tile_file[fi].assign(static_cast<size_t>(f.n_file_tiles), 0);
                }
                for (int64_t j = 0; j < f.hdr.n_dress_deps_microstate; ++j)
                    ms_file[fi][f.dress_deps_microstate()[j]] = 1;
                for (int64_t j = 0; j < f.hdr.n_dress_q; ++j) ms_file[fi][f.dress_q_ms()[j]] = 1;
                for (int64_t j = 0; j < f.hdr.n_dress_deps_tile; ++j) tile_file[fi][f.dress_deps_tile()[j]] = 1;
            }
        }

        for (size_t f = 0; f < n_files; ++f) {
            const int* l_run = files[f].l_run_map();
            for (size_t l = 0; l < ms_file[f].size(); ++l)
                if (ms_file[f][l]) ms_seen[l_run ? l_run[l] : static_cast<int>(l)] = 1;
            const bool t_id = files[f].t_run.empty();
            for (size_t t = 0; t < tile_file[f].size(); ++t)
                if (tile_file[f][t]) tile_seen[t_id ? static_cast<int>(t) : files[f].t_run[t]] = 1;
        }
    }

    c.microstates_active = sorted_unique_from_stamps(ms_seen);
    for (int gen = 0; gen < kMaxGen; ++gen)
        c.geminals_active_pool_[gen] = sorted_unique_from_stamps(gem_seen[gen]);
    c.tiles_active = sorted_unique_from_stamps(tile_seen);

    const GeminalTemplate* templates = catalog.geminal_templates();
    const int n_gem = catalog.n_geminals();
    c.geminal_widths.assign(n_gem, 0);
    c.geminal_hole.assign(n_gem, 0);
    for (int g = 0; g < n_gem; ++g) {
        c.geminal_widths[g] = templates[g].orb_n;
        c.geminal_hole[g]   = is_hole_unit(templates[g]) ? 1 : 0;
    }
    // SCF pairs: the gen-0 geminals of the lowest pairing scheme in the pool.
    int scf_scheme = -1;
    for (int g : c.geminals_active_pool_[0])
        if (scf_scheme < 0 || templates[g].scheme < scf_scheme) scf_scheme = templates[g].scheme;
    for (int g : c.geminals_active_pool_[0])
        if (templates[g].scheme == scf_scheme) c.scf_pairs_.push_back(g);
    c.scf_scheme_ = std::max(scf_scheme, 0);
    // Extra L = n_catalog + e exceeds every catalog L, so push_back keeps
    // microstates_active sorted-unique without re-sorting.
    const int n_catalog = catalog.n_microstates();
    const int n_extra   = static_cast<int>(c.extra_microstates.size());
    for (int e = 0; e < n_extra; ++e)
        c.microstates_active.push_back(n_catalog + e);

    c.active_L.assign(n_catalog + n_extra, 0);
    for (int L : c.microstates_active) c.active_L[L] = 1;

    c.w_configs.assign(catalog.n_configs(), 0.0);
    if (!c.K_weights.empty()) {
        for (size_t i = 0; i < c.K_indices.size(); ++i)
            c.w_configs[c.K_indices[i]] = c.K_weights[i];
    }

    // Default single sector: sector 0 owns every config, in K_indices order.
    c.sector_config_pos.assign(1, std::vector<int>(c.K_indices.size()));
    std::iota(c.sector_config_pos[0].begin(), c.sector_config_pos[0].end(), 0);

    // Single-sector per-sector view = the whole-pool aggregate.
    c.sector_gem_active_.assign(1, c.geminals_active_pool_);

    if (role == CassetteRole::SI && c.sector_span_ >= 0 && !c.K_indices.empty())
        c.family_blocks_ = make_family_blocks(c, partners);
    return c;
}

void Cassette::install_sector_partition(std::vector<std::vector<int>> positions,
                                        const std::vector<int>&      n_gen_per_sector) {
    const int n_sec = static_cast<int>(positions.size());
    sector_config_pos = std::move(positions);

    sector_gem_active_.assign(n_sec, std::array<std::vector<int>, kMaxGen>{});
    for (int s = 0; s < n_sec; ++s) {
        std::array<std::set<int>, kMaxGen> gem_sets;
        for (int pos : sector_config_pos[s]) {
            const ConfigDepView& d = records_[pos].dep;
            for (int gen = 0; gen < kMaxGen; ++gen)
                gem_sets[gen].insert(d.geminal_reads[gen].begin(),
                                     d.geminal_reads[gen].end());
        }
        for (int gen = 0; gen < kMaxGen; ++gen)
            sector_gem_active_[s][gen] = sorted_unique_from_set(gem_sets[gen]);
    }

    n_generations_agg_ = 0;
    for (int ng : n_gen_per_sector) n_generations_agg_ = std::max(n_generations_agg_, ng);
}

void Cassette::compute_C_L(int K, const FONSnapshot& fons,
                           std::vector<double>& C_L,
                           const double* fon_cache) const {
    const ConfigRecord r = record_(K);
    if (static_cast<int>(C_L.size()) < catalog_.n_microstates())
        C_L.resize(catalog_.n_microstates());
    for (int L : r.dep.microstate_writes) C_L[L] = 0.0;
    if (!r.weight) return;
    const BlockPools& bp = file_pools_[r.file];
    with_reader_cache(fons, K, fon_cache, [&](const auto& v, const double* fac) {
        eval_weight(bp, r.weight->cell_off, r.weight->cell_n, v, EvalCtx{ fon_delta_, fac }, C_L);
    });
}

void Cassette::compute_weight_derivs(int gen, int K, int g, int comp,
                                     const FONSnapshot& fons,
                                     std::vector<double>& dC,
                                     std::vector<double>& d2C) const {
    const ConfigRecord r = record_(K);
    if (static_cast<int>(dC.size()) < catalog_.n_microstates())
        dC.resize(catalog_.n_microstates());
    if (static_cast<int>(d2C.size()) < catalog_.n_microstates())
        d2C.resize(catalog_.n_microstates());
    for (int L : r.dep.microstate_writes) { dC[L] = 0.0; d2C[L] = 0.0; }
    if (!r.weight) return;
    const DerivCtx dctx = deriv_ctx(fon_delta_, fons, geminal_widths);
    const BlockPools& bp = file_pools_[r.file];
    visit_family_fons(fons, K, [&](const auto& v) {
        eval_weight_deriv(bp, r.weight->cell_off, r.weight->cell_n, v, dctx, gen, g, comp, dC, d2C);
    });
}

void Cassette::compute_mixed_weight_derivs(int K, int gen_i, int g_i, int c_i,
                                           int gen_j, int g_j, int c_j,
                                           const FONSnapshot& fons,
                                           std::vector<double>& d2C_mixed) const {
    const ConfigRecord r = record_(K);
    if (static_cast<int>(d2C_mixed.size()) < catalog_.n_microstates())
        d2C_mixed.resize(catalog_.n_microstates());
    for (int L : r.dep.microstate_writes) d2C_mixed[L] = 0.0;
    // Same DOF twice is not a mixed derivative; distinct comps of one geminal are.
    if (gen_i == gen_j && g_i == g_j && c_i == c_j) return;
    if (!r.weight) return;
    const DerivCtx dctx = deriv_ctx(fon_delta_, fons, geminal_widths);
    const BlockPools& bp = file_pools_[r.file];
    visit_family_fons(fons, K, [&](const auto& v) {
        eval_weight_mixed_deriv(bp, r.weight->cell_off, r.weight->cell_n, v, dctx, gen_i, g_i, c_i, gen_j, g_j,
                                c_j, d2C_mixed);
    });
}

double Cassette::weight_rounding_depth(double margin) const {
    return weight_depth_.fixed + weight_depth_.per_log * std::abs(std::log(margin));
}

// The cell windows come from gamma_blocks(), which holds the cassette to one sector, so
// they are windows of the bound file.
int Cassette::compute_RDM_cells(int K, int64_t cell_off, int cell_n, const FONSnapshot& fons,
                                int N_active, bool transpose, RdmCell* out,
                                const double* fon_cache) const {
    const BlockPools& bp = file_pools_[catalog_.sector_entry(catalog_.active_sector()).file];
    return with_reader_cache(fons, K, fon_cache, [&](const auto& v, const double* fac) {
        return eval_rdm_cells(bp, cell_off, cell_n, v, EvalCtx{ fon_delta_, fac }, N_active, transpose, out);
    });
}

int Cassette::count_RDM_cells(int64_t cell_off, int cell_n, int N_active, unsigned char* seen) const {
    return count_rdm_cells(file_pools_[catalog_.sector_entry(catalog_.active_sector()).file],
                           cell_off, cell_n, N_active, seen);
}

const Catalog& Cassette::sector_catalog() const {
    require_one_sector_("sector_catalog");
    return catalog_;
}

PairRowCursor Cassette::pair_cursor(unsigned what) const {
    require_one_sector_("pair_cursor");
    return PairRowCursor(catalog_, what);
}

const OccupationFactor* Cassette::factor() const {
    require_one_sector_("factor");
    return catalog_.factor();
}

int Cassette::n_factor() const {
    require_one_sector_("n_factor");
    return catalog_.n_factor();
}

const FonValue* Cassette::fon_value() const {
    require_one_sector_("fon_value");
    return catalog_.fon_value();
}

const int* Cassette::fon_value_ref() const {
    require_one_sector_("fon_value_ref");
    return catalog_.fon_value_ref();
}

coupling::CouplingPools Cassette::coupling_pools() const {
    require_one_sector_("coupling_pools");
    return catalog_.coupling_pools();
}

GammaBlocks Cassette::gamma_blocks() const {
    require_one_sector_("gamma_blocks");
    return catalog_.gamma_blocks();
}

GammaBlocks Cassette::spin_gamma_blocks() const {
    require_one_sector_("spin_gamma_blocks");
    return catalog_.spin_gamma_blocks();
}

SharedDets Cassette::shared_dets() const {
    require_one_sector_("shared_dets");
    return catalog_.shared_dets();
}

// The term comes from shared_dets(), which holds the cassette to one sector, so it is a
// row of the bound file.
void Cassette::eval_shared_det_coeff_jet(int64_t term, int K, const FONSnapshot& fons,
                                         int gen, int g, int comp, double& value, double& deriv) const {
    const CatalogFile& f = catalog_.file();
    const DerivCtx dctx = deriv_ctx(fon_delta_, fons, geminal_widths);
    visit_family_fons(fons, K, [&](const auto& v) {
        eval_shared_det_term_jet(f.shared_det_term()[term], f.factor(), f.factor_ref(), f.factor_window(),
                                 f.coeff_palette(), f.fon_value(), f.fon_value_ref(), v, dctx, gen, g, comp, value,
                                 deriv);
    });
}

IntSpan Cassette::config_microstate_writes(int K) const {
    return record_(K).dep.microstate_writes;
}

ConfigDepView Cassette::config_dep(int K) const {
    return record_(K).dep;
}

I64Span Cassette::config_overlap_rows(int K) const { return records_[local_index(K)].overlap_rows; }

const Microstate& Cassette::microstate(int L) const {
    const int n_catalog = catalog_.n_microstates();
    return L < n_catalog ? catalog_.microstates()[L]
                         : extra_microstates[L - n_catalog];
}

std::vector<IntSpan> Cassette::scf_units() const {
    std::vector<IntSpan> units;
    for (int g = 0; g < n_geminals(); ++g)
        if (geminal_templates()[g].scheme == scf_scheme_) units.push_back(geminal_orbital_span(g));
    const IntSpan dbl = doublet_orbitals(scf_scheme_);
    if (!dbl.empty()) units.push_back(dbl);
    return units;
}

std::vector<LagrangianPair> Cassette::lagrangian_pairs() const {
    // o_i = orbitals of the i-th unit of scf_units(). Pairs, each as (min, max):
    //   intra: (o_i[a], o_i[b]), a < b, for every i
    //   cross: for each i < j, (o_i[a], o_j[b]) with a != b first, then a == b
    const std::vector<IntSpan> units = scf_units();
    std::vector<LagrangianPair> pairs;
    auto add = [&](int x, int y) { pairs.push_back({std::min(x, y), std::max(x, y)}); };
    for (const IntSpan& u : units)
        for (int a = 0; a < std::ssize(u); ++a)
            for (int b = a + 1; b < std::ssize(u); ++b) add(u[a], u[b]);
    for (size_t i = 0; i < units.size(); ++i)
        for (size_t j = i + 1; j < units.size(); ++j)
            for (bool same_slot : {false, true})
                for (int a = 0; a < std::ssize(units[i]); ++a)
                    for (int b = 0; b < std::ssize(units[j]); ++b)
                        if ((a == b) == same_slot) add(units[i][a], units[j][b]);
    return pairs;
}

const GeminalTemplate* Cassette::geminal_templates() const {
    return catalog_.geminal_templates();
}

int Cassette::n_catalog_microstates() const { return catalog_.n_microstates(); }
int Cassette::n_active_orbitals()     const { return catalog_.n_active_orbitals(); }
int Cassette::n_geminals()            const { return catalog_.n_geminals(); }
int Cassette::n_generations()         const {
    if (n_generations_agg_ >= 0) return n_generations_agg_;
    return catalog_.sector_n_generations();
}
int Cassette::n_configs()             const { return catalog_.n_configs(); }
int Cassette::n_electrons()           const { return catalog_.n_electrons(); }
int Cassette::n_orbitals_per_geminal() const {
    int widest = 0;
    for (int w : geminal_widths) widest = std::max(widest, w);
    return widest;
}
std::string Cassette::fon_channel(int gen, int g, int run_sector, int scheme) const {
    return fon_channel_name(gen, run_sector, scheme, is_hole(g));
}
const DoubletTemplate* Cassette::doublet(int scheme) const {
    const DoubletTemplate* rows = catalog_.doublet_templates();
    for (int d = 0; d < catalog_.n_doublet_templates(); ++d)
        if (rows[d].scheme == scheme) return &rows[d];
    return nullptr;
}
int Cassette::doublet_aufbau_slot(int scheme) const {
    const DoubletTemplate* d = doublet(scheme);
    return d != nullptr ? studio::doublet_aufbau_slot(*d) : 0;
}
IntSpan Cassette::doublet_orbitals(int scheme) const {
    const DoubletTemplate* d = doublet(scheme);
    if (d == nullptr) return IntSpan{};
    return IntSpan(catalog_.geminal_orbitals() + d->orb_off, d->orb_n);
}

void Cassette::prefetch(CatalogFile::Need need) const {
    if (K_indices.empty()) return;
    const CatalogShelf& shelf = catalog_.shelf();
    // File configs of each shelf sector, ascending.
    std::vector<std::vector<int>> file_K(shelf.sectors.size());
    for (int K : K_indices) {
        const int b = shelf.sector_of_config(K);
        file_K[b].push_back(K - shelf.files[shelf.sectors[b].file].k_shift);
    }
    for (size_t b = 0; b < file_K.size(); ++b) {
        if (file_K[b].empty()) continue;
        std::sort(file_K[b].begin(), file_K[b].end());
        const ShelfSector& s = shelf.sectors[b];
        shelf.files[s.file].prefetch(need, s.file_sector, file_K[b]);
    }
}

const Tile& Cassette::tile(int i) const {
    return catalog_.tile(i);
}

const char* Cassette::config_label(int K) const {
    return catalog_.config_label(K);
}

const char* Cassette::config_definition(int K) const {
    return catalog_.config_definition(K);
}

const char* Cassette::config_type_name(int K) const {
    return catalog_.config_type_name(K);
}

CallSheet build_call_sheet(const Cassette&              sa_cassette,
                       const std::vector<Cassette>& si_cassettes) {
    const int n_active = sa_cassette.n_active_orbitals();

    CallSheet plan;
    const std::vector<int>& sa_active = sa_cassette.microstates_active;

    // Each cassette already folds its pairs' microstate_dep windows (the F_MO carriers of
    // the three-orbital channel) into microstates_active, so the plain union covers
    // every dereferenced microstate.
    std::set<int> union_set(sa_active.begin(), sa_active.end());
    for (const Cassette& e : si_cassettes)
        union_set.insert(e.microstates_active.begin(),
                         e.microstates_active.end());

    std::set<int> bm_set;
    for (int L : union_set) {
        const auto& m = sa_cassette.microstate(L);
        bm_set.insert(base_density_index(m, n_active, /*beta=*/false));
        bm_set.insert(base_density_index(m, n_active, /*beta=*/true));
    }

    std::set<int> sa_bm_set;
    for (int L : sa_active) {
        const auto& m = sa_cassette.microstate(L);
        sa_bm_set.insert(base_density_index(m, n_active, /*beta=*/false));
        sa_bm_set.insert(base_density_index(m, n_active, /*beta=*/true));
    }
    plan.sa_referenced_bitmask = sorted_unique_from_set(sa_bm_set);
    for (int p : bm_set)
        if (!sa_bm_set.count(p)) plan.si_only_bitmask.push_back(p);

    // Active-orbital ERI (r, s) tiles the SI cassettes read, canonical r <= s.
    std::set<std::pair<int,int>> eri_set;
    for (const Cassette& e : si_cassettes)
        for (int t : e.tiles_active) {
            const Tile& tile = e.tile(t);
            eri_set.emplace(std::min(tile.r, tile.s), std::max(tile.r, tile.s));
        }
    plan.eri_pairs  = std::vector<std::pair<int,int>>(eri_set.begin(), eri_set.end());

    return plan;
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
