#!/usr/bin/env python3
"""Author synthetic v4 REKS catalog mini-blobs for the reks_miniblob ctest family.

Emits, under <out_root>:
  w2a/reks_catalog/reks23_u3_spin0.bin    width-3 single geminal, toy weight polynomial
  w2b/reks_catalog/reks45_u23_spin0.bin   mixed-width (4,5) = 2+3, toy weight polynomial
  w2d/reks_catalog/reks23_u3_spin0.bin    w2a shape + 4 configs + non-empty sa_default_names
  caps/<case>/reks_catalog/*.bin          deliberately corrupted blobs that must fail
                                          closed at load (validator hardening probes)
  caps/cases.txt                          one manifest line per cap case

The wire ABI (header field order, struct packs, preamble) mirrors reks_arch.h /
reks_catalog/reks_layout.json; the stamped layout hash is computed from the json via
gen_layout_hash.py so the blobs always match the build's REKS_LAYOUT_HASH.
"""
import os
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen_layout_hash import layout_hash  # noqa: E402

MAGIC = 0x31534B52
VERSION = 4
ENDIAN = 0x04030201
PREAMBLE = 24  # <3IQI>: magic, version (byte 4), endian, layout_hash, blob_size (byte 20)
HEADER_SIZE = 308
DATA_START = PREAMBLE + HEADER_SIZE

# CatalogData fields in struct order (reks_arch.h); i = int32, I = uint32.
HEADER_FIELDS = [
    ("n_microstates", "i"), ("n_configs", "i"), ("n_geminals", "i"),
    ("n_generations", "i"), ("n_lagrangian_pairs", "i"), ("n_active_orbitals", "i"),
    ("n_electrons", "i"), ("scheme", "i"), ("n_orbitals_per_geminal", "i"),
    ("string_table_off", "I"), ("has_si_config_defs", "i"),
    ("off_microstates", "I"), ("off_geminal_templates", "I"),
    ("off_lagrangian_pairs", "I"), ("off_diag_deps", "I"),
    ("off_si_config_names", "I"), ("off_si_config_defs", "I"),
    ("n_delta_specs", "i"), ("off_delta_specs", "I"),
    ("n_b50_pairs", "i"), ("off_b50_pairs", "I"),
    ("n_pairs", "i"), ("off_pairs", "I"),
    ("n_fon_pool", "i"), ("off_fon_pool", "I"),
    ("n_fon_idx", "i"), ("off_fon_idx", "I"),
    ("n_fock_idxpart", "i"), ("off_fock_idxpart", "I"),
    ("n_fock_valpart", "i"), ("off_fock_valpart", "I"),
    ("n_fock_pack", "i"), ("off_fock_pack", "I"),
    ("n_eri_idxpart", "i"), ("off_eri_idxpart", "I"),
    ("n_eri_valpart", "i"), ("off_eri_valpart", "I"),
    ("n_eri_pack", "i"), ("off_eri_pack", "I"),
    ("n_lagr_pool", "i"), ("off_lagr_row_pool", "I"),
    ("n_e_val_pool", "i"), ("off_e_val_pool", "I"),
    ("n_s_row_pool", "i"), ("off_s_row_pool", "I"),
    ("n_weight_elems", "i"), ("off_weight_elems", "I"),
    ("n_fon_slot_pool", "i"), ("off_fon_slot_pool", "I"),
    ("n_fon_slot_idx", "i"), ("off_fon_slot_idx", "I"),
    ("n_diag_fon_idx", "i"), ("off_diag_fon_idx", "I"),
    ("n_cell_pq", "i"), ("off_cell_pq", "I"),
    ("n_cell_win", "i"), ("off_cell_win", "I"),
    ("n_cell_pack", "i"), ("off_cell_pack", "I"),
    ("n_term_coeff", "i"), ("off_term_coeff", "I"),
    ("n_term_win", "i"), ("off_term_win", "I"),
    ("n_term_pack", "i"), ("off_term_pack", "I"),
    ("n_rdm_signed_elems", "i"), ("off_rdm_signed_elems", "I"),
    ("n_sdet_pairs", "i"), ("off_sdet_pairs", "I"),
    ("n_sdet_dets", "i"), ("off_sdet_dets", "I"),
    ("n_geminal_orbitals", "i"), ("off_geminal_orbitals", "I"),
    ("n_doci_c_ref", "i"), ("off_doci_c_ref", "I"),
    ("n_sa_default_names", "i"), ("off_sa_default_names", "I"),
]
HEADER_FMT = "<" + "".join(f for _, f in HEADER_FIELDS)
assert struct.calcsize(HEADER_FMT) == HEADER_SIZE

KMAX_GEN = 5
KMAX_ACTIVE_ORB = 16


def header_field_off(name):
    """Absolute byte offset of a header field inside the blob."""
    off = PREAMBLE
    for n, _ in HEADER_FIELDS:
        if n == name:
            return off
        off += 4
    raise KeyError(name)


class BlobBuilder:
    """Sequential pool emitter: pools are appended from DATA_START with per-pool
    alignment padding; header n_/off_ fields and a pool-offset map are recorded."""

    def __init__(self, dims):
        self.h = {name: 0 for name, _ in HEADER_FIELDS}
        self.h.update(dims)
        self.payload = bytearray()
        self.off = {}  # pool key -> absolute byte offset

    def _align(self, align):
        pos = DATA_START + len(self.payload)
        self.payload += b"\0" * ((-pos) % align)

    def add(self, key, data, align, n_field=None, off_field=None, count=None):
        self._align(align)
        off = DATA_START + len(self.payload)
        self.payload += data
        self.off[key] = off
        if off_field is not None:
            self.h[off_field] = off
        if n_field is not None:
            self.h[n_field] = count
        return off

    def finish(self, path, lhash):
        blob_size = DATA_START + len(self.payload)
        header = struct.pack(HEADER_FMT, *[self.h[name] for name, _ in HEADER_FIELDS])
        pre = struct.pack("<3IQI", MAGIC, VERSION, ENDIAN, lhash, blob_size)
        blob = bytearray(pre + header + bytes(self.payload))
        assert len(blob) == blob_size
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as f:
            f.write(blob)
        return blob


def pack_microstate(alpha, beta):
    """alpha[i]/beta[i] in {0,1} = occupation of active orbital i."""
    a = list(alpha) + [0] * (KMAX_ACTIVE_ORB - len(alpha))
    b = list(beta) + [0] * (KMAX_ACTIVE_ORB - len(beta))
    return struct.pack("<16b16b", *(a + b))


def pack_diag_deps(mw, gem):
    """mw = (off, n); gem = list of kMaxGen (off, n) pairs."""
    vals = [mw[0], mw[1]]
    for off, n in gem:
        vals += [off, n]
    return struct.pack("<%dI" % (2 + 2 * KMAX_GEN), *vals)


def build_blob(path, lhash, dims, templates, geminal_orbitals, microstates,
               fon_slots, fon_slot_idx, fon_factors, diag_fon_idx,
               term_coeffs, term_wins, term_pack, cell_pqs, cell_wins, cell_pack,
               weight_rows, config_deps, config_names, sa_default_names=()):
    """Assemble one v4 blob. config_deps = per-config (mw_list, gem0_list): the
    microstate-write window and the generation-0 geminal-read window (higher
    generations empty). geminal_templates, diag_deps and si_config_names carry no n_
    header field: the loader counts them by n_geminals, n_configs, n_configs.
    Returns (blob bytes, BlobBuilder)."""
    b = BlobBuilder(dims)

    b.add("microstates", b"".join(pack_microstate(a, be) for a, be in microstates),
          1, "n_microstates", "off_microstates", len(microstates))
    b.add("geminal_templates",
          b"".join(struct.pack("<3i", *t) for t in templates),
          4, None, "off_geminal_templates")
    b.add("geminal_orbitals", struct.pack("<%di" % len(geminal_orbitals), *geminal_orbitals),
          4, "n_geminal_orbitals", "off_geminal_orbitals", len(geminal_orbitals))

    # Per-config dependency windows (loose int pools), then the DiagDeps records.
    dd_records = []
    for mw_list, gem0_list in config_deps:
        mw = (0, 0)
        if mw_list:
            off = b.add("dd_mw_%d" % len(dd_records),
                        struct.pack("<%di" % len(mw_list), *mw_list), 4)
            mw = (off, len(mw_list))
        gem = [(0, 0)] * KMAX_GEN
        if gem0_list:
            off = b.add("dd_gem_%d" % len(dd_records),
                        struct.pack("<%di" % len(gem0_list), *gem0_list), 4)
            gem[0] = (off, len(gem0_list))
        dd_records.append(pack_diag_deps(mw, gem))
    b.add("diag_deps", b"".join(dd_records), 4, None, "off_diag_deps")

    b.add("fon_slot_pool", b"".join(struct.pack("<3i", *s) for s in fon_slots),
          4, "n_fon_slot_pool", "off_fon_slot_pool", len(fon_slots))
    b.add("fon_slot_idx", struct.pack("<%di" % len(fon_slot_idx), *fon_slot_idx),
          4, "n_fon_slot_idx", "off_fon_slot_idx", len(fon_slot_idx))
    b.add("fon_pool", b"".join(struct.pack("<4i", *f) for f in fon_factors),
          4, "n_fon_pool", "off_fon_pool", len(fon_factors))
    b.add("diag_fon_idx", struct.pack("<%di" % len(diag_fon_idx), *diag_fon_idx),
          4, "n_diag_fon_idx", "off_diag_fon_idx", len(diag_fon_idx))

    # Weight-block pools (column-store).
    b.add("term_coeff", b"".join(struct.pack("<d", c) for c in term_coeffs),
          8, "n_term_coeff", "off_term_coeff", len(term_coeffs))
    b.add("term_win", b"".join(struct.pack("<2i", *w) for w in term_wins),
          4, "n_term_win", "off_term_win", len(term_wins))
    b.add("term_pack", struct.pack("<%di" % len(term_pack), *term_pack),
          4, "n_term_pack", "off_term_pack", len(term_pack))
    b.add("cell_pq", b"".join(struct.pack("<2i", *c) for c in cell_pqs),
          4, "n_cell_pq", "off_cell_pq", len(cell_pqs))
    b.add("cell_win", b"".join(struct.pack("<2i", *c) for c in cell_wins),
          4, "n_cell_win", "off_cell_win", len(cell_wins))
    b.add("cell_pack", struct.pack("<%di" % len(cell_pack), *cell_pack),
          4, "n_cell_pack", "off_cell_pack", len(cell_pack))
    b.add("weight_elems", b"".join(struct.pack("<4i", *r) for r in weight_rows),
          4, "n_weight_elems", "off_weight_elems", len(weight_rows))

    # String table + name index tables (offsets relative to string_table_off).
    strtab = bytearray()
    rel = {}
    for nm in list(config_names) + list(sa_default_names):
        if nm not in rel:
            rel[nm] = len(strtab)
            strtab += nm.encode() + b"\0"
    b.add("si_config_names",
          struct.pack("<%dI" % len(config_names), *[rel[nm] for nm in config_names]),
          4, None, "off_si_config_names")
    if sa_default_names:
        b.add("sa_default_names",
              struct.pack("<%dI" % len(sa_default_names), *[rel[nm] for nm in sa_default_names]),
              4, "n_sa_default_names", "off_sa_default_names", len(sa_default_names))
    b.add("string_table", bytes(strtab), 1, None, "string_table_off")

    return b.finish(path, lhash), b


def w2a_spec(dims_override=None, config_names=("PPS1",), sa_default_names=(),
             extra_configs_empty=0):
    """Width-3 single geminal (2,3) u3: C_0(n) = 0.5*n[2] + 1.0*f_interp(n[0]*n[1])."""
    dims = dict(n_configs=1 + extra_configs_empty, n_geminals=1, n_generations=1,
                n_lagrangian_pairs=0, n_active_orbitals=3, n_electrons=2, scheme=0,
                n_orbitals_per_geminal=3)
    if dims_override:
        dims.update(dims_override)
    config_deps = [([0], [0])] + [([], [])] * extra_configs_empty
    return dict(
        dims=dims,
        templates=[(0, 0, 3)],
        geminal_orbitals=[0, 1, 2],
        microstates=[([1, 1, 0], [0, 0, 0])],
        fon_slots=[(0, 0, 0), (0, 0, 1), (0, 0, 2)],
        fon_slot_idx=[0, 1, 2],
        # F0: kFonLinear on slot 2 = n[2], the geminal's dependent occupation;
        # F1: kFonFinterp over the 2-slot window {n[0], n[1]}.
        fon_factors=[(0, 2, 0, 0), (2, -1, 0, 2)],
        diag_fon_idx=[0, 1],
        term_coeffs=[0.5, 1.0],
        term_wins=[(0, 1), (1, 1)],
        term_pack=[0, 0, 1, 1],
        cell_pqs=[(0, -1)],
        cell_wins=[(0, 2)],
        cell_pack=[0, 0],
        weight_rows=[(0, -1, 0, 1)],
        config_deps=config_deps,
        config_names=config_names,
        sa_default_names=sa_default_names,
    )


def w2b_spec():
    """Mixed-width (4,5) = 2+3 u23:
    C_0 = 0.7*p0*q2 + 1.3*sqrt(p0*p1) + 0.9*f_interp(q0*q1*q2)
    with p = geminal 0 (width 2), q = geminal 1 (width 3), all in generation 0."""
    return dict(
        dims=dict(n_configs=1, n_geminals=2, n_generations=1, n_lagrangian_pairs=0,
                  n_active_orbitals=5, n_electrons=4, scheme=0, n_orbitals_per_geminal=3),
        templates=[(0, 0, 2), (0, 2, 3)],
        geminal_orbitals=[0, 1, 2, 3, 4],
        microstates=[([1, 1, 1, 1, 0], [0, 0, 0, 0, 0])],
        fon_slots=[(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2)],
        fon_slot_idx=[0, 1, 2, 3, 4],
        # F0: linear p0; F1: linear q2 (slot 4, q's dependent occupation);
        # F2: sqrt over the window {p0,p1}; F3: f_interp over the window {q0,q1,q2}.
        fon_factors=[(0, 0, 0, 0), (0, 4, 0, 0), (1, -1, 0, 2), (2, -1, 2, 3)],
        diag_fon_idx=[0, 1, 2, 3],
        term_coeffs=[0.7, 1.3, 0.9],
        term_wins=[(0, 2), (2, 1), (3, 1)],
        term_pack=[0, 0, 1, 1, 2, 2],
        cell_pqs=[(0, -1)],
        cell_wins=[(0, 3)],
        cell_pack=[0, 0],
        weight_rows=[(0, -1, 0, 1)],
        config_deps=[([0], [0, 1])],
        config_names=("PPS1",),
    )


def scheme2_spec():
    """Two-scheme (2,2)-shaped blob: one width-2 geminal per scheme, each over active
    orbitals (0,1) -- per-scheme width sum == n_active_orbitals (multi-scheme invariant)."""
    return dict(
        dims=dict(n_configs=1, n_geminals=2, n_generations=1, n_lagrangian_pairs=0,
                  n_active_orbitals=2, n_electrons=2, scheme=0, n_orbitals_per_geminal=2),
        templates=[(0, 0, 2), (1, 2, 2)],
        # 5th entry is spare: the two width-2 geminals read [0,2) and [2,4), so a
        # template widened to orb_n=3 still has orb_off+orb_n in bounds.
        geminal_orbitals=[0, 1, 0, 1, 1],
        microstates=[([1, 0], [1, 0])],
        fon_slots=[(0, 0, 0)],
        fon_slot_idx=[0],
        fon_factors=[(0, 0, 0, 0)],
        diag_fon_idx=[0],
        term_coeffs=[1.0],
        term_wins=[(0, 1)],
        term_pack=[0, 0],
        cell_pqs=[(0, -1)],
        cell_wins=[(0, 1)],
        cell_pack=[0, 0],
        weight_rows=[(0, -1, 0, 1)],
        config_deps=[([0], [0])],
        config_names=("PPS1",),
    )


def patch_i32(blob, path, byte_off, value):
    blob = bytearray(blob)
    struct.pack_into("<i", blob, byte_off, value)
    with open(path, "wb") as f:
        f.write(blob)


def main(out_root):
    json_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "reks_catalog", "reks_layout.json")
    lhash = layout_hash(json_path)

    def emit(subdir, fname, spec):
        path = os.path.join(out_root, subdir, "reks_catalog", fname)
        return build_blob(path, lhash, **spec) + (path,)

    emit("w2a", "reks23_u3_spin0.bin", w2a_spec())

    emit("w2b", "reks45_u23_spin0.bin", w2b_spec())

    # sa_default_names in section order, si_config_names deliberately not: the two
    # index spaces must not coincide.
    emit("w2d", "reks23_u3_spin0.bin",
         w2a_spec(config_names=("OSSA1", "PPS1", "OSSB1", "OSSC1"),
                  sa_default_names=("PPS1", "OSSA1", "OSSB1", "OSSC1"),
                  extra_configs_empty=3))

    # Validation-cap probes: one blob per case (w2a unless spec= overrides), corrupted
    # in exactly one way, each in its own sandbox (the catalog registry is path-keyed).
    # Manifest line:
    #   <case> <N> <M> <spin> <units-csv> <expected throw-message substring>
    # Each patch offset below is record-strided from the pool base, 4 bytes per field:
    # GeminalTemplate 12B (scheme, orb_off, orb_n), FonSlot 12B (gen, g, occ_idx),
    # FonFactor 16B (kind, slot, rad_off, rad_n).
    cases = []

    # (N, M, spin, units) must agree with fname: reks{N}{M}_spin{spin}, or
    # reks{N}{M}_u{widths}_spin{spin} when any geminal width != 2.
    def cap(case, mutate, N=2, M=3, spin=0, units="3", fname="reks23_u3_spin0.bin",
            expect="", spec=None):
        subdir = os.path.join("caps", case)
        blob, bld, path = emit(subdir, fname, spec if spec is not None else w2a_spec())
        mutate(blob, bld, path)
        cases.append("%s %d %d %d %s %s" % (case, N, M, spin, units, expect))

    ident = lambda blob, bld, path: None

    # orb_n 9 > kMaxGemOrb, which is 8 (reks_arch.h).
    cap("orb_n_gt_8",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["geminal_templates"] + 8, 9),
        expect="exceeds kMaxGemOrb")
    cap("nactive_gt_16", ident, M=17, fname="reks217_u3_spin0.bin",
        spec=w2a_spec(dims_override=dict(n_active_orbitals=17)),
        expect="exceeds kMaxActiveOrb")
    cap("finterp_win_oob",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_pool"] + 16 + 8, 2),
        expect="kFonFinterp slot window out of fon_slot_idx range")
    cap("linear_slot_oob",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_pool"] + 4, 7),
        expect="kFonLinear slot out of fon_slot_idx range")
    cap("fonslot_bad_g",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_slot_pool"] + 4, 3),
        expect="FonSlot geminal index out of range")
    cap("occ_idx_oob",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_slot_pool"] + 2 * 12 + 8, 5),
        expect="occ_idx out of geminal width")
    cap("slot_idx_oob",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_slot_idx"] + 4, 99),
        expect="fon_slot_idx entry out of slot-pool range")
    cap("unknown_kind",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_pool"] + 0, 7),
        expect="unknown FON factor kind")
    # Kind 3 = kFonDociC, rejected at load.
    cap("docic_kind",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_pool"] + 0, 3),
        expect="kFonDociC factor has no runtime evaluator")
    # Single-scheme catalog: the only geminal's width drops to 2, so it no longer sums to M.
    cap("sum_w_ne_m",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["geminal_templates"] + 8, 2),
        expect="sum of geminal widths of scheme 0")
    # Multi-scheme catalog: scheme 0 still sums to M, only scheme 1's widened slot does not.
    cap("scheme1_sum",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["geminal_templates"] + 12 + 8, 3),
        M=2, units="2,2", fname="reks22_spin0.bin", spec=scheme2_spec(),
        expect="sum of geminal widths of scheme 1")
    # Positive control: unpatched two-scheme blob; the LOADS token asserts load success
    # instead of a throw.
    cap("scheme_ok", ident, M=2, units="2,2", fname="reks22_spin0.bin",
        spec=scheme2_spec(), expect="LOADS")
    cap("pool_oob",
        lambda blob, bld, path: patch_i32(blob, path, header_field_off("n_fon_slot_pool"), 100000),
        expect="pool 'fon_slot_pool' out of bounds")
    cap("ngen_gt_max",
        lambda blob, bld, path: patch_i32(blob, path, header_field_off("n_generations"), 6),
        expect="exceeds kMaxGen")
    # Preamble version stamp (byte 4) set to 3.
    cap("version_v3",
        lambda blob, bld, path: patch_i32(blob, path, 4, 3),
        expect="format version mismatch")

    # Truncated files: below the preamble floor, and below the header floor
    # (blob_size field patched so the preamble's own size check passes).
    def truncate(nbytes, patch_size):
        def mut(blob, bld, path):
            cut = bytearray(blob[:nbytes])
            if patch_size:
                struct.pack_into("<I", cut, 20, nbytes)
            with open(path, "wb") as f:
                f.write(cut)
        return mut

    cap("trunc_preamble", truncate(16, False), expect="truncated preamble")
    cap("trunc_header", truncate(200, True), expect="truncated header")

    manifest = os.path.join(out_root, "caps", "cases.txt")
    os.makedirs(os.path.dirname(manifest), exist_ok=True)
    with open(manifest, "w") as f:
        f.write("\n".join(cases) + "\n")
    print("reks_miniblob_author: wrote w2a, w2b, w2d and %d cap cases under %s"
          % (len(cases), out_root))
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("usage: reks_miniblob_author.py <out_root>", file=sys.stderr)
        sys.exit(2)
    sys.exit(main(sys.argv[1]))
