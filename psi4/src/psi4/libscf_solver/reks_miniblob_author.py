#!/usr/bin/env python3
"""Author synthetic REKS catalog mini-blobs for the reks_miniblob ctest family.

Emits, under <out_root>:
  w2a/reks_catalog/reks23_u3.bin      width-3 single geminal, toy weight polynomial
  w2b/reks_catalog/reks45_u23.bin     mixed-width (4,5) = 2+3, toy weight polynomial
  w2d/reks_catalog/reks23_u3.bin      w2a shape over 4 configs, a per-sector default SA
                                      pool, and one coupling pair / signed-RDM row /
                                      shared-determinant record
  caps/<case>/reks_catalog/*.bin      deliberately corrupted blobs that must fail
                                      closed at load (validator hardening probes)
  caps/cases.txt                      one manifest line per cap case

The wire ABI (preamble, header field order, struct packs) mirrors reks_arch.h and
reks_catalog/reks_layout.json; the header table below is checked against that json at
import, and the stamped layout hash is computed from it via gen_layout_hash.py so the
blobs always match the build's REKS_LAYOUT_HASH.
"""
import json
import os
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen_layout_hash import layout_hash  # noqa: E402

LAYOUT_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "reks_catalog", "reks_layout.json")
_LAYOUT = json.loads(open(LAYOUT_JSON).read())

MAGIC = 0x31534B52
VERSION = 12
ENDIAN = 0x04030201
# magic, version, endian, reserved (u32 each), then layout_hash and blob_size (u64 each);
# the reserved word puts both 8-byte values on their own alignment.
PREAMBLE_FMT = "<4I2Q"
PREAMBLE = struct.calcsize(PREAMBLE_FMT)
HEADER_SIZE = 728
DATA_START = PREAMBLE + HEADER_SIZE

# CatalogData fields in struct order (reks_arch.h); q = int64 count, Q = uint64 offset
# or byte length. Every field is 8 bytes wide.
HEADER_FIELDS = [
    ("n_microstates", "q"), ("n_configs", "q"), ("n_geminals", "q"),
    ("n_generations", "q"), ("n_lagrangian_pairs", "q"), ("n_active_orbitals", "q"),
    ("n_electrons", "q"), ("scheme", "q"), ("n_orbitals_per_geminal", "q"),
    ("n_geminal_orbitals", "q"),
    ("string_table_off", "Q"), ("has_si_config_defs", "Q"),
    ("off_microstates", "Q"), ("off_geminal_templates", "Q"),
    ("off_geminal_orbitals", "Q"),
    ("off_lagrangian_pairs", "Q"), ("off_diag_deps", "Q"),
    ("off_si_config_names", "Q"), ("off_si_config_defs", "Q"),
    ("n_delta_specs", "q"), ("off_delta_specs", "Q"),
    ("n_pairs", "q"),
    ("n_pair_rows", "q"), ("off_pair_row_ptr", "Q"),
    ("off_pair_key_j", "Q"), ("off_pair_shape", "Q"), ("off_pair_win_off", "Q"),
    ("n_pair_shapes", "q"), ("off_pair_shapes", "Q"),
    ("off_pair_win_data", "Q"), ("pair_win_bytes", "Q"),
    ("n_fon_pool", "q"), ("off_fon_pool", "Q"),
    ("n_fon_idx", "q"), ("off_fon_idx", "Q"),
    ("n_fock_idxpart", "q"), ("off_fock_idxpart", "Q"),
    ("n_fock_valpart", "q"), ("off_fock_valpart", "Q"),
    ("n_fock_pack_rows", "q"), ("off_fock_pack", "Q"), ("fock_pack_bytes", "q"),
    ("n_eri_idxpart", "q"), ("off_eri_idxpart", "Q"),
    ("n_eri_valpart", "q"), ("off_eri_valpart", "Q"),
    ("n_eri_pack_rows", "q"), ("off_eri_pack", "Q"), ("eri_pack_bytes", "q"),
    ("n_lagr_pool", "q"), ("off_lagr_row_pool", "Q"),
    ("n_e_val_pool", "q"), ("off_e_val_pool", "Q"),
    ("n_s_row_pool", "q"), ("off_s_row_pool", "Q"),
    ("n_weight_elems", "q"), ("off_weight_elems", "Q"),
    ("n_rdm_signed_elems", "q"),
    ("n_rdm_signed_rows", "q"), ("off_rdm_signed_row_ptr", "Q"),
    ("off_rdm_signed_elems", "Q"),
    ("n_sdet_rows", "q"), ("off_sdet_row_ptr", "Q"),
    ("n_sdet_holders", "q"), ("off_sdet_holders", "Q"),
    ("n_sdet_term_win", "q"), ("off_sdet_term_win", "Q"),
    ("n_sdet_terms", "q"), ("off_sdet_terms", "Q"),
    ("n_sdet_fon", "q"), ("off_sdet_fon", "Q"),
    ("n_fon_slot_pool", "q"), ("off_fon_slot_pool", "Q"),
    ("n_fon_slot_idx", "q"), ("off_fon_slot_idx", "Q"),
    ("n_diag_fon_idx", "q"), ("off_diag_fon_idx", "Q"),
    ("n_cell_pq", "q"), ("off_cell_pq", "Q"),
    ("n_cell_win", "q"), ("off_cell_win", "Q"),
    ("n_cell_pack", "q"), ("off_cell_pack", "Q"),
    ("n_coeff_pool", "q"), ("off_coeff_pool", "Q"),
    ("n_term_win", "q"), ("off_term_win", "Q"),
    ("n_term_pack", "q"), ("off_term_pack", "Q"),
    ("n_sectors", "q"), ("off_sectors", "Q"),
]
HEADER_FMT = "<" + "".join(f for _, f in HEADER_FIELDS)
HEADER_STRIDE = 8

assert struct.calcsize(HEADER_FMT) == HEADER_SIZE, "header pack != sizeof(CatalogData)"
assert [n for n, _ in HEADER_FIELDS] == _LAYOUT["header"]["fields"], \
    "header field order drifted from reks_layout.json"
assert HEADER_SIZE == _LAYOUT["header"]["size"], \
    "header size drifted from reks_layout.json"

# Bit widths of the packed value-record word (ValRow, LagrTerm): coefficient id, then
# FON window length, then window start.
COEFF_BITS = _LAYOUT["value_meta"]["coeff_bits"]
FON_N_BITS = _LAYOUT["value_meta"]["fon_n_bits"]

# Runtime capacity bounds of reks_arch.h; the cap cases step one past them.
KMAX_GEN = 8
KMAX_ACTIVE_ORB = 12
KMAX_GEM_ORB = 8

SECTOR_FMT = "<5i4x11Q"


def header_field_off(name):
    """Absolute byte offset of a header field inside the blob."""
    off = PREAMBLE
    for n, _ in HEADER_FIELDS:
        if n == name:
            return off
        off += HEADER_STRIDE
    raise KeyError(name)


def val_row_word(coeff_id, fon_off, fon_n):
    """Packed word of one value row: palette id, FON window length, window start."""
    return coeff_id | (fon_n << COEFF_BITS) | (fon_off << (COEFF_BITS + FON_N_BITS))


def varint(v):
    """One LEB128 zigzag element: seven value bits per byte, low group first."""
    u = (v << 1) ^ (v >> 63)
    out = bytearray()
    while True:
        byte = u & 0x7F
        u >>= 7
        out.append(byte | 0x80 if u else byte)
        if not u:
            return bytes(out)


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

    def size(self):
        return DATA_START + len(self.payload)

    def finish(self, path, lhash):
        blob_size = self.size()
        header = struct.pack(HEADER_FMT, *[self.h[name] for name, _ in HEADER_FIELDS])
        pre = struct.pack(PREAMBLE_FMT, MAGIC, VERSION, ENDIAN, 0, lhash, blob_size)
        blob = bytearray(pre + header + bytes(self.payload))
        assert len(blob) == blob_size
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as f:
            f.write(blob)
        return blob


def pack_microstate(alpha, beta, n_orb):
    """alpha[i]/beta[i] in {0,1} = occupation of active orbital i; the record is
    2*n_active_orbitals bytes, the stride the loader derives from the header."""
    a = list(alpha) + [0] * (n_orb - len(alpha))
    b = list(beta) + [0] * (n_orb - len(beta))
    return struct.pack("<%db" % (2 * n_orb), *(a + b))


def pack_diag_deps(mw, gem, n_gen):
    """mw = (off, n); gem = list of n_gen (off, n) pairs, all uint64."""
    vals = [mw[0], mw[1]]
    for off, n in gem:
        vals += [off, n]
    return struct.pack("<%dQ" % (2 + 2 * n_gen), *vals)


def pack_pair_shape(n_e, n_gen):
    """Count tuple of a pair carrying only the energy channel: the six window counts,
    then the dependency counts (fock footprint, one per generation, deltas)."""
    return struct.pack("<%di" % (8 + n_gen), 0, n_e, 0, 0, 0, 0, 0,
                       *([0] * n_gen), 0)


def pack_pair_block(e_pack):
    """Varint block of one pair: the plain-coded energy channel, then the four empty
    delta-coded value channels and the empty dependency windows, which emit nothing."""
    out = bytearray()
    for L, val_id in e_pack:
        out += varint(L) + varint(val_id)
    return bytes(out)


def csr_row_ptr(keys, n_rows):
    """CSR boundary array over n_rows keys: row K spans [ptr[K], ptr[K+1])."""
    ptr = [0] * (n_rows + 1)
    for k in keys:
        ptr[k + 1] += 1
    for k in range(n_rows):
        ptr[k + 1] += ptr[k]
    return ptr


def build_blob(path, lhash, spec):
    """Assemble one blob from a case spec. config_deps = per-config (mw_list, gem0_list):
    the microstate-write window and the generation-0 geminal-read window (higher
    generations empty). geminal_templates, diag_deps and si_config_names carry no n_
    header field: the loader counts them by n_geminals, n_configs, n_configs.
    Returns (blob bytes, BlobBuilder)."""
    dims = spec["dims"]
    n_gen = dims["n_generations"]
    n_orb = dims["n_active_orbitals"]
    n_cfg = dims["n_configs"]
    b = BlobBuilder(dims)

    b.add("microstates",
          b"".join(pack_microstate(a, be, n_orb) for a, be in spec["microstates"]),
          1, "n_microstates", "off_microstates", len(spec["microstates"]))
    b.add("geminal_templates",
          b"".join(struct.pack("<3i", *t) for t in spec["templates"]),
          4, None, "off_geminal_templates")
    orbs = spec["geminal_orbitals"]
    b.add("geminal_orbitals", struct.pack("<%di" % len(orbs), *orbs),
          4, "n_geminal_orbitals", "off_geminal_orbitals", len(orbs))

    # Per-config dependency windows (loose int pools), then the DiagDeps records.
    dd_records = []
    for mw_list, gem0_list in spec["config_deps"]:
        mw = (0, 0)
        if mw_list:
            off = b.add("dd_mw_%d" % len(dd_records),
                        struct.pack("<%di" % len(mw_list), *mw_list), 4)
            mw = (off, len(mw_list))
        gem = [(0, 0)] * n_gen
        if gem0_list:
            off = b.add("dd_gem_%d" % len(dd_records),
                        struct.pack("<%di" % len(gem0_list), *gem0_list), 4)
            gem[0] = (off, len(gem0_list))
        dd_records.append(pack_diag_deps(mw, gem, n_gen))
    b.add("diag_deps", b"".join(dd_records), 8, None, "off_diag_deps")

    b.add("fon_slot_pool", b"".join(struct.pack("<3i", *s) for s in spec["fon_slots"]),
          4, "n_fon_slot_pool", "off_fon_slot_pool", len(spec["fon_slots"]))
    slot_idx = spec["fon_slot_idx"]
    b.add("fon_slot_idx", struct.pack("<%di" % len(slot_idx), *slot_idx),
          4, "n_fon_slot_idx", "off_fon_slot_idx", len(slot_idx))
    b.add("fon_pool", b"".join(struct.pack("<4i", *f) for f in spec["fon_factors"]),
          4, "n_fon_pool", "off_fon_pool", len(spec["fon_factors"]))
    diag_fon_idx = spec["diag_fon_idx"]
    b.add("diag_fon_idx", struct.pack("<%di" % len(diag_fon_idx), *diag_fon_idx),
          4, "n_diag_fon_idx", "off_diag_fon_idx", len(diag_fon_idx))
    fon_idx = spec.get("fon_idx", ())
    if fon_idx:
        b.add("fon_idx", struct.pack("<%di" % len(fon_idx), *fon_idx),
              4, "n_fon_idx", "off_fon_idx", len(fon_idx))

    # Weight-block pools: the coefficient palette, the two CSR boundary arrays (one
    # entry more than the window count) and the two selector packs that join them.
    coeffs = spec["coeffs"]
    b.add("coeff_pool", b"".join(struct.pack("<d", c) for c in coeffs),
          8, "n_coeff_pool", "off_coeff_pool", len(coeffs))
    term_win = spec["term_win"]
    b.add("term_win", struct.pack("<%di" % len(term_win), *term_win),
          4, "n_term_win", "off_term_win", len(term_win) - 1)
    term_pack = spec["term_pack"]
    b.add("term_pack", struct.pack("<%di" % len(term_pack), *term_pack),
          4, "n_term_pack", "off_term_pack", len(term_pack))
    b.add("cell_pq", b"".join(struct.pack("<2i", *c) for c in spec["cell_pqs"]),
          4, "n_cell_pq", "off_cell_pq", len(spec["cell_pqs"]))
    cell_win = spec["cell_win"]
    b.add("cell_win", struct.pack("<%di" % len(cell_win), *cell_win),
          4, "n_cell_win", "off_cell_win", len(cell_win) - 1)
    cell_pack = spec["cell_pack"]
    b.add("cell_pack", struct.pack("<%di" % len(cell_pack), *cell_pack),
          4, "n_cell_pack", "off_cell_pack", len(cell_pack))
    b.add("weight_elems", b"".join(struct.pack("<2i", *r) for r in spec["weight_rows"]),
          4, "n_weight_elems", "off_weight_elems", len(spec["weight_rows"]))

    # Coupling value rows: one packed word per row, resolved through the palette.
    e_val_rows = spec.get("e_val_rows", ())
    if e_val_rows:
        b.add("e_val_pool",
              b"".join(struct.pack("<q", val_row_word(*r)) for r in e_val_rows),
              8, "n_e_val_pool", "off_e_val_pool", len(e_val_rows))

    # Pair section: the CSR row pointer over K_i, the three column arrays, the shape
    # palette and one varint window block per pair. The row pointer is emitted even
    # with no pairs, so a lookup on any K_i reads an empty row instead of a null table.
    pairs = spec.get("pairs", ())
    row_ptr = csr_row_ptr([p[0] for p in pairs], n_cfg)
    b.add("pair_row_ptr", struct.pack("<%di" % len(row_ptr), *row_ptr),
          4, "n_pair_rows", "off_pair_row_ptr", len(row_ptr))
    if pairs:
        shapes = []
        shape_id = []
        for _, _, e_pack in pairs:
            row = pack_pair_shape(len(e_pack), n_gen)
            if row not in shapes:
                shapes.append(row)
            shape_id.append(shapes.index(row))
        b.add("pair_key_j", struct.pack("<%di" % len(pairs), *[p[1] for p in pairs]),
              4, "n_pairs", "off_pair_key_j", len(pairs))
        b.add("pair_shape", struct.pack("<%dI" % len(shape_id), *shape_id),
              4, None, "off_pair_shape")
        b.add("pair_shapes", b"".join(shapes), 4,
              "n_pair_shapes", "off_pair_shapes", len(shapes))
        blocks = [pack_pair_block(e_pack) for _, _, e_pack in pairs]
        win_data = b.add("pair_win_data", b"".join(blocks), 1,
                         None, "off_pair_win_data")
        b.h["pair_win_bytes"] = sum(len(x) for x in blocks)
        win_off, at = [], win_data
        for blk in blocks:
            win_off.append(at)
            at += len(blk)
        b.add("pair_win_off", struct.pack("<%dQ" % len(win_off), *win_off),
              8, None, "off_pair_win_off")

    # Ordered (signed) transition-RDM rows and their CSR row pointer over K_i.
    rdm_rows = spec.get("rdm_rows", ())
    if rdm_rows:
        ptr = csr_row_ptr([r[0] for r in rdm_rows], n_cfg)
        b.add("rdm_signed_row_ptr", struct.pack("<%di" % len(ptr), *ptr),
              4, "n_rdm_signed_rows", "off_rdm_signed_row_ptr", len(ptr))
        b.add("rdm_signed_elems",
              b"".join(struct.pack("<3i", *r[1:]) for r in rdm_rows),
              4, "n_rdm_signed_elems", "off_rdm_signed_elems", len(rdm_rows))

    # Shared determinants of the derivative-coupling FON channel, held BY DETERMINANT:
    # a row lists the holders of one determinant, a holder names its config and its term
    # window, a window spans the sdet term pool and a term the sdet FON pool. Both
    # boundary arrays hold one entry more than they count.
    sdet_rows = spec.get("sdet_rows", ())
    if sdet_rows:
        holders = [h for row in sdet_rows for h in row]
        ptr = [0]
        for row in sdet_rows:
            ptr.append(ptr[-1] + len(row))
        b.add("sdet_row_ptr", struct.pack("<%di" % len(ptr), *ptr),
              4, "n_sdet_rows", "off_sdet_row_ptr", len(sdet_rows))
        b.add("sdet_holders", b"".join(struct.pack("<2i", *h) for h in holders),
              4, "n_sdet_holders", "off_sdet_holders", len(holders))
        term_win = spec["sdet_term_win"]
        b.add("sdet_term_win", struct.pack("<%di" % len(term_win), *term_win),
              4, "n_sdet_term_win", "off_sdet_term_win", len(term_win) - 1)
        sdet_terms = spec["sdet_terms"]
        b.add("sdet_terms", b"".join(struct.pack("<3i", *t) for t in sdet_terms),
              4, "n_sdet_terms", "off_sdet_terms", len(sdet_terms))
        sdet_fon = spec["sdet_fon"]
        b.add("sdet_fon", b"".join(struct.pack("<4i", *f) for f in sdet_fon),
              4, "n_sdet_fon", "off_sdet_fon", len(sdet_fon))

    # Sector table: one spin manifold covering the whole config block. Its default SA
    # pool holds GLOBAL config indices; every pool origin is zero in a single-sector blob.
    sa_default = spec.get("sa_default", ())
    sa_off = 0
    if sa_default:
        sa_off = b.add("sa_default", struct.pack("<%di" % len(sa_default), *sa_default), 4)
    b.add("sectors",
          struct.pack(SECTOR_FMT, 0, 0, n_cfg, n_gen, len(sa_default), sa_off,
                      *([0] * 10)),
          8, "n_sectors", "off_sectors", 1)

    # String table + the config-name index (offsets relative to string_table_off).
    strtab = bytearray()
    rel = {}
    for nm in spec["config_names"]:
        if nm not in rel:
            rel[nm] = len(strtab)
            strtab += nm.encode() + b"\0"
    names = spec["config_names"]
    b.add("si_config_names",
          struct.pack("<%dI" % len(names), *[rel[nm] for nm in names]),
          4, None, "off_si_config_names")
    b.add("string_table", bytes(strtab), 1, None, "string_table_off")

    return b.finish(path, lhash), b


def w2a_spec(dims_override=None, config_names=("PPS1",), extra_configs_empty=0):
    """Width-3 single geminal (2,3) u3: C_0(n) = 0.5*n[2] + 1.0*f_interp(n[0]*n[1])."""
    dims = dict(n_configs=1 + extra_configs_empty, n_geminals=1, n_generations=1,
                n_lagrangian_pairs=0, n_active_orbitals=3, n_electrons=2, scheme=0,
                n_orbitals_per_geminal=3)
    if dims_override:
        dims.update(dims_override)
    return dict(
        dims=dims,
        templates=[(0, 0, 3)],
        geminal_orbitals=[0, 1, 2],
        microstates=[([1, 1, 0], [0, 0, 0])],
        fon_slots=[(0, 0, 0), (0, 0, 1), (0, 0, 2)],
        fon_slot_idx=[0, 1, 2],
        # F0: kFonLinear on slot 2 = n[2], the geminal's dependent occupation;
        # F1: kFonFinterp on the sub-pair named by slot 0, i.e. n[0] * n[1].
        fon_factors=[(0, 2, 0, 0), (2, 0, 0, 0)],
        diag_fon_idx=[0, 1],
        coeffs=[0.5, 1.0],
        term_win=[0, 1, 2],
        term_pack=[0, 0, 1, 1],
        cell_pqs=[(0, -1)],
        cell_win=[0, 2],
        cell_pack=[0, 0],
        weight_rows=[(0, 1)] + [(0, 0)] * extra_configs_empty,
        config_deps=[([0], [0])] + [([], [])] * extra_configs_empty,
        config_names=config_names,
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
        # F2: sqrt over the window {p0,p1}; F3: f_interp on the sub-pair named by
        # slot 2, i.e. q0 * q1 of the width-3 geminal.
        fon_factors=[(0, 0, 0, 0), (0, 4, 0, 0), (1, -1, 0, 2), (2, 2, 0, 0)],
        diag_fon_idx=[0, 1, 2, 3],
        coeffs=[0.7, 1.3, 0.9],
        term_win=[0, 2, 3, 4],
        term_pack=[0, 0, 1, 1, 2, 2],
        cell_pqs=[(0, -1)],
        cell_win=[0, 3],
        cell_pack=[0, 0],
        weight_rows=[(0, 1)],
        config_deps=[([0], [0, 1])],
        config_names=("PPS1",),
    )


def w2d_spec():
    """w2a shape over four configs, carrying the wire sections a weight-only blob has
    none of: the sector's default SA pool in an order that does not match
    si_config_names, one coupling pair (energy channel only), one ordered
    transition-RDM row and one shared determinant with two holders."""
    spec = w2a_spec(config_names=("OSSA1", "PPS1", "OSSB1", "OSSC1"),
                    extra_configs_empty=3)
    spec.update(
        # GLOBAL config indices of PPS1, OSSA1, OSSB1, OSSC1 in that display order.
        sa_default=(1, 0, 2, 3),
        fon_idx=(0,),
        # (coeff_id, fon_off, fon_n): coeff_pool[0] times the FON window fon_idx[0..1).
        e_val_rows=((0, 0, 1),),
        # (K_i, K_j, energy channel as (microstate L, e_val_pool row) pairs).
        pairs=((0, 1, ((0, 0),)),),
        # (K_i, K_j, cell_off, cell_n); K_i is the CSR row and is not stored in the record.
        rdm_rows=((0, 1, 0, 1),),
        # One determinant held by configs 0 and 1; a holder is (config, term_win). Both
        # spell it with the same coefficient, so both name window 0.
        sdet_rows=(((0, 0), (1, 0)),),
        # CSR boundaries of the term windows: window 0 is the one term below.
        sdet_term_win=(0, 1),
        # (coeff_id, fon_off, fon_n): coeff_pool[0] times the one sdet FON factor.
        sdet_terms=((0, 0, 1),),
        # (kind, slot, rad_off, rad_n): kFonLinear on fon_slot_idx[0], the p occupation.
        sdet_fon=((0, 0, 0, 0),),
    )
    return spec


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
        coeffs=[1.0],
        term_win=[0, 1],
        term_pack=[0, 0],
        cell_pqs=[(0, -1)],
        cell_win=[0, 1],
        cell_pack=[0, 0],
        weight_rows=[(0, 1)],
        config_deps=[([0], [0])],
        config_names=("PPS1",),
    )


def patch_i32(blob, path, byte_off, value):
    blob = bytearray(blob)
    struct.pack_into("<i", blob, byte_off, value)
    with open(path, "wb") as f:
        f.write(blob)


def patch_i64(blob, path, byte_off, value):
    blob = bytearray(blob)
    struct.pack_into("<q", blob, byte_off, value)
    with open(path, "wb") as f:
        f.write(blob)


def main(out_root):
    lhash = layout_hash(LAYOUT_JSON)

    def emit(subdir, fname, spec):
        path = os.path.join(out_root, subdir, "reks_catalog", fname)
        return build_blob(path, lhash, spec) + (path,)

    emit("w2a", "reks23_u3.bin", w2a_spec())

    emit("w2b", "reks45_u23.bin", w2b_spec())

    emit("w2d", "reks23_u3.bin", w2d_spec())

    # Validation-cap probes: one blob per case (w2a unless spec= overrides), corrupted
    # in exactly one way, each in its own sandbox (the catalog registry is path-keyed).
    # Manifest line:
    #   <case> <N> <M> <spin> <units-csv> <expected throw-message substring>
    # Each patch offset below is record-strided from the pool base, 4 bytes per field:
    # GeminalTemplate 12B (scheme, orb_off, orb_n), FonSlot 12B (gen, g, occ_idx),
    # FonFactor 16B (kind, slot, rad_off, rad_n).
    cases = []

    # (N, M, spin, units) must agree with fname: reks{N}{M}, or reks{N}{M}_u{widths}
    # when any geminal width != 2. The spin manifolds live inside the blob as sectors.
    def cap(case, mutate, N=2, M=3, spin=0, units="3", fname="reks23_u3.bin",
            expect="", spec=None):
        subdir = os.path.join("caps", case)
        blob, bld, path = emit(subdir, fname, spec if spec is not None else w2a_spec())
        mutate(blob, bld, path)
        cases.append("%s %d %d %d %s %s" % (case, N, M, spin, units, expect))

    ident = lambda blob, bld, path: None

    # orb_n one past kMaxGemOrb.
    cap("orb_n_gt_8",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["geminal_templates"] + 8,
                                          KMAX_GEM_ORB + 1),
        expect="exceeds kMaxGemOrb")
    cap("nactive_gt_12", ident, M=KMAX_ACTIVE_ORB + 1, fname="reks213_u3.bin",
        spec=w2a_spec(dims_override=dict(n_active_orbitals=KMAX_ACTIVE_ORB + 1)),
        expect="exceeds kMaxActiveOrb")
    # Factor 1 of w2a is the f_interp record; its slot field sits 4 bytes into the
    # 16-byte entry. Out of the slot pool, then naming the geminal's last occupation,
    # which has no next orbital to complete its sub-pair.
    cap("finterp_slot_oob",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_pool"] + 16 + 4, 7),
        expect="kFonFinterp slot out of fon_slot_idx range")
    cap("finterp_no_partner",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_pool"] + 16 + 4, 2),
        expect="kFonFinterp sub-pair has no partner orbital inside its geminal")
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
    # Single-scheme catalog: the only geminal's width drops to 2, so it no longer sums to M.
    cap("sum_w_ne_m",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["geminal_templates"] + 8, 2),
        expect="sum of geminal widths of scheme 0")
    # Multi-scheme catalog: scheme 0 still sums to M, only scheme 1's widened slot does not.
    cap("scheme1_sum",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["geminal_templates"] + 12 + 8, 3),
        M=2, units="2,2", fname="reks22.bin", spec=scheme2_spec(),
        expect="sum of geminal widths of scheme 1")
    # Positive control: unpatched two-scheme blob; the LOADS token asserts load success
    # instead of a throw.
    cap("scheme_ok", ident, M=2, units="2,2", fname="reks22.bin",
        spec=scheme2_spec(), expect="LOADS")
    cap("pool_oob",
        lambda blob, bld, path: patch_i64(blob, path, header_field_off("n_fon_slot_pool"),
                                          100000),
        expect="pool 'fon_slot_pool' out of bounds")

    # n_generations also strides the DiagDeps records, so the widened span must stay
    # inside the blob for the capacity check to be the one that fires.
    def widen_generations(blob, bld, path):
        stride = 16 + 16 * (KMAX_GEN + 1)
        assert bld.h["off_diag_deps"] + bld.h["n_configs"] * stride <= bld.size(), \
            "widened diag_deps span leaves the blob before the kMaxGen check runs"
        patch_i64(blob, path, header_field_off("n_generations"), KMAX_GEN + 1)

    cap("ngen_gt_max", widen_generations, expect="exceeds kMaxGen")
    # Preamble version stamp (byte 4) set one behind the current wire version.
    cap("version_old",
        lambda blob, bld, path: patch_i32(blob, path, 4, VERSION - 1),
        expect="format version mismatch")
    # A pool the runtime reads as 8-byte records, moved off its alignment.
    cap("coeff_misaligned",
        lambda blob, bld, path: patch_i64(blob, path, header_field_off("off_coeff_pool"),
                                          bld.off["coeff_pool"] - 4),
        expect="pool 'coeff_pool' misaligned")
    # A default-SA entry is a GLOBAL config index and is range-checked at load.
    cap("sa_default_oob",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["sa_default"], 4),
        spec=w2d_spec(), expect="sa_default config index out of range")

    # Truncated files: below the preamble floor, and below the header floor
    # (blob_size field patched so the preamble's own size check passes).
    def truncate(nbytes, patch_size):
        def mut(blob, bld, path):
            cut = bytearray(blob[:nbytes])
            if patch_size:
                struct.pack_into("<Q", cut, 24, nbytes)
            with open(path, "wb") as f:
                f.write(cut)
        return mut

    cap("trunc_preamble", truncate(PREAMBLE - 8, False), expect="truncated preamble")
    cap("trunc_header", truncate(PREAMBLE + HEADER_SIZE - 8, True), expect="truncated header")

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
