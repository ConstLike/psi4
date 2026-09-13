#!/usr/bin/env python3
"""Author synthetic REKS catalog mini-blobs for the reks_miniblob ctest family.

Emits, under <out_root>:
  w2a/reks_catalog/reks23_u3.bin      width-3 single geminal, toy weight polynomial
  w2b/reks_catalog/reks45_u23.bin     mixed-width (4,5) = 2+3, toy weight polynomial
  w2d/reks_catalog/reks23_u3.bin      w2a shape over 4 configs, a per-sector default SA
                                      pool, and one coupling pair / gamma block /
                                      shared-determinant record
  caps/<case>/reks_catalog/*.bin      deliberately corrupted blobs that must fail
                                      closed at load (validator hardening probes)
  caps/cases.txt                      one manifest line per cap case

The wire ABI (preamble, header field order, struct packs) mirrors reks_arch.h and
reks_catalog/reks_layout.json; the header table is read from that json at import, and
the stamped layout fingerprint is computed from it via gen_layout_hash.py so the blobs
always match the build's REKS_LAYOUT_FINGERPRINT.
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
VERSION = 14
ENDIAN = 0x04030201
# magic, version, endian, reserved (u32 each), then layout fingerprint and blob_size (u64
# each); the reserved word puts both 8-byte values on their own alignment.
PREAMBLE_FMT = "<4I2Q"
PREAMBLE = struct.calcsize(PREAMBLE_FMT)
HEADER_SIZE = 512
DATA_START = PREAMBLE + HEADER_SIZE

# CatalogData fields in struct order (reks_arch.h): every field is 8 bytes wide, the
# offsets and the label-table base unsigned (Q), the counts and byte lengths signed (q).
HEADER_NAMES = _LAYOUT["header"]["fields"]
HEADER_FIELDS = [(n, "Q" if n.startswith("off_") or n == "label_table_off" else "q")
                 for n in HEADER_NAMES]
HEADER_FMT = "<" + "".join(f for _, f in HEADER_FIELDS)
HEADER_STRIDE = 8

assert struct.calcsize(HEADER_FMT) == HEADER_SIZE, "header pack != sizeof(CatalogData)"
assert HEADER_SIZE == _LAYOUT["header"]["size"], \
    "header size drifted from reks_layout.json"

# Bit widths of the packed value-record word (ValueRow, OneOrbRow): coefficient id, then
# FON window length, then window start.
COEFF_BITS = _LAYOUT["value_meta"]["coeff_bits"]
FON_N_BITS = _LAYOUT["value_meta"]["fon_n_bits"]

# Runtime capacity bounds of reks_arch.h; the cap cases step one past them.
KMAX_GEN = 8
KMAX_ACTIVE_ORB = 12
KMAX_GEM_ORB = 8

SECTOR_FMT = "<5i4x11Q"
CONFIG_META_FMT = "<ih2b"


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


def varint_u(u):
    """One plain LEB128 element: seven value bits per byte, low group first."""
    out = bytearray()
    while True:
        byte = u & 0x7F
        u >>= 7
        out.append(byte | 0x80 if u else byte)
        if not u:
            return bytes(out)


def varint(v):
    """One LEB128 zigzag element."""
    return varint_u((v << 1) ^ (v >> 63))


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
        """Append a pool; an empty pool records offset 0, as the generator writes it."""
        if n_field is not None:
            self.h[n_field] = count
        if not data:
            self.off[key] = 0
            return 0
        self._align(align)
        off = DATA_START + len(self.payload)
        self.payload += data
        self.off[key] = off
        if off_field is not None:
            self.h[off_field] = off
        return off

    def size(self):
        return DATA_START + len(self.payload)

    def finish(self, path, lhash):
        self._align(8)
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


def pack_config_dep(mw, gem, n_gen):
    """mw = (off, n); gem = list of n_gen (off, n) pairs, all uint64."""
    vals = [mw[0], mw[1]]
    for off, n in gem:
        vals += [off, n]
    return struct.pack("<%dQ" % (2 + 2 * n_gen), *vals)


def pack_pair_shape(n_e, n_gen):
    """Count tuple of a pair carrying only the microstate-energy channel, in pair-window
    order: damped, the three dependency counts (microstates, one per generation, tiles),
    then the five value-channel counts."""
    return struct.pack("<%di" % (8 + n_gen), 0, 0, *([0] * n_gen), 0, n_e, 0, 0, 0, 0)


def pack_pair_block(msenergy_ref):
    """Varint block of one pair: the length prefix of its (empty) dependency windows,
    then the plain-coded energy channel; the four empty delta-coded channels emit
    nothing."""
    out = bytearray(varint_u(0))
    for L, val_id in msenergy_ref:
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


def config_type_of(name):
    """Type of a synthetic config name: the name minus its trailing running index."""
    end = len(name)
    while end > 0 and name[end - 1].isdigit():
        end -= 1
    if 0 < end < len(name) and name[end - 1] == "_":
        end -= 1
    return name[:end]


def build_blob(path, lhash, spec):
    """Assemble one blob from a case spec. config_deps = per-config (mw_list, gem0_list):
    the microstate-write window and the generation-0 geminal-read window (higher
    generations empty). Pools the header counts by n_geminals / n_configs, and the pools
    whose extent is what their references reach, carry no n_ field.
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
          4, None, "off_geminal_orbitals")

    # Per-config dependency windows (loose int pools), then the ConfigDep records.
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
        dd_records.append(pack_config_dep(mw, gem, n_gen))
    b.add("config_dep", b"".join(dd_records), 8, None, "off_config_dep")

    tiles = spec.get("tiles", ())
    b.add("tile_palette", b"".join(struct.pack("<2i", *t) for t in tiles),
          4, "n_tile_palette", "off_tile_palette", len(tiles))

    b.add("fon_value", b"".join(struct.pack("<3i", *s) for s in spec["fon_values"]),
          4, None, "off_fon_value")
    value_ref = spec["fon_value_ref"]
    b.add("fon_value_ref", struct.pack("<%di" % len(value_ref), *value_ref),
          4, None, "off_fon_value_ref")
    b.add("factor", b"".join(struct.pack("<4i", *f) for f in spec["factors"]),
          4, "n_factor", "off_factor", len(spec["factors"]))
    diag_factor_ref = spec["diag_factor_ref"]
    b.add("diag_factor_ref", struct.pack("<%di" % len(diag_factor_ref), *diag_factor_ref),
          4, None, "off_diag_factor_ref")
    factor_ref = spec.get("factor_ref", ())
    b.add("factor_ref", struct.pack("<%di" % len(factor_ref), *factor_ref),
          4, None, "off_factor_ref")

    # Weight-block pools: the coefficient palette, the two CSR boundary arrays (one
    # entry more than the window count) and the two selector arrays that join them.
    coeffs = spec["coeffs"]
    b.add("coeff_palette", b"".join(struct.pack("<d", c) for c in coeffs),
          8, None, "off_coeff_palette")
    term_window = spec["term_window"]
    b.add("term_window", struct.pack("<%di" % len(term_window), *term_window),
          4, None, "off_term_window")
    term_ref = spec["term_ref"]
    b.add("term_ref", struct.pack("<%di" % len(term_ref), *term_ref),
          4, None, "off_term_ref")
    b.add("cell_index", b"".join(struct.pack("<2i", *c) for c in spec["cell_index"]),
          4, None, "off_cell_index")
    cell_window = spec["cell_window"]
    b.add("cell_window", struct.pack("<%di" % len(cell_window), *cell_window),
          4, None, "off_cell_window")
    cell_ref = spec["cell_ref"]
    b.add("cell_ref", struct.pack("<%di" % len(cell_ref), *cell_ref),
          4, None, "off_cell_ref")
    b.add("weight_cell", b"".join(struct.pack("<2i", *r) for r in spec["weight_cells"]),
          4, None, "off_weight_cell")

    # Coupling value rows: one packed word per row, resolved through the palette.
    msenergy_value = spec.get("msenergy_value", ())
    b.add("msenergy_value",
          b"".join(struct.pack("<q", val_row_word(*r)) for r in msenergy_value),
          8, None, "off_msenergy_value")

    # Pair section: the CSR row pointer over K_i, the three column arrays, the shape
    # palette and one varint block per pair. The row pointer is emitted even with no
    # pairs, so a lookup on any K_i reads an empty row instead of a null table.
    pairs = spec.get("pairs", ())
    row_ptr = csr_row_ptr([p[0] for p in pairs], n_cfg)
    b.add("pair_row_ptr", struct.pack("<%di" % len(row_ptr), *row_ptr),
          4, None, "off_pair_row_ptr")
    b.h["n_pairs"] = len(pairs)
    if pairs:
        shapes = []
        shape_ref = []
        for _, _, msenergy_ref in pairs:
            row = pack_pair_shape(len(msenergy_ref), n_gen)
            if row not in shapes:
                shapes.append(row)
            shape_ref.append(shapes.index(row))
        b.add("pair_key_j", struct.pack("<%di" % len(pairs), *[p[1] for p in pairs]),
              4, None, "off_pair_key_j")
        b.add("pair_shape_ref", struct.pack("<%dI" % len(shape_ref), *shape_ref),
              4, None, "off_pair_shape_ref")
        b.add("pair_shape", b"".join(shapes), 4,
              "n_pair_shape", "off_pair_shape", len(shapes))
        blocks = [pack_pair_block(msenergy_ref) for _, _, msenergy_ref in pairs]
        stream = b.add("pair_stream", b"".join(blocks), 1)
        stream_off, at = [], stream
        for blk in blocks:
            stream_off.append(at)
            at += len(blk)
        b.add("pair_stream_off", struct.pack("<%dQ" % len(stream_off), *stream_off),
              8, None, "off_pair_stream_off")

    # Ordered (signed) transition-RDM blocks and their CSR row pointer over K_i; the
    # row pointer is emitted for every catalog, like the pair row pointer.
    gamma_blocks = spec.get("gamma_blocks", ())
    ptr = csr_row_ptr([r[0] for r in gamma_blocks], n_cfg)
    b.add("gamma_row_ptr", struct.pack("<%di" % len(ptr), *ptr),
          4, None, "off_gamma_row_ptr")
    b.add("gamma_block",
          b"".join(struct.pack("<3i", *r[1:]) for r in gamma_blocks),
          4, "n_gamma_block", "off_gamma_block", len(gamma_blocks))

    # Shared determinants of the derivative-coupling FON channel, held BY DETERMINANT:
    # a row lists the holders of one determinant, a holder names its config and its
    # term, and a term names its coefficient and a window of the shared-det factor pool.
    # The boundary array holds one entry more than it counts rows.
    shared_det_rows = spec.get("shared_det_rows", ())
    if shared_det_rows:
        holders = [h for row in shared_det_rows for h in row]
        ptr = [0]
        for row in shared_det_rows:
            ptr.append(ptr[-1] + len(row))
        b.add("shared_det_row_ptr", struct.pack("<%di" % len(ptr), *ptr),
              4, "n_shared_det_rows", "off_shared_det_row_ptr", len(shared_det_rows))
        b.add("shared_det_holder", b"".join(struct.pack("<2i", *h) for h in holders),
              4, None, "off_shared_det_holder")
        terms = spec["shared_det_terms"]
        b.add("shared_det_term", b"".join(struct.pack("<3i", *t) for t in terms),
              4, None, "off_shared_det_term")
        factors = spec["shared_det_factors"]
        b.add("shared_det_factor", b"".join(struct.pack("<4i", *f) for f in factors),
              4, None, "off_shared_det_factor")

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

    # Label table with the config labels, definitions and the type table (offsets
    # relative to label_table_off), and the per-config ConfigMeta records.
    strtab = bytearray()
    rel = {}

    def intern(text):
        if text not in rel:
            rel[text] = len(strtab)
            strtab.extend(text.encode() + b"\0")
        return rel[text]

    names = spec["config_names"]
    types = []
    for nm in names:
        ty = config_type_of(nm)
        if ty not in types:
            types.append(ty)
    b.add("config_label", struct.pack("<%dI" % len(names), *[intern(nm) for nm in names]),
          4, None, "off_config_label")
    b.add("config_definition",
          struct.pack("<%dI" % len(names), *[intern("def " + nm) for nm in names]),
          4, None, "off_config_definition")
    b.add("config_types", struct.pack("<%dI" % len(types), *[intern(t) for t in types]),
          4, "n_config_types", "off_config_types", len(types))
    b.add("config_meta",
          b"".join(struct.pack(CONFIG_META_FMT, types.index(config_type_of(nm)), 0, 0, 0)
                   for nm in names),
          4, None, "off_config_meta")
    b.add("label_table", bytes(strtab), 1, None, "label_table_off")

    return b.finish(path, lhash), b


def w2a_spec(dims_override=None, config_names=("PPS1",), extra_configs_empty=0):
    """Width-3 single geminal (2,3) u3: C_0(n) = 0.5*n[2] + 1.0*f_interp(n[0]*n[1])."""
    dims = dict(n_configs=1 + extra_configs_empty, n_geminals=1, n_generations=1,
                n_lagrangian_pairs=0, n_active_orbitals=3, n_electrons=2)
    if dims_override:
        dims.update(dims_override)
    return dict(
        dims=dims,
        templates=[(0, 0, 3)],
        geminal_orbitals=[0, 1, 2],
        microstates=[([1, 1, 0], [0, 0, 0])],
        fon_values=[(0, 0, 0), (0, 0, 1), (0, 0, 2)],
        fon_value_ref=[0, 1, 2],
        # F0: kFactorLinear on value ref 2 = n[2], the geminal's dependent occupation;
        # F1: kFactorInterp over the window [0, 2) of value refs, i.e. n[0] * n[1].
        factors=[(0, 2, 0, 0), (2, 0, 0, 2)],
        diag_factor_ref=[0, 1],
        coeffs=[0.5, 1.0],
        term_window=[0, 1, 2],
        term_ref=[0, 0, 1, 1],
        cell_index=[(0, -1)],
        cell_window=[0, 2],
        cell_ref=[0, 0],
        weight_cells=[(0, 1)] + [(0, 0)] * extra_configs_empty,
        config_deps=[([0], [0])] + [([], [])] * extra_configs_empty,
        config_names=config_names,
    )


def w2b_spec():
    """Mixed-width (4,5) = 2+3 u23:
    C_0 = 0.7*p0*q2 + 1.3*sqrt(p0*p1) + 0.9*f_interp(q0*q1)
    with p = geminal 0 (width 2), q = geminal 1 (width 3), all in generation 0."""
    return dict(
        dims=dict(n_configs=1, n_geminals=2, n_generations=1, n_lagrangian_pairs=0,
                  n_active_orbitals=5, n_electrons=4),
        templates=[(0, 0, 2), (0, 2, 3)],
        geminal_orbitals=[0, 1, 2, 3, 4],
        microstates=[([1, 1, 1, 1, 0], [0, 0, 0, 0, 0])],
        fon_values=[(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2)],
        fon_value_ref=[0, 1, 2, 3, 4],
        # F0: linear p0; F1: linear q2 (value ref 4, q's dependent occupation);
        # F2: radical over the window {p0,p1}; F3: f_interp over the window {q0,q1}
        # of the width-3 geminal.
        factors=[(0, 0, 0, 0), (0, 4, 0, 0), (1, 0, 0, 2), (2, 0, 2, 2)],
        diag_factor_ref=[0, 1, 2, 3],
        coeffs=[0.7, 1.3, 0.9],
        term_window=[0, 2, 3, 4],
        term_ref=[0, 0, 1, 1, 2, 2],
        cell_index=[(0, -1)],
        cell_window=[0, 3],
        cell_ref=[0, 0],
        weight_cells=[(0, 1)],
        config_deps=[([0], [0, 1])],
        config_names=("PPS1",),
    )


def w2d_spec():
    """w2a shape over four configs, carrying the wire sections a weight-only blob has
    none of: the sector's default SA pool in an order that does not match
    config_label, one coupling pair (energy channel only), one gamma block and one
    shared determinant with two holders."""
    spec = w2a_spec(config_names=("OSSA1", "PPS1", "OSSB1", "OSSC1"),
                    extra_configs_empty=3)
    spec.update(
        # GLOBAL config indices of PPS1, OSSA1, OSSB1, OSSC1 in that display order.
        sa_default=(1, 0, 2, 3),
        factor_ref=(0,),
        # (coeff_id, fon_off, fon_n): coeff_palette[0] times the FON window factor_ref[0..1).
        msenergy_value=((0, 0, 1),),
        # (K_i, K_j, energy channel as (microstate L, msenergy_value row) pairs).
        pairs=((0, 1, ((0, 0),)),),
        # (K_i, K_j, cell_off, cell_n); K_i is the CSR row and is not stored in the record.
        gamma_blocks=((0, 1, 0, 1),),
        # One determinant held by configs 0 and 1; a holder is (config, term). Both
        # spell it with the same coefficient, so both name term 0.
        shared_det_rows=(((0, 0), (1, 0)),),
        # (coeff_id, fon_off, fon_n): coeff_palette[0] times the one shared-det factor.
        shared_det_terms=((0, 0, 1),),
        # (kind, value_ref, window_off, window_n): kFactorLinear on fon_value_ref[0].
        shared_det_factors=((0, 0, 0, 0),),
    )
    return spec


def scheme2_spec():
    """Two-scheme (2,2)-shaped blob: one width-2 geminal per scheme, each over active
    orbitals (0,1) -- per-scheme width sum == n_active_orbitals (multi-scheme invariant)."""
    return dict(
        dims=dict(n_configs=1, n_geminals=2, n_generations=1, n_lagrangian_pairs=0,
                  n_active_orbitals=2, n_electrons=2),
        templates=[(0, 0, 2), (1, 2, 2)],
        # 5th entry is spare: the two width-2 geminals read [0,2) and [2,4), so a
        # template widened to orb_n=3 still has orb_off+orb_n in bounds.
        geminal_orbitals=[0, 1, 0, 1, 1],
        microstates=[([1, 0], [1, 0])],
        fon_values=[(0, 0, 0)],
        fon_value_ref=[0],
        factors=[(0, 0, 0, 0)],
        diag_factor_ref=[0],
        coeffs=[1.0],
        term_window=[0, 1],
        term_ref=[0, 0],
        cell_index=[(0, -1)],
        cell_window=[0, 1],
        cell_ref=[0, 0],
        weight_cells=[(0, 1)],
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
    # GeminalTemplate 12B (scheme, orb_off, orb_n), FonValue 12B (generation, geminal,
    # orbital), OccupationFactor 16B (kind, value_ref, window_off, window_n).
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
    # Factor 1 of w2a is the f_interp record; its window_n field sits 12 bytes into the
    # 16-byte entry. An interpolating factor reads exactly two orbitals.
    cap("interp_window_ne_2",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["factor"] + 16 + 12, 1),
        expect="kFactorInterp window_n != 2")
    # Factor 0 of w2a is linear; its value_ref sits 4 bytes into the entry.
    cap("linear_ref_negative",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["factor"] + 4, -1),
        expect="kFactorLinear value_ref negative")
    # Factor 2 of w2b is the radical; its window_n field sits 12 bytes into its entry.
    cap("radical_window_empty",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["factor"] + 2 * 16 + 12, 0),
        N=4, M=5, units="2,3", fname="reks45_u23.bin", spec=w2b_spec(),
        expect="kFactorRadical window empty")
    cap("fonvalue_bad_g",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_value"] + 4, 3),
        expect="FonValue geminal index out of range")
    cap("orbital_oob",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["fon_value"] + 2 * 12 + 8, 5),
        expect="FonValue orbital out of geminal width")
    cap("unknown_kind",
        lambda blob, bld, path: patch_i32(blob, path, bld.off["factor"] + 0, 7),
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
        lambda blob, bld, path: patch_i64(blob, path, header_field_off("n_factor"),
                                          100000),
        expect="pool 'factor' out of bounds")

    # n_generations also strides the ConfigDep records, so the widened span must stay
    # inside the blob for the capacity check to be the one that fires.
    def widen_generations(blob, bld, path):
        stride = 16 + 16 * (KMAX_GEN + 1)
        assert bld.h["off_config_dep"] + bld.h["n_configs"] * stride <= bld.size(), \
            "widened config_dep span leaves the blob before the kMaxGen check runs"
        patch_i64(blob, path, header_field_off("n_generations"), KMAX_GEN + 1)

    cap("ngen_gt_max", widen_generations, expect="exceeds kMaxGen")
    # Preamble version stamp (byte 4) set one behind the current wire version.
    cap("version_old",
        lambda blob, bld, path: patch_i32(blob, path, 4, VERSION - 1),
        expect="format version mismatch")
    # A pool the runtime reads as 8-byte records, moved off its alignment.
    cap("coeff_misaligned",
        lambda blob, bld, path: patch_i64(blob, path, header_field_off("off_coeff_palette"),
                                          bld.off["coeff_palette"] - 4),
        expect="pool 'coeff_palette' misaligned")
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
