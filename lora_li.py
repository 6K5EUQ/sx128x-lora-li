# SPDX-License-Identifier: GPL-3.0-only
"""Semtech SX128x LoRa long-interleaving (LI) coding: encoder and decoder.

The SX1280/SX1281 offer "long interleaving" coding rates (CR 4/5LI, 4/6LI,
4/8LI) that standard LoRa decoders do not handle. This module generates the
LI coding map algorithmically for CR 4/6LI and 4/8LI, implicit header, no
LoRa CRC, SF5-SF8. In GF(2):

    O = c XOR G . p

p  payload bits, LSB first per byte (payload_bytes * 8)
O  symbol bits: for each data symbol, gray_decode((bin - 1) mod 2^SF), LSB first
c  additive constant (the output for an all-zero payload)
G  generator matrix, len(O) x len(p)

H is a left inverse of G (p = H . (O XOR c)); P is a parity-check matrix
(P . (O XOR c) = 0 for every valid codeword).

How the map is built (see docs/how-it-works.md):
  1. Hamming planes per nibble: d0..d3, then cr_den-4 parity planes from the
     list pA=d0^d1^d2, pC=d1^d2^d3, pB=d0^d1^d3, pD=d0^d2^d3 (4/6LI uses pA,pC).
  2. Plane-major serialization over the whole packet (the "long" interleaving).
  3. Placement into the symbol grid, symbol-major. SF<=6: the first 2 symbols
     are reserved (zero). SF>=7: columns 0,1 of the first 8 symbols are
     reserved (column 0 zero, column 1 = XOR of that symbol's other bits).
     Leftover slots repeat the stream from index 1.
  4. Per-symbol stride-2 suffix XOR (gray decoding applied twice).
  c = G . p0 for a fixed byte sequence p0 truncated to payload_bytes.
"""
import numpy as np

__all__ = ["build", "encode", "decode", "gray_decode"]

# additive-constant payload, truncated to payload_bytes (c = G . p0); measured, origin unknown
_P0_SEQ = bytes.fromhex("fffefcf8f0e1c2850b172f5ebc")

# parity planes after the 4 data planes, by the data bit each one leaves out: pA, pC, pB, pD
_PARITY_EXCL = [3, 0, 2, 1]

_HDR_SYMS = 8      # SF>=7: leading symbols whose columns 0,1 are reserved
_LOW_SF_MAX = 6    # SF<=6: SX128x low-SF arrangement (first 2 symbols reserved)


def gray_decode(x):
    m = x
    while x > 0:
        x >>= 1
        m ^= x
    return m


def _plane_major_stream(payload_bytes, cr_den):
    """Payload-bit index lists, plane-major: [d0,d1,d2,d3, parities...] x nibbles."""
    nnib = payload_bytes * 2
    stream = []
    for plane in range(cr_den):
        for n in range(nnib):
            dbits = [4 * n + i for i in range(4)]
            if plane < 4:
                stream.append([dbits[plane]])
            else:
                excl = _PARITY_EXCL[plane - 4]
                stream.append([dbits[j] for j in range(4) if j != excl])
    return stream


def _reserved(sf):
    """(reserved slots {(symbol, k)}, sum rows [(symbol, k, [slots XORed in])])."""
    if sf <= _LOW_SF_MAX:
        return {(s, k) for s in range(2) for k in range(sf)}, []
    reserved = {(s, k) for s in range(_HDR_SYMS) for k in range(2)}
    sum_rows = [(s, 1, [(s, k) for k in range(2, sf)]) for s in range(_HDR_SYMS)]
    return reserved, sum_rows


def build(sf, cr_num, cr_den, payload_bytes):
    """(c, G, H, P) for SF `sf`, coding rate cr_num/cr_den LI, `payload_bytes` payload.

    Data symbols: nsym = 2 + ceil(cr_den * 2 * payload_bytes / sf)."""
    if cr_num != 4 or cr_den not in (6, 8):
        raise NotImplementedError("only CR 4/6LI and 4/8LI are supported")
    if not 5 <= sf <= 8:
        raise NotImplementedError("only SF5-SF8 are supported")
    if not 1 <= payload_bytes <= len(_P0_SEQ):
        raise NotImplementedError("payload_bytes must be 1..%d (p0 constant length)" % len(_P0_SEQ))

    nb = payload_bytes * 8
    stream = _plane_major_stream(payload_bytes, cr_den)
    coded = len(stream)
    nsym = 2 + -(-coded // sf)
    nO = nsym * sf
    reserved, sum_rows = _reserved(sf)

    # step 3: place the stream into the interleaver word grid W
    W = np.zeros((nO, nb), dtype=np.uint8)
    slot_src = {}
    free = [(s, k) for s in range(nsym) for k in range(sf) if (s, k) not in reserved]
    if len(free) < coded or (sf > _LOW_SF_MAX and nsym < _HDR_SYMS):
        raise NotImplementedError(
            "SF%d CR4/%d with %d-byte payload is outside the validated LI envelope "
            "(too few data symbols / coded bits do not fit the symbol grid)"
            % (sf, cr_den, payload_bytes))
    for idx, (s, k) in enumerate(free):
        src = stream[idx] if idx < coded else stream[1 + (idx - coded)]
        for b in src:
            W[s * sf + k, b] ^= 1
        if idx < coded:
            slot_src[(s, k)] = idx
    for s, k, srcs in sum_rows:
        acc = np.zeros(nb, dtype=np.uint8)
        for slot in srcs:
            if slot in slot_src:
                for b in stream[slot_src[slot]]:
                    acc[b] ^= 1
        W[s * sf + k] = acc

    # step 4: per-symbol stride-2 suffix XOR
    G = np.zeros_like(W)
    for s in range(nsym):
        b = s * sf
        for m in range(sf):
            G[b + m] = np.bitwise_xor.reduce(W[b + m:b + sf:2], axis=0)

    p0 = np.unpackbits(np.frombuffer(_P0_SEQ[:payload_bytes], dtype=np.uint8), bitorder="little")
    c = ((G.astype(np.int64) @ p0) % 2).astype(np.uint8)
    H, P = _left_inverse_and_parity(G)
    return c, G, H, P


def _symbol_bits(symbols, sf):
    n = 1 << sf
    return np.array([(gray_decode((int(v) - 1) % n) >> k) & 1 for v in symbols for k in range(sf)], np.int64)


def decode(symbols, sf, cr_den, payload_bytes, code=None):
    """Data-symbol FFT bins (dechirped, 0..2^SF-1, preamble-aligned) -> (payload bytes, parity_ok).

    `code` = build(...) result, to reuse it across packets."""
    c, G, H, P = code or build(sf, 4, cr_den, payload_bytes)
    if len(symbols) * sf != G.shape[0]:
        raise ValueError(f"expected {G.shape[0] // sf} data symbols, got {len(symbols)}")
    e = (_symbol_bits(symbols, sf) ^ c) % 2
    parity_ok = not ((P.astype(np.int64) @ e) % 2).any()
    p = (H.astype(np.int64) @ e) % 2
    return np.packbits(p.astype(np.uint8), bitorder="little").tobytes(), parity_ok


def encode(payload, sf, cr_den, code=None):
    """Payload bytes -> data-symbol FFT bins (inverse of decode)."""
    c, G, H, P = code or build(sf, 4, cr_den, len(payload))
    p = np.unpackbits(np.frombuffer(bytes(payload), np.uint8), bitorder="little").astype(np.int64)
    O = (c ^ (G.astype(np.int64) @ p) % 2).reshape(-1, sf)
    n = 1 << sf
    val_of = {gray_decode(v): v for v in range(n)}   # gray_decode is a bijection
    return [(val_of[int((row << np.arange(sf)).sum())] + 1) % n for row in O]


# --- GF(2) left inverse + parity map ---
def _gf2_inv(S):
    n = S.shape[0]
    A = np.concatenate([S % 2, np.eye(n, dtype=np.uint8)], axis=1)
    for col in range(n):
        piv = np.nonzero(A[col:, col])[0]
        assert len(piv), "singular"
        p = col + piv[0]
        A[[col, p]] = A[[p, col]]
        rows = np.nonzero(A[:, col])[0]
        A[rows[rows != col]] ^= A[col]
    return A[:, n:]


def _left_inverse_and_parity(G):
    nO, nb = G.shape
    M = G.T.copy() % 2
    piv_cols, r = [], 0
    for col in range(nO):
        piv = np.nonzero(M[r:, col])[0]
        if len(piv) == 0:
            continue
        p = r + piv[0]
        M[[r, p]] = M[[p, r]]
        rows = np.nonzero(M[:, col])[0]
        M[rows[rows != r]] ^= M[r]
        piv_cols.append(col)
        r += 1
        if r == nb:
            break
    assert r == nb, f"G rank {r} < {nb}"
    Sinv = _gf2_inv(G[piv_cols] % 2)
    H = np.zeros((nb, nO), dtype=np.uint8)
    H[:, piv_cols] = Sinv
    P = []
    for j in range(nO):
        if j in piv_cols:
            continue
        prow = np.zeros(nO, dtype=np.uint8)
        prow[j] = 1
        prow[piv_cols] ^= ((G[j].astype(np.int64) @ Sinv) % 2).astype(np.uint8)
        P.append(prow)
    return H, np.array(P, dtype=np.uint8)
