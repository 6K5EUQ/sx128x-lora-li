# How the LI coding map works

The whole chain from payload to symbol bits is linear over GF(2) plus a
constant:

```
O = c XOR G . p
```

- `p`: payload bits, LSB first per byte.
- `O`: symbol bits. For each data symbol, `gray_decode((bin - 1) mod 2^SF)`, LSB first.
- `c`: the output for an all-zero payload.
- `G`: the generator matrix.

`G` was first measured column by column from on-air packets with known
payloads, then explained by the four steps below. `build()` generates it from
those steps alone.

## 1. Hamming planes per nibble

Each payload nibble `d0..d3` gives `cr_den` bits: the 4 data bits, then
`cr_den - 4` parity bits taken in this order:

| Plane | Bits XORed |
| --- | --- |
| pA | d0 ^ d1 ^ d2 |
| pC | d1 ^ d2 ^ d3 |
| pB | d0 ^ d1 ^ d3 |
| pD | d0 ^ d2 ^ d3 |

4/8LI uses all four. 4/6LI uses pA and pC only, so 4/6LI is a truncation of the
4/8LI parity set, not a separate code.

## 2. Plane-major serialization (the "long" interleaving)

The regular LoRa interleaver works on one block of SF codewords at a time. LI
writes **all nibbles' plane d0 first, then all d1, ...,** across the whole
packet:

```
d0[0] d0[1] ... d0[n-1]  d1[0] ... d1[n-1]  ...  pX[n-1]
```

This gives `cr_den * 2 * payload_bytes` code bits.

## 3. Placement into the symbol grid

The stream fills an `nsym x SF` grid, one symbol after another, skipping
reserved slots:

```
nsym = 2 + ceil(code_bits / SF)
```

- **SF ≤ 6** (SX128x low-SF mode): the first 2 symbols are reserved (all zero).
- **SF ≥ 7**: bits 0 and 1 of the first 8 symbols are reserved.
  - Bit 0 is zero.
  - Bit 1 is the XOR of that symbol's bits 2..SF-1.
  - The count is 8 for both SF7 and SF8, so it is a constant, not SF.

Non-reserved slots left over after the stream ends repeat the stream from its
second bit.

## 4. Per-symbol stride-2 XOR

Within each symbol, output bit `m` is the XOR of interleaver bits
`m, m+2, m+4, ...`. This equals Gray decoding applied twice. One application is
the receiver's usual Gray decoding of the FFT bin; the second is left inside
the map.

## Constant `c`

The linear steps map a zero payload to zero, but the radio does not. Measured
`c` equals `G . p0` for the fixed byte sequence

```
ff fe fc f8 f0 e1 c2 85 0b 17 2f 5e bc
```

truncated to the payload length. This holds at every measured configuration.
Where the sequence comes from is not known.

## Decoding

`H` is a left inverse of `G` (`H . G = I`), and `P` spans the parity checks
(`P . G = 0`).

```
e = O XOR c
p = H . e                     payload
parity_ok = (P . e == 0)      all checks pass
```

## Evidence

**Measured maps.** At each of the six configurations below, the map was
measured from on-air SX1280 packets. Each matches `build()` bit for bit in `c`,
`G`, `H` and `P` (`tests/data/`):

| SF | CR | Payload |
| --- | --- | --- |
| 5 | 4/6LI | 8 B |
| 5 | 4/8LI | 13 B |
| 6 | 4/8LI | 8 B |
| 7 | 4/8LI | 8 B |
| 7 | 4/8LI | 13 B |
| 8 | 4/8LI | 8 B |

**gr-lora_sdr comparison.** gr-lora_sdr was run on 40 strong on-air packets
(SF5, 4/8LI, 13 B, implicit header) with matching parameters (`cr` 4 = 4/8):

- Detection: 40/40.
- Symbols: 1760/1760 matching.
- Payload: 0/40 (BER 0.50).
- The same symbols through `decode()`: 40/40.

As a positive control, gr-lora_sdr loopback with the same parameters decodes
40/40. Its source has only the regular diagonal interleaver.

## Open questions

- 4/5LI is not covered: no measured map.
- The origin of the `p0` sequence.
- Explicit header mode and SF9–SF12 have not been examined.
