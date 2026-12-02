# sx128x-lora-li

Encoder and decoder for the **long-interleaving (LI) coding rates** of Semtech
SX1280 / SX1281 2.4 GHz LoRa. Standard open LoRa decoders implement only the
regular diagonal interleaver, so they demodulate LI packets correctly but
return garbage payloads.

The LI coding map was reverse-engineered from on-air SX1280 packets and is
generated algorithmically. One Python file. Requires Python 3.8+ and NumPy
(`pip install numpy`).

## Supported

| | |
| --- | --- |
| Coding rate | 4/6LI, 4/8LI |
| Spreading factor | SF5–SF8 |
| Header | implicit, LoRa CRC off |
| Payload | 1–13 bytes; measured on air at 8 and 13 |

Not covered: 4/5LI, explicit header, SF9–SF12. At SF7/SF8 a very small payload
(fewer than 8 data symbols) is outside the LI scheme; `build` raises
`NotImplementedError` for those and for any config whose coded bits do not fit
the symbol grid, rather than returning a wrong map.

## Usage

```python
import lora_li

# symbols: dechirped FFT bin (0 .. 2^SF-1) of each data symbol after the
# preamble and sync word, e.g. from gr-lora_sdr's frame sync
payload, parity_ok = lora_li.decode(symbols, sf=5, cr_den=8, payload_bytes=13)

symbols = lora_li.encode(payload, sf=5, cr_den=8)       # inverse
c, G, H, P = lora_li.build(sf=5, cr_num=4, cr_den=8, payload_bytes=13)   # the map itself
```

A packet has `2 + ceil(cr_den * 2 * payload_bytes / SF)` data symbols. With
gr-lora_sdr's `fft_demod` output `s`, the bin is `(s + 1) mod 2^SF`.

## Verification

The test checks the generated map against maps measured from SX1280 packets, bit
for bit, at six configurations (the six ExpressLRS 2.4 GHz rates):

```sh
python3 tests/test_lora_li.py
```

Separately, on a set of 40 on-air SX1280 4/8LI packets, gr-lora_sdr recovered all
1760 symbols but 0/40 payloads; the same symbols through `decode` gave 40/40.
That comparison needs IQ captures, which are not shipped here — the test above
validates the maps only.

## How it works

Hamming parity planes per nibble, serialized plane-major across the whole
packet, placed into the symbol grid around a few reserved slots, then a
per-symbol stride-2 XOR. Details: [docs/how-it-works.md](docs/how-it-works.md).

## Related

- [gr-lora_sdr](https://github.com/tapparelj/gr-lora_sdr) — GNU Radio LoRa transceiver (regular coding rates)
- [tkn-tub/LoRaPHY](https://github.com/tkn-tub/LoRaPHY) — SF5/SF6 framing of the SX1280 (regular coding rates)
- elrs-sdr — an ExpressLRS decoder built on this map (companion project)

## License

GPL-3.0
