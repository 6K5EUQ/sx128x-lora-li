# SPDX-License-Identifier: GPL-3.0-only
"""Run with `python3 tests/test_lora_li.py` or `pytest`."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import lora_li  # noqa: E402

# (sf, cr_den, payload_bytes) -> map measured on air from SX1280 packets (ExpressLRS rates)
MEASURED = {
    (5, 6, 8): "sf5_cr46_8B.npz",
    (5, 8, 13): "sf5_cr48_13B.npz",
    (6, 8, 8): "sf6_cr48_8B.npz",
    (7, 8, 8): "sf7_cr48_8B.npz",
    (7, 8, 13): "sf7_cr48_13B.npz",
    (8, 8, 8): "sf8_cr48_8B.npz",
}


def test_matches_measured_maps():
    for (sf, crd, n), fn in MEASURED.items():
        ref = np.load(os.path.join(HERE, "data", fn))
        for name, got in zip("cGHP", lora_li.build(sf, 4, crd, n)):
            assert np.array_equal(got, ref[name]), (fn, name)


def test_inverse_and_parity():
    for sf in (5, 6, 7, 8):
        for crd in (6, 8):
            for n in (8, 13):
                c, G, H, P = lora_li.build(sf, 4, crd, n)
                assert np.array_equal((H.astype(np.int64) @ G) % 2, np.eye(n * 8, dtype=np.int64))
                assert not ((P.astype(np.int64) @ G) % 2).any()


def test_round_trip_and_error_detection():
    rng = np.random.default_rng(1)
    for sf in (5, 6, 7, 8):
        for crd in (6, 8):
            for n in (8, 13):
                code = lora_li.build(sf, 4, crd, n)
                for _ in range(20):
                    payload = rng.integers(0, 256, n, dtype=np.uint8).tobytes()
                    sym = lora_li.encode(payload, sf, crd, code)
                    assert lora_li.decode(sym, sf, crd, n, code) == (payload, True)
                    bad = list(sym)
                    bad[rng.integers(len(bad))] ^= 1 << int(rng.integers(sf))
                    assert lora_li.decode(bad, sf, crd, n, code)[1] is False


if __name__ == "__main__":
    for t in (test_matches_measured_maps, test_inverse_and_parity, test_round_trip_and_error_detection):
        t()
        print("ok", t.__name__)
