# rust_matching vs PyMatching: Linux x86_64

2026-12-24; 12 CPUs; Python 3.14.4, stim 1.16.0, PyMatching 2.4.0; rustc 1.100.1 (20ddd0171 2026-11-25). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 40 measurements; predictions identical in 40.
- Ratio: geometric mean 0.80, best 0.55, worst 1.03.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 120 | 100000 | 1.10e-04 | 0.24 | 0.23 | 0.98 | 0.66 | 0.65 | 0.98 | 4% | yes |
| 5 | 0.005 | 120 | 99779 | 1.59e-02 | 1.46 | 1.44 | 0.99 | 3.93 | 3.75 | 0.95 | 1% | yes |
| 5 | 0.01 | 120 | 39320 | 9.54e-02 | 3.61 | 3.27 | 0.91 | 9.07 | 8.31 | 0.92 | 1% | yes |
| 13 | 0.001 | 2184 | 23526 | 0 of 23526 | 6.01 | 5.08 | 0.85 | 17.70 | 14.37 | 0.81 | 1% | yes |
| 13 | 0.005 | 2184 | 3087 | 4.21e-03 | 45.74 | 38.97 | 0.85 | 114.42 | 97.37 | 0.85 | 1% | yes |
| 13 | 0.01 | 2184 | 977 | 2.29e-01 | 153.37 | 124.83 | 0.81 | 386.00 | 292.96 | 0.76 | 1% | yes |
| 21 | 0.001 | 9240 | 4638 | 0 of 4638 | 31.16 | 23.93 | 0.77 | 105.12 | 67.89 | 0.65 | 2% | yes |
| 21 | 0.005 | 9240 | 569 | 0 of 569 | 274.50 | 197.89 | 0.72 | 802.46 | 492.03 | 0.61 | 1% | yes |
| 21 | 0.01 | 9240 | 200 | 4.00e-01 | 1008.06 | 738.84 | 0.73 | 2590.91 | 1711.77 | 0.66 | 2% | yes |
| 25 | 0.001 | 15600 | 2283 | 0 of 2283 | 58.82 | 42.07 | 0.72 | 212.45 | 117.38 | 0.55 | 5% | yes |
| 25 | 0.005 | 15600 | 271 | 0 of 271 | 524.91 | 367.09 | 0.70 | 1555.81 | 916.53 | 0.59 | 3% | yes |
| 25 | 0.01 | 15600 | 200 | 4.25e-01 | 2203.61 | 1538.39 | 0.70 | 5543.71 | 3427.13 | 0.62 | 1% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 7.00e-05 | 0.47 | 0.45 | 0.95 | 1.28 | 1.23 | 0.96 | 2% | yes |
| 5 | 0.005 | 200 | 42547 | 1.24e-02 | 3.16 | 2.88 | 0.91 | 8.14 | 7.55 | 0.93 | 2% | yes |
| 13 | 0.001 | 4056 | 11857 | 0 of 11857 | 12.72 | 10.39 | 0.82 | 39.08 | 29.20 | 0.75 | 1% | yes |
| 13 | 0.005 | 4056 | 1497 | 1.34e-03 | 99.65 | 80.25 | 0.81 | 276.37 | 205.09 | 0.74 | 1% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.56 | 0.49 | 0.88 | 1.13 | 1.17 | 1.03 | 2% | yes |
| 25 | 0.01 | 624 | 25544 | 0 of 25544 | 5.85 | 5.32 | 0.91 | 13.08 | 13.28 | 1.02 | 1% | yes |
| 101 | 0.001 | 10200 | 11840 | 0 of 11840 | 11.49 | 8.35 | 0.73 | 27.18 | 20.92 | 0.77 | 1% | yes |
| 101 | 0.01 | 10200 | 1137 | 0 of 1137 | 120.78 | 98.28 | 0.81 | 359.96 | 238.96 | 0.66 | 2% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 2.0 | 0.9 | 0.5 | 0.4 |
| rotated surface code | 5 | 120 | correlated | 3.2 | 1.6 | 1.1 | 0.8 |
| rotated surface code | 13 | 2184 | plain | 20.7 | 9.8 | 7.5 | 5.7 |
| rotated surface code | 13 | 2184 | correlated | 51.6 | 27.9 | 32.2 | 13.1 |
| rotated surface code | 21 | 9240 | plain | 73.0 | 35.0 | 30.6 | 19.8 |
| rotated surface code | 21 | 9240 | correlated | 283.2 | 129.2 | 144.3 | 58.6 |
| rotated surface code | 25 | 15600 | plain | 116.1 | 57.3 | 52.0 | 32.4 |
| rotated surface code | 25 | 15600 | correlated | 506.1 | 226.0 | 248.5 | 101.0 |
| unrotated surface code | 5 | 200 | plain | 3.4 | 1.5 | 0.8 | 0.8 |
| unrotated surface code | 5 | 200 | correlated | 6.0 | 2.9 | 2.4 | 1.5 |
| unrotated surface code | 13 | 4056 | plain | 39.5 | 18.6 | 15.0 | 11.2 |
| unrotated surface code | 13 | 4056 | correlated | 107.4 | 52.9 | 63.0 | 26.7 |
| repetition code | 25 | 624 | plain | 1.4 | 0.5 | 1.0 | 0.5 |
| repetition code | 25 | 624 | correlated | 2.3 | 1.1 | 1.5 | 0.9 |
| repetition code | 101 | 10200 | plain | 19.0 | 7.6 | 17.6 | 7.4 |
| repetition code | 101 | 10200 | correlated | 34.4 | 15.4 | 28.1 | 15.7 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | plain | 2283 | 41.6 | 50.1 | 64.9 | 91.0 | 107.1 |
| 25 | 0.001 | correlated | 2283 | 120.8 | 144.4 | 189.6 | 261.5 | 374.0 |
| 25 | 0.005 | plain | 271 | 359.2 | 425.8 | 517.0 | 537.6 | 537.6 |
| 25 | 0.005 | correlated | 271 | 901.6 | 1050.1 | 1204.1 | 1836.3 | 1836.3 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 42,651 | 1.00 |
| 0.001 | plain | 2 | 82,187 | 1.93 |
| 0.001 | plain | 4 | 116,041 | 2.72 |
| 0.001 | plain | 8 | 153,513 | 3.60 |
| 0.001 | correlated | 1 | 14,906 | 1.00 |
| 0.001 | correlated | 2 | 22,928 | 1.54 |
| 0.001 | correlated | 4 | 40,405 | 2.71 |
| 0.001 | correlated | 8 | 53,478 | 3.59 |
| 0.005 | plain | 1 | 5,013 | 1.00 |
| 0.005 | plain | 2 | 9,606 | 1.92 |
| 0.005 | plain | 4 | 18,489 | 3.69 |
| 0.005 | plain | 8 | 19,299 | 3.85 |
| 0.005 | correlated | 1 | 2,042 | 1.00 |
| 0.005 | correlated | 2 | 3,835 | 1.88 |
| 0.005 | correlated | 4 | 5,826 | 2.85 |
| 0.005 | correlated | 8 | 6,955 | 3.41 |
