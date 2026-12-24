# rust_matching vs PyMatching: Linux x86_64

2026-12-24; 12 CPUs; Python 3.14.4, stim 1.16.0, PyMatching 2.4.0; rustc 1.100.1 (20ddd0171 2026-11-25). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 40 measurements; predictions identical in 40.
- Ratio: geometric mean 0.87, best 0.54, worst 1.11.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 120 | 100000 | 1.10e-04 | 0.24 | 0.25 | 1.04 | 0.66 | 0.67 | 1.01 | 3% | yes |
| 5 | 0.005 | 120 | 99673 | 1.56e-02 | 1.47 | 1.61 | 1.09 | 3.92 | 4.08 | 1.04 | 1% | yes |
| 5 | 0.01 | 120 | 36656 | 9.34e-02 | 3.57 | 3.95 | 1.11 | 8.98 | 9.26 | 1.03 | 1% | yes |
| 13 | 0.001 | 2184 | 23277 | 0 of 23277 | 6.09 | 5.28 | 0.87 | 16.58 | 15.04 | 0.91 | 4% | yes |
| 13 | 0.005 | 2184 | 3099 | 4.84e-03 | 46.08 | 45.42 | 0.99 | 125.80 | 109.90 | 0.87 | 1% | yes |
| 13 | 0.01 | 2184 | 985 | 2.42e-01 | 152.87 | 151.67 | 0.99 | 384.12 | 346.39 | 0.90 | 1% | yes |
| 21 | 0.001 | 9240 | 4642 | 0 of 4642 | 30.07 | 24.13 | 0.80 | 106.99 | 68.23 | 0.64 | 1% | yes |
| 21 | 0.005 | 9240 | 559 | 0 of 559 | 264.59 | 226.30 | 0.86 | 795.38 | 544.26 | 0.68 | 2% | yes |
| 21 | 0.01 | 9240 | 200 | 4.00e-01 | 1028.37 | 888.17 | 0.86 | 2650.36 | 1995.28 | 0.75 | 1% | yes |
| 25 | 0.001 | 15600 | 2157 | 0 of 2157 | 57.80 | 42.44 | 0.73 | 225.73 | 122.14 | 0.54 | 2% | yes |
| 25 | 0.005 | 15600 | 281 | 0 of 281 | 514.54 | 407.88 | 0.79 | 1545.77 | 1010.33 | 0.65 | 3% | yes |
| 25 | 0.01 | 15600 | 200 | 4.25e-01 | 2144.01 | 1911.10 | 0.89 | 5559.23 | 3992.06 | 0.72 | 13% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 7.00e-05 | 0.47 | 0.46 | 0.99 | 1.29 | 1.31 | 1.02 | 3% | yes |
| 5 | 0.005 | 200 | 45506 | 1.29e-02 | 3.15 | 3.34 | 1.06 | 8.13 | 8.33 | 1.02 | 1% | yes |
| 13 | 0.001 | 4056 | 11932 | 0 of 11932 | 12.56 | 10.71 | 0.85 | 40.32 | 29.90 | 0.74 | 11% | yes |
| 13 | 0.005 | 4056 | 1511 | 3.31e-03 | 101.29 | 97.11 | 0.96 | 292.38 | 230.96 | 0.79 | 1% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.56 | 0.45 | 0.80 | 1.13 | 1.16 | 1.02 | 2% | yes |
| 25 | 0.01 | 624 | 24923 | 0 of 24923 | 5.81 | 5.74 | 0.99 | 13.07 | 13.69 | 1.05 | 3% | yes |
| 101 | 0.001 | 10200 | 11787 | 0 of 11787 | 11.54 | 8.05 | 0.70 | 26.02 | 20.33 | 0.78 | 4% | yes |
| 101 | 0.01 | 10200 | 1089 | 0 of 1089 | 119.49 | 102.17 | 0.86 | 353.73 | 247.31 | 0.70 | 2% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 2.0 | 0.9 | 0.9 | 0.6 |
| rotated surface code | 5 | 120 | correlated | 3.2 | 1.9 | 1.3 | 0.8 |
| rotated surface code | 13 | 2184 | plain | 20.3 | 9.6 | 7.9 | 5.8 |
| rotated surface code | 13 | 2184 | correlated | 52.1 | 26.2 | 32.2 | 13.1 |
| rotated surface code | 21 | 9240 | plain | 70.2 | 34.8 | 31.2 | 19.8 |
| rotated surface code | 21 | 9240 | correlated | 272.9 | 121.0 | 144.7 | 58.7 |
| rotated surface code | 25 | 15600 | plain | 115.4 | 57.9 | 52.3 | 32.5 |
| rotated surface code | 25 | 15600 | correlated | 546.5 | 215.1 | 248.8 | 101.1 |
| unrotated surface code | 5 | 200 | plain | 3.5 | 1.7 | 1.2 | 0.9 |
| unrotated surface code | 5 | 200 | correlated | 5.8 | 3.0 | 2.7 | 1.5 |
| unrotated surface code | 13 | 4056 | plain | 40.1 | 22.1 | 15.3 | 11.2 |
| unrotated surface code | 13 | 4056 | correlated | 107.3 | 52.0 | 63.1 | 26.7 |
| repetition code | 25 | 624 | plain | 1.4 | 0.6 | 1.2 | 0.6 |
| repetition code | 25 | 624 | correlated | 2.3 | 1.2 | 1.6 | 1.1 |
| repetition code | 101 | 10200 | plain | 18.7 | 7.2 | 18.0 | 7.6 |
| repetition code | 101 | 10200 | correlated | 33.6 | 15.4 | 28.2 | 15.7 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | plain | 2157 | 42.5 | 51.7 | 67.3 | 87.5 | 108.3 |
| 25 | 0.001 | correlated | 2157 | 122.1 | 145.9 | 182.1 | 270.2 | 5135.0 |
| 25 | 0.005 | plain | 281 | 408.8 | 477.2 | 548.2 | 604.4 | 604.4 |
| 25 | 0.005 | correlated | 281 | 982.4 | 1136.0 | 1368.1 | 1759.5 | 1759.5 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 41,439 | 1.00 |
| 0.001 | plain | 2 | 79,058 | 1.91 |
| 0.001 | plain | 4 | 148,637 | 3.59 |
| 0.001 | plain | 8 | 156,039 | 3.77 |
| 0.001 | correlated | 1 | 14,648 | 1.00 |
| 0.001 | correlated | 2 | 27,725 | 1.89 |
| 0.001 | correlated | 4 | 39,827 | 2.72 |
| 0.001 | correlated | 8 | 47,715 | 3.26 |
| 0.005 | plain | 1 | 4,497 | 1.00 |
| 0.005 | plain | 2 | 8,710 | 1.94 |
| 0.005 | plain | 4 | 14,261 | 3.17 |
| 0.005 | plain | 8 | 18,507 | 4.12 |
| 0.005 | correlated | 1 | 1,822 | 1.00 |
| 0.005 | correlated | 2 | 3,543 | 1.94 |
| 0.005 | correlated | 4 | 5,954 | 3.27 |
| 0.005 | correlated | 8 | 6,907 | 3.79 |
