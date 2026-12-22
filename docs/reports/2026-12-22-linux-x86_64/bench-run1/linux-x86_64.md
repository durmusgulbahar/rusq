# rust_matching vs PyMatching: Linux x86_64

2026-12-22; 12 CPUs; Python 3.14.4, stim 1.16.0, PyMatching 2.4.0; rustc 1.100.1 (20ddd0171 2026-11-25). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 84 measurements; predictions identical in 84.
- Ratio: geometric mean 0.83, best 0.40, worst 1.16.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.0005 | 120 | 100000 | 0 of 100000 | 0.13 | 0.12 | 0.92 | 0.33 | 0.33 | 1.00 | 8% | yes |
| 5 | 0.001 | 120 | 100000 | 1.10e-04 | 0.24 | 0.25 | 1.03 | 0.66 | 0.67 | 1.01 | 5% | yes |
| 5 | 0.002 | 120 | 100000 | 1.14e-03 | 0.49 | 0.52 | 1.06 | 1.36 | 1.41 | 1.04 | 3% | yes |
| 5 | 0.005 | 120 | 100000 | 1.67e-02 | 1.47 | 1.71 | 1.16 | 3.90 | 4.07 | 1.05 | 1% | yes |
| 5 | 0.01 | 120 | 100000 | 9.55e-02 | 3.58 | 4.04 | 1.13 | 9.04 | 9.35 | 1.03 | 1% | yes |
| 9 | 0.0005 | 720 | 100000 | 0 of 100000 | 0.88 | 0.76 | 0.87 | 2.36 | 2.15 | 0.91 | 2% | yes |
| 9 | 0.001 | 720 | 100000 | 0 of 100000 | 1.71 | 1.62 | 0.95 | 4.76 | 4.61 | 0.97 | 1% | yes |
| 9 | 0.002 | 720 | 100000 | 1.90e-04 | 3.77 | 3.69 | 0.98 | 10.53 | 9.93 | 0.94 | 1% | yes |
| 9 | 0.005 | 720 | 28280 | 8.84e-03 | 12.99 | 13.33 | 1.03 | 33.70 | 32.41 | 0.96 | 0% | yes |
| 9 | 0.01 | 720 | 10603 | 1.57e-01 | 37.37 | 38.29 | 1.02 | 91.05 | 89.91 | 0.99 | 0% | yes |
| 13 | 0.0005 | 2184 | 100000 | 0 of 100000 | 3.06 | 2.43 | 0.79 | 8.93 | 6.94 | 0.78 | 1% | yes |
| 13 | 0.001 | 2184 | 60225 | 0 of 60225 | 6.02 | 5.60 | 0.93 | 18.63 | 14.83 | 0.80 | 1% | yes |
| 13 | 0.002 | 2184 | 30329 | 0 of 30329 | 12.91 | 12.27 | 0.95 | 38.91 | 32.96 | 0.85 | 1% | yes |
| 13 | 0.005 | 2184 | 8081 | 4.08e-03 | 46.17 | 45.32 | 0.98 | 126.81 | 110.76 | 0.87 | 1% | yes |
| 13 | 0.01 | 2184 | 2637 | 2.08e-01 | 153.67 | 152.01 | 0.99 | 374.77 | 348.60 | 0.93 | 1% | yes |
| 17 | 0.0005 | 4896 | 50739 | 0 of 50739 | 7.69 | 5.81 | 0.76 | 23.83 | 16.37 | 0.69 | 1% | yes |
| 17 | 0.001 | 4896 | 27020 | 0 of 27020 | 14.85 | 12.37 | 0.83 | 47.09 | 34.71 | 0.74 | 1% | yes |
| 17 | 0.002 | 4896 | 12297 | 8.13e-05 | 31.56 | 28.05 | 0.89 | 99.29 | 76.35 | 0.77 | 1% | yes |
| 17 | 0.005 | 4896 | 3432 | 1.46e-03 | 118.48 | 110.37 | 0.93 | 334.61 | 268.19 | 0.80 | 0% | yes |
| 17 | 0.01 | 4896 | 926 | 2.80e-01 | 435.77 | 414.85 | 0.95 | 1125.28 | 925.02 | 0.82 | 1% | yes |
| 21 | 0.0005 | 9240 | 26003 | 0 of 26003 | 16.06 | 11.96 | 0.74 | 52.20 | 32.56 | 0.62 | 1% | yes |
| 21 | 0.001 | 9240 | 12293 | 0 of 12293 | 31.62 | 24.20 | 0.77 | 104.05 | 68.11 | 0.65 | 1% | yes |
| 21 | 0.002 | 9240 | 5912 | 0 of 5912 | 67.14 | 55.51 | 0.83 | 235.81 | 151.05 | 0.64 | 23% | yes |
| 21 | 0.005 | 9240 | 1535 | 6.51e-04 | 262.19 | 225.49 | 0.86 | 779.11 | 550.66 | 0.71 | 2% | yes |
| 21 | 0.01 | 9240 | 400 | 4.07e-01 | 1040.29 | 926.97 | 0.89 | 2609.20 | 2056.97 | 0.79 | 1% | yes |
| 25 | 0.0005 | 15600 | 10891 | 0 of 10891 | 29.26 | 20.89 | 0.71 | 109.21 | 57.48 | 0.53 | 4% | yes |
| 25 | 0.001 | 15600 | 5685 | 0 of 5685 | 61.24 | 42.61 | 0.70 | 219.81 | 120.28 | 0.55 | 2% | yes |
| 25 | 0.002 | 15600 | 2584 | 0 of 2584 | 142.88 | 99.34 | 0.70 | 494.77 | 275.19 | 0.56 | 2% | yes |
| 25 | 0.005 | 15600 | 729 | 0 of 729 | 519.15 | 408.47 | 0.79 | 1550.20 | 991.97 | 0.64 | 1% | yes |
| 25 | 0.01 | 15600 | 200 | 4.25e-01 | 2175.64 | 1827.11 | 0.84 | 5571.08 | 3963.71 | 0.71 | 1% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 7.00e-05 | 0.47 | 0.46 | 0.97 | 1.27 | 1.28 | 1.01 | 4% | yes |
| 5 | 0.005 | 200 | 100000 | 1.18e-02 | 3.13 | 3.32 | 1.06 | 8.10 | 8.31 | 1.03 | 2% | yes |
| 9 | 0.001 | 1296 | 100000 | 0 of 100000 | 3.57 | 3.22 | 0.90 | 10.58 | 8.98 | 0.85 | 7% | yes |
| 9 | 0.005 | 1296 | 13605 | 4.56e-03 | 27.72 | 27.41 | 0.99 | 71.15 | 66.35 | 0.93 | 0% | yes |
| 13 | 0.001 | 4056 | 31322 | 0 of 31322 | 12.68 | 10.70 | 0.84 | 40.41 | 29.57 | 0.73 | 1% | yes |
| 13 | 0.005 | 4056 | 3969 | 2.52e-03 | 101.01 | 95.41 | 0.94 | 298.87 | 228.75 | 0.77 | 1% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.55 | 0.46 | 0.83 | 1.20 | 1.14 | 0.95 | 2% | yes |
| 25 | 0.01 | 624 | 68012 | 0 of 68012 | 5.82 | 5.76 | 0.99 | 12.96 | 13.30 | 1.03 | 1% | yes |
| 101 | 0.001 | 10200 | 33109 | 0 of 33109 | 11.39 | 8.10 | 0.71 | 26.52 | 19.72 | 0.74 | 1% | yes |
| 101 | 0.01 | 10200 | 3022 | 0 of 3022 | 121.16 | 109.62 | 0.90 | 346.01 | 246.50 | 0.71 | 2% | yes |
| 401 | 0.001 | 160800 | 739 | 0 of 739 | 496.26 | 219.31 | 0.44 | 1428.72 | 652.74 | 0.46 | 11% | yes |
| 401 | 0.01 | 160800 | 200 | 0 of 200 | 5452.89 | 2730.29 | 0.50 | 17011.30 | 6814.83 | 0.40 | 4% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 2.0 | 0.8 | 0.9 | 0.5 |
| rotated surface code | 5 | 120 | correlated | 3.8 | 1.6 | 1.3 | 0.8 |
| rotated surface code | 9 | 720 | plain | 8.2 | 3.7 | 2.9 | 2.1 |
| rotated surface code | 9 | 720 | correlated | 17.5 | 9.2 | 10.1 | 4.0 |
| rotated surface code | 13 | 2184 | plain | 21.2 | 9.6 | 7.9 | 5.6 |
| rotated surface code | 13 | 2184 | correlated | 55.1 | 26.2 | 32.2 | 12.9 |
| rotated surface code | 17 | 4896 | plain | 41.7 | 19.0 | 16.8 | 11.2 |
| rotated surface code | 17 | 4896 | correlated | 135.2 | 61.9 | 74.8 | 28.5 |
| rotated surface code | 21 | 9240 | plain | 71.8 | 35.5 | 30.9 | 19.7 |
| rotated surface code | 21 | 9240 | correlated | 294.0 | 123.5 | 144.8 | 58.6 |
| rotated surface code | 25 | 15600 | plain | 119.9 | 59.7 | 52.4 | 32.4 |
| rotated surface code | 25 | 15600 | correlated | 524.8 | 217.9 | 249.0 | 101.0 |
| unrotated surface code | 5 | 200 | plain | 3.5 | 1.5 | 1.2 | 0.9 |
| unrotated surface code | 5 | 200 | correlated | 5.7 | 2.9 | 2.4 | 1.4 |
| unrotated surface code | 9 | 1296 | plain | 16.2 | 6.8 | 5.8 | 4.2 |
| unrotated surface code | 9 | 1296 | correlated | 37.2 | 16.8 | 18.9 | 8.4 |
| unrotated surface code | 13 | 4056 | plain | 42.5 | 18.1 | 15.2 | 11.0 |
| unrotated surface code | 13 | 4056 | correlated | 111.2 | 51.4 | 62.9 | 26.7 |
| repetition code | 25 | 624 | plain | 1.4 | 0.6 | 1.1 | 0.6 |
| repetition code | 25 | 624 | correlated | 2.7 | 1.0 | 1.9 | 0.9 |
| repetition code | 101 | 10200 | plain | 19.3 | 7.7 | 17.6 | 7.7 |
| repetition code | 101 | 10200 | correlated | 35.9 | 15.5 | 28.4 | 15.7 |
| repetition code | 401 | 160800 | plain | 385.5 | 133.0 | 284.5 | 115.2 |
| repetition code | 401 | 160800 | correlated | 879.8 | 320.0 | 445.8 | 275.5 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.001 | plain | 100000 | 1.4 | 2.9 | 5.4 | 11.9 | 47.4 |
| 9 | 0.001 | correlated | 100000 | 4.1 | 7.9 | 13.8 | 22.0 | 53.4 |
| 9 | 0.005 | plain | 28280 | 12.0 | 21.0 | 34.7 | 50.2 | 86.4 |
| 9 | 0.005 | correlated | 28280 | 30.2 | 49.0 | 74.1 | 100.8 | 144.0 |
| 17 | 0.001 | plain | 27020 | 12.0 | 16.4 | 23.1 | 34.2 | 42.4 |
| 17 | 0.001 | correlated | 27020 | 34.6 | 46.0 | 59.2 | 75.1 | 99.0 |
| 17 | 0.005 | plain | 3432 | 107.2 | 144.1 | 198.5 | 258.1 | 266.3 |
| 17 | 0.005 | correlated | 3432 | 260.3 | 329.4 | 406.1 | 475.9 | 574.2 |
| 25 | 0.001 | plain | 5685 | 43.8 | 53.0 | 66.2 | 83.2 | 97.1 |
| 25 | 0.001 | correlated | 5685 | 118.6 | 141.9 | 175.8 | 266.2 | 327.9 |
| 25 | 0.005 | plain | 729 | 401.8 | 478.8 | 588.7 | 810.2 | 1829.8 |
| 25 | 0.005 | correlated | 729 | 986.0 | 1126.6 | 1353.0 | 1645.8 | 1822.3 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 40,590 | 1.00 |
| 0.001 | plain | 2 | 81,695 | 2.01 |
| 0.001 | plain | 4 | 141,842 | 3.49 |
| 0.001 | plain | 8 | 196,315 | 4.84 |
| 0.001 | correlated | 1 | 14,750 | 1.00 |
| 0.001 | correlated | 2 | 28,579 | 1.94 |
| 0.001 | correlated | 4 | 48,133 | 3.26 |
| 0.001 | correlated | 8 | 64,581 | 4.38 |
| 0.005 | plain | 1 | 4,421 | 1.00 |
| 0.005 | plain | 2 | 8,810 | 1.99 |
| 0.005 | plain | 4 | 17,432 | 3.94 |
| 0.005 | plain | 8 | 21,134 | 4.78 |
| 0.005 | correlated | 1 | 1,813 | 1.00 |
| 0.005 | correlated | 2 | 3,591 | 1.98 |
| 0.005 | correlated | 4 | 6,083 | 3.36 |
| 0.005 | correlated | 8 | 8,444 | 4.66 |
