# rust_matching vs PyMatching: Linux x86_64

2026-12-24; 12 CPUs; Python 3.14.4, stim 1.16.0, PyMatching 2.4.0; rustc 1.100.1 (20ddd0171 2026-11-25). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 84 measurements; predictions identical in 84.
- Ratio: geometric mean 0.84, best 0.44, worst 1.11.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.0005 | 120 | 100000 | 0 of 100000 | 0.13 | 0.12 | 0.92 | 0.33 | 0.34 | 1.03 | 7% | yes |
| 5 | 0.001 | 120 | 100000 | 1.10e-04 | 0.24 | 0.24 | 0.99 | 0.66 | 0.68 | 1.03 | 6% | yes |
| 5 | 0.002 | 120 | 100000 | 1.14e-03 | 0.49 | 0.52 | 1.06 | 1.36 | 1.40 | 1.03 | 4% | yes |
| 5 | 0.005 | 120 | 100000 | 1.67e-02 | 1.47 | 1.60 | 1.09 | 3.91 | 4.07 | 1.04 | 5% | yes |
| 5 | 0.01 | 120 | 100000 | 9.55e-02 | 3.62 | 4.03 | 1.11 | 9.08 | 9.50 | 1.05 | 2% | yes |
| 9 | 0.0005 | 720 | 100000 | 0 of 100000 | 0.88 | 0.76 | 0.86 | 2.37 | 2.15 | 0.91 | 2% | yes |
| 9 | 0.001 | 720 | 100000 | 0 of 100000 | 1.71 | 1.62 | 0.95 | 4.80 | 4.53 | 0.94 | 3% | yes |
| 9 | 0.002 | 720 | 100000 | 1.90e-04 | 3.78 | 3.73 | 0.99 | 10.60 | 9.87 | 0.93 | 3% | yes |
| 9 | 0.005 | 720 | 27883 | 8.71e-03 | 13.09 | 13.23 | 1.01 | 33.97 | 32.71 | 0.96 | 2% | yes |
| 9 | 0.01 | 720 | 10514 | 1.60e-01 | 37.33 | 38.79 | 1.04 | 91.70 | 91.32 | 1.00 | 7% | yes |
| 13 | 0.0005 | 2184 | 100000 | 0 of 100000 | 3.10 | 2.50 | 0.81 | 9.45 | 7.07 | 0.75 | 15% | yes |
| 13 | 0.001 | 2184 | 56215 | 0 of 56215 | 6.04 | 5.42 | 0.90 | 17.82 | 14.94 | 0.84 | 8% | yes |
| 13 | 0.002 | 2184 | 29928 | 0 of 29928 | 12.92 | 12.63 | 0.98 | 38.61 | 32.35 | 0.84 | 2% | yes |
| 13 | 0.005 | 2184 | 8302 | 4.70e-03 | 46.56 | 45.39 | 0.97 | 122.31 | 110.28 | 0.90 | 2% | yes |
| 13 | 0.01 | 2184 | 2592 | 2.30e-01 | 154.47 | 154.71 | 1.00 | 383.67 | 348.54 | 0.91 | 2% | yes |
| 17 | 0.0005 | 4896 | 49375 | 0 of 49375 | 7.71 | 5.81 | 0.75 | 22.02 | 16.68 | 0.76 | 8% | yes |
| 17 | 0.001 | 4896 | 27013 | 0 of 27013 | 14.81 | 12.32 | 0.83 | 45.97 | 34.66 | 0.75 | 5% | yes |
| 17 | 0.002 | 4896 | 12476 | 0 of 12476 | 31.44 | 28.12 | 0.89 | 99.37 | 76.88 | 0.77 | 3% | yes |
| 17 | 0.005 | 4896 | 3450 | 2.32e-03 | 118.77 | 110.96 | 0.93 | 330.82 | 267.33 | 0.81 | 3% | yes |
| 17 | 0.01 | 4896 | 931 | 3.01e-01 | 433.61 | 412.74 | 0.95 | 1097.97 | 937.66 | 0.85 | 2% | yes |
| 21 | 0.0005 | 9240 | 24104 | 0 of 24104 | 15.56 | 11.55 | 0.74 | 50.49 | 32.75 | 0.65 | 6% | yes |
| 21 | 0.001 | 9240 | 12012 | 0 of 12012 | 30.20 | 24.56 | 0.81 | 101.46 | 68.31 | 0.67 | 3% | yes |
| 21 | 0.002 | 9240 | 5950 | 0 of 5950 | 64.75 | 55.93 | 0.86 | 227.60 | 152.65 | 0.67 | 2% | yes |
| 21 | 0.005 | 9240 | 1499 | 1.33e-03 | 258.06 | 226.62 | 0.88 | 778.01 | 547.77 | 0.70 | 4% | yes |
| 21 | 0.01 | 9240 | 399 | 3.86e-01 | 1058.39 | 934.88 | 0.88 | 2513.09 | 2036.70 | 0.81 | 1% | yes |
| 25 | 0.0005 | 15600 | 9732 | 0 of 9732 | 28.24 | 20.28 | 0.72 | 95.27 | 56.39 | 0.59 | 9% | yes |
| 25 | 0.001 | 15600 | 4910 | 0 of 4910 | 58.17 | 42.68 | 0.73 | 221.39 | 122.12 | 0.55 | 2% | yes |
| 25 | 0.002 | 15600 | 2304 | 0 of 2304 | 130.13 | 99.28 | 0.76 | 485.71 | 280.62 | 0.58 | 11% | yes |
| 25 | 0.005 | 15600 | 636 | 3.14e-03 | 636.67 | 470.63 | 0.74 | 1896.80 | 1081.41 | 0.57 | 33% | yes |
| 25 | 0.01 | 15600 | 200 | 4.25e-01 | 2235.25 | 1850.78 | 0.83 | 5520.33 | 3985.76 | 0.72 | 17% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 7.00e-05 | 0.46 | 0.46 | 1.00 | 1.29 | 1.26 | 0.98 | 3% | yes |
| 5 | 0.005 | 200 | 100000 | 1.18e-02 | 3.14 | 3.32 | 1.06 | 8.51 | 8.46 | 0.99 | 12% | yes |
| 9 | 0.001 | 1296 | 100000 | 0 of 100000 | 3.57 | 3.30 | 0.93 | 10.25 | 9.36 | 0.91 | 1% | yes |
| 9 | 0.005 | 1296 | 13281 | 4.14e-03 | 27.30 | 28.34 | 1.04 | 71.34 | 66.52 | 0.93 | 1% | yes |
| 13 | 0.001 | 4056 | 30714 | 0 of 30714 | 12.69 | 10.70 | 0.84 | 39.20 | 29.96 | 0.76 | 1% | yes |
| 13 | 0.005 | 4056 | 3975 | 2.77e-03 | 100.59 | 94.94 | 0.94 | 280.56 | 228.39 | 0.81 | 1% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.55 | 0.47 | 0.85 | 1.13 | 1.21 | 1.07 | 2% | yes |
| 25 | 0.01 | 624 | 65400 | 0 of 65400 | 5.82 | 5.83 | 1.00 | 13.18 | 13.22 | 1.00 | 2% | yes |
| 101 | 0.001 | 10200 | 32652 | 0 of 32652 | 11.36 | 8.12 | 0.72 | 24.88 | 20.31 | 0.82 | 3% | yes |
| 101 | 0.01 | 10200 | 3003 | 0 of 3003 | 119.27 | 102.81 | 0.86 | 333.60 | 247.90 | 0.74 | 1% | yes |
| 401 | 0.001 | 160800 | 758 | 0 of 758 | 476.42 | 251.77 | 0.53 | 1286.69 | 629.55 | 0.49 | 10% | yes |
| 401 | 0.01 | 160800 | 200 | 0 of 200 | 5090.80 | 2741.51 | 0.54 | 16884.44 | 7412.48 | 0.44 | 12% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 2.9 | 1.0 | 1.0 | 0.4 |
| rotated surface code | 5 | 120 | correlated | 3.8 | 1.7 | 1.5 | 0.7 |
| rotated surface code | 9 | 720 | plain | 8.5 | 3.8 | 3.1 | 2.3 |
| rotated surface code | 9 | 720 | correlated | 17.6 | 8.8 | 9.9 | 4.0 |
| rotated surface code | 13 | 2184 | plain | 21.7 | 11.8 | 8.3 | 5.8 |
| rotated surface code | 13 | 2184 | correlated | 78.9 | 32.0 | 32.4 | 13.0 |
| rotated surface code | 17 | 4896 | plain | 45.6 | 19.4 | 16.7 | 11.2 |
| rotated surface code | 17 | 4896 | correlated | 146.4 | 60.2 | 74.9 | 28.6 |
| rotated surface code | 21 | 9240 | plain | 81.3 | 35.6 | 31.2 | 19.8 |
| rotated surface code | 21 | 9240 | correlated | 302.9 | 122.1 | 144.8 | 58.6 |
| rotated surface code | 25 | 15600 | plain | 125.0 | 57.8 | 52.3 | 32.4 |
| rotated surface code | 25 | 15600 | correlated | 526.3 | 218.9 | 248.7 | 100.9 |
| unrotated surface code | 5 | 200 | plain | 3.3 | 1.9 | 1.4 | 0.9 |
| unrotated surface code | 5 | 200 | correlated | 6.6 | 3.2 | 2.8 | 1.4 |
| unrotated surface code | 9 | 1296 | plain | 15.8 | 6.8 | 6.3 | 4.2 |
| unrotated surface code | 9 | 1296 | correlated | 33.4 | 17.7 | 19.3 | 8.5 |
| unrotated surface code | 13 | 4056 | plain | 39.2 | 18.8 | 15.7 | 11.1 |
| unrotated surface code | 13 | 4056 | correlated | 107.4 | 50.8 | 63.4 | 26.8 |
| repetition code | 25 | 624 | plain | 1.4 | 0.5 | 1.4 | 0.6 |
| repetition code | 25 | 624 | correlated | 2.2 | 1.1 | 2.1 | 0.9 |
| repetition code | 101 | 10200 | plain | 18.3 | 7.7 | 17.9 | 7.6 |
| repetition code | 101 | 10200 | correlated | 33.8 | 15.1 | 28.2 | 15.8 |
| repetition code | 401 | 160800 | plain | 387.1 | 142.7 | 285.0 | 115.1 |
| repetition code | 401 | 160800 | correlated | 891.5 | 314.7 | 446.4 | 275.5 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.001 | plain | 100000 | 1.4 | 2.9 | 5.4 | 11.7 | 165.1 |
| 9 | 0.001 | correlated | 100000 | 4.1 | 7.9 | 13.8 | 22.7 | 558.4 |
| 9 | 0.005 | plain | 27883 | 11.9 | 21.2 | 36.0 | 54.9 | 117.2 |
| 9 | 0.005 | correlated | 27883 | 30.4 | 49.6 | 77.2 | 108.5 | 159.1 |
| 17 | 0.001 | plain | 27013 | 11.9 | 16.2 | 23.1 | 39.8 | 106.1 |
| 17 | 0.001 | correlated | 27013 | 34.0 | 45.1 | 58.8 | 73.2 | 103.4 |
| 17 | 0.005 | plain | 3450 | 106.7 | 144.3 | 202.5 | 276.1 | 398.9 |
| 17 | 0.005 | correlated | 3450 | 261.8 | 332.2 | 416.0 | 564.5 | 591.1 |
| 25 | 0.001 | plain | 4910 | 41.6 | 50.4 | 63.6 | 77.6 | 100.3 |
| 25 | 0.001 | correlated | 4910 | 121.7 | 146.0 | 183.1 | 253.6 | 368.4 |
| 25 | 0.005 | plain | 636 | 425.3 | 558.2 | 694.8 | 775.2 | 919.0 |
| 25 | 0.005 | correlated | 636 | 1050.2 | 1245.0 | 1697.5 | 2645.5 | 2712.8 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 41,065 | 1.00 |
| 0.001 | plain | 2 | 81,191 | 1.98 |
| 0.001 | plain | 4 | 161,454 | 3.93 |
| 0.001 | plain | 8 | 199,943 | 4.87 |
| 0.001 | correlated | 1 | 14,546 | 1.00 |
| 0.001 | correlated | 2 | 28,147 | 1.94 |
| 0.001 | correlated | 4 | 46,811 | 3.22 |
| 0.001 | correlated | 8 | 65,810 | 4.52 |
| 0.005 | plain | 1 | 4,401 | 1.00 |
| 0.005 | plain | 2 | 8,577 | 1.95 |
| 0.005 | plain | 4 | 16,799 | 3.82 |
| 0.005 | plain | 8 | 21,658 | 4.92 |
| 0.005 | correlated | 1 | 1,837 | 1.00 |
| 0.005 | correlated | 2 | 3,585 | 1.95 |
| 0.005 | correlated | 4 | 5,795 | 3.15 |
| 0.005 | correlated | 8 | 8,920 | 4.86 |
