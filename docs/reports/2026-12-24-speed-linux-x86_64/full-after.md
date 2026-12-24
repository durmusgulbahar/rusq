# rust_matching vs PyMatching: Linux x86_64

2026-12-24; 12 CPUs; Python 3.14.4, stim 1.16.0, PyMatching 2.4.0; rustc 1.100.1 (20ddd0171 2026-11-25). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 84 measurements; predictions identical in 84.
- Ratio: geometric mean 0.79, best 0.41, worst 1.03.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.0005 | 120 | 100000 | 0 of 100000 | 0.13 | 0.12 | 0.91 | 0.34 | 0.32 | 0.95 | 4% | yes |
| 5 | 0.001 | 120 | 100000 | 1.10e-04 | 0.24 | 0.23 | 0.96 | 0.67 | 0.64 | 0.96 | 3% | yes |
| 5 | 0.002 | 120 | 100000 | 1.14e-03 | 0.49 | 0.48 | 0.99 | 1.38 | 1.34 | 0.97 | 2% | yes |
| 5 | 0.005 | 120 | 100000 | 1.67e-02 | 1.46 | 1.41 | 0.97 | 3.90 | 3.78 | 0.97 | 2% | yes |
| 5 | 0.01 | 120 | 100000 | 9.55e-02 | 3.59 | 3.27 | 0.91 | 9.14 | 8.33 | 0.91 | 1% | yes |
| 9 | 0.0005 | 720 | 100000 | 0 of 100000 | 0.87 | 0.75 | 0.86 | 2.35 | 2.12 | 0.90 | 2% | yes |
| 9 | 0.001 | 720 | 100000 | 0 of 100000 | 1.72 | 1.64 | 0.95 | 4.83 | 4.39 | 0.91 | 1% | yes |
| 9 | 0.002 | 720 | 98792 | 1.62e-04 | 3.80 | 3.39 | 0.89 | 10.50 | 9.46 | 0.90 | 1% | yes |
| 9 | 0.005 | 720 | 29001 | 8.86e-03 | 13.04 | 11.29 | 0.87 | 33.61 | 29.30 | 0.87 | 0% | yes |
| 9 | 0.01 | 720 | 10659 | 1.57e-01 | 37.24 | 33.15 | 0.89 | 91.21 | 75.85 | 0.83 | 1% | yes |
| 13 | 0.0005 | 2184 | 100000 | 0 of 100000 | 3.11 | 2.48 | 0.80 | 8.66 | 6.93 | 0.80 | 1% | yes |
| 13 | 0.001 | 2184 | 61534 | 0 of 61534 | 6.03 | 5.02 | 0.83 | 17.77 | 14.36 | 0.81 | 1% | yes |
| 13 | 0.002 | 2184 | 31589 | 0 of 31589 | 12.96 | 10.94 | 0.84 | 37.65 | 30.83 | 0.82 | 0% | yes |
| 13 | 0.005 | 2184 | 8346 | 4.31e-03 | 46.67 | 39.20 | 0.84 | 126.10 | 97.52 | 0.77 | 1% | yes |
| 13 | 0.01 | 2184 | 2623 | 2.27e-01 | 153.27 | 124.45 | 0.81 | 374.55 | 290.46 | 0.78 | 1% | yes |
| 17 | 0.0005 | 4896 | 50426 | 0 of 50426 | 7.64 | 5.79 | 0.76 | 22.82 | 16.63 | 0.73 | 2% | yes |
| 17 | 0.001 | 4896 | 26201 | 0 of 26201 | 14.71 | 12.40 | 0.84 | 45.03 | 33.93 | 0.75 | 2% | yes |
| 17 | 0.002 | 4896 | 12186 | 0 of 12186 | 31.69 | 26.63 | 0.84 | 100.72 | 72.13 | 0.72 | 1% | yes |
| 17 | 0.005 | 4896 | 3378 | 1.48e-03 | 117.66 | 93.95 | 0.80 | 339.78 | 235.89 | 0.69 | 1% | yes |
| 17 | 0.01 | 4896 | 911 | 3.11e-01 | 435.74 | 345.51 | 0.79 | 1096.73 | 788.29 | 0.72 | 1% | yes |
| 21 | 0.0005 | 9240 | 23492 | 0 of 23492 | 15.88 | 11.53 | 0.73 | 49.11 | 33.49 | 0.68 | 1% | yes |
| 21 | 0.001 | 9240 | 11951 | 0 of 11951 | 30.36 | 24.14 | 0.79 | 102.92 | 67.39 | 0.65 | 2% | yes |
| 21 | 0.002 | 9240 | 5524 | 0 of 5524 | 63.72 | 52.79 | 0.83 | 221.82 | 143.40 | 0.65 | 1% | yes |
| 21 | 0.005 | 9240 | 1475 | 0 of 1475 | 269.83 | 197.86 | 0.73 | 774.62 | 489.17 | 0.63 | 1% | yes |
| 21 | 0.01 | 9240 | 383 | 3.52e-01 | 1058.93 | 776.36 | 0.73 | 2610.35 | 1747.22 | 0.67 | 1% | yes |
| 25 | 0.0005 | 15600 | 10789 | 0 of 10789 | 27.93 | 20.55 | 0.74 | 99.48 | 57.63 | 0.58 | 2% | yes |
| 25 | 0.001 | 15600 | 5451 | 0 of 5451 | 55.95 | 42.24 | 0.76 | 212.83 | 120.50 | 0.57 | 2% | yes |
| 25 | 0.002 | 15600 | 2517 | 0 of 2517 | 129.96 | 94.85 | 0.73 | 465.50 | 267.82 | 0.58 | 16% | yes |
| 25 | 0.005 | 15600 | 719 | 1.39e-03 | 493.10 | 364.61 | 0.74 | 1484.49 | 912.58 | 0.61 | 2% | yes |
| 25 | 0.01 | 15600 | 200 | 4.25e-01 | 2125.62 | 1557.50 | 0.73 | 5354.49 | 3444.48 | 0.64 | 1% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 7.00e-05 | 0.47 | 0.44 | 0.93 | 1.27 | 1.22 | 0.96 | 3% | yes |
| 5 | 0.005 | 200 | 100000 | 1.18e-02 | 3.16 | 2.86 | 0.91 | 8.05 | 7.49 | 0.93 | 1% | yes |
| 9 | 0.001 | 1296 | 98680 | 0 of 98680 | 3.57 | 3.10 | 0.87 | 10.33 | 8.67 | 0.84 | 1% | yes |
| 9 | 0.005 | 1296 | 13664 | 4.17e-03 | 27.33 | 23.94 | 0.88 | 70.81 | 58.93 | 0.83 | 1% | yes |
| 13 | 0.001 | 4056 | 30235 | 0 of 30235 | 12.64 | 10.13 | 0.80 | 37.76 | 28.77 | 0.76 | 1% | yes |
| 13 | 0.005 | 4056 | 4010 | 1.75e-03 | 99.87 | 80.21 | 0.80 | 278.24 | 201.53 | 0.72 | 1% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.55 | 0.47 | 0.85 | 1.13 | 1.16 | 1.03 | 3% | yes |
| 25 | 0.01 | 624 | 57797 | 0 of 57797 | 5.83 | 5.32 | 0.91 | 12.99 | 12.98 | 1.00 | 1% | yes |
| 101 | 0.001 | 10200 | 29481 | 0 of 29481 | 11.33 | 8.91 | 0.79 | 26.57 | 20.61 | 0.78 | 1% | yes |
| 101 | 0.01 | 10200 | 2851 | 0 of 2851 | 116.26 | 105.43 | 0.91 | 336.24 | 243.12 | 0.72 | 2% | yes |
| 401 | 0.001 | 160800 | 739 | 0 of 739 | 473.10 | 222.23 | 0.47 | 1272.36 | 593.16 | 0.47 | 9% | yes |
| 401 | 0.01 | 160800 | 200 | 0 of 200 | 5012.62 | 2540.38 | 0.51 | 16568.39 | 6712.71 | 0.41 | 6% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 2.0 | 0.8 | 0.9 | 0.5 |
| rotated surface code | 5 | 120 | correlated | 3.2 | 1.9 | 1.4 | 0.7 |
| rotated surface code | 9 | 720 | plain | 8.2 | 3.8 | 3.2 | 2.2 |
| rotated surface code | 9 | 720 | correlated | 18.5 | 9.3 | 10.1 | 4.1 |
| rotated surface code | 13 | 2184 | plain | 23.3 | 9.7 | 8.1 | 5.8 |
| rotated surface code | 13 | 2184 | correlated | 51.9 | 26.9 | 32.4 | 13.0 |
| rotated surface code | 17 | 4896 | plain | 40.1 | 19.4 | 16.6 | 11.2 |
| rotated surface code | 17 | 4896 | correlated | 128.1 | 62.7 | 74.7 | 28.6 |
| rotated surface code | 21 | 9240 | plain | 84.5 | 35.3 | 31.2 | 19.8 |
| rotated surface code | 21 | 9240 | correlated | 289.7 | 124.7 | 144.7 | 58.6 |
| rotated surface code | 25 | 15600 | plain | 115.8 | 58.3 | 52.3 | 32.3 |
| rotated surface code | 25 | 15600 | correlated | 540.3 | 227.0 | 248.8 | 101.0 |
| unrotated surface code | 5 | 200 | plain | 3.6 | 1.5 | 1.4 | 0.9 |
| unrotated surface code | 5 | 200 | correlated | 5.7 | 2.9 | 2.7 | 1.5 |
| unrotated surface code | 9 | 1296 | plain | 16.1 | 7.0 | 6.0 | 4.2 |
| unrotated surface code | 9 | 1296 | correlated | 33.6 | 17.2 | 19.3 | 8.4 |
| unrotated surface code | 13 | 4056 | plain | 39.1 | 18.2 | 15.5 | 11.1 |
| unrotated surface code | 13 | 4056 | correlated | 105.4 | 53.4 | 63.3 | 26.7 |
| repetition code | 25 | 624 | plain | 1.5 | 0.5 | 1.2 | 0.5 |
| repetition code | 25 | 624 | correlated | 2.3 | 1.1 | 1.8 | 1.0 |
| repetition code | 101 | 10200 | plain | 18.8 | 7.2 | 17.9 | 7.4 |
| repetition code | 101 | 10200 | correlated | 33.1 | 15.4 | 28.4 | 15.7 |
| repetition code | 401 | 160800 | plain | 391.9 | 129.0 | 284.7 | 120.9 |
| repetition code | 401 | 160800 | correlated | 890.8 | 300.0 | 446.1 | 275.6 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.001 | plain | 100000 | 1.4 | 2.7 | 4.9 | 11.3 | 379.4 |
| 9 | 0.001 | correlated | 100000 | 4.0 | 7.5 | 12.8 | 21.9 | 75.9 |
| 9 | 0.005 | plain | 29001 | 10.1 | 17.5 | 29.6 | 46.4 | 69.2 |
| 9 | 0.005 | correlated | 29001 | 27.4 | 43.4 | 65.0 | 88.8 | 122.4 |
| 17 | 0.001 | plain | 26201 | 11.5 | 15.4 | 22.0 | 34.9 | 71.1 |
| 17 | 0.001 | correlated | 26201 | 33.0 | 43.4 | 55.7 | 72.8 | 120.9 |
| 17 | 0.005 | plain | 3378 | 90.1 | 122.5 | 166.7 | 232.6 | 657.1 |
| 17 | 0.005 | correlated | 3378 | 227.8 | 289.8 | 362.3 | 488.8 | 577.5 |
| 25 | 0.001 | plain | 5451 | 41.7 | 49.4 | 62.5 | 98.0 | 110.4 |
| 25 | 0.001 | correlated | 5451 | 117.4 | 139.0 | 171.7 | 231.0 | 342.0 |
| 25 | 0.005 | plain | 719 | 355.3 | 426.4 | 559.7 | 729.9 | 1274.5 |
| 25 | 0.005 | correlated | 719 | 890.0 | 1019.1 | 1185.6 | 1818.6 | 2101.7 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 42,256 | 1.00 |
| 0.001 | plain | 2 | 83,370 | 1.97 |
| 0.001 | plain | 4 | 159,865 | 3.78 |
| 0.001 | plain | 8 | 193,510 | 4.58 |
| 0.001 | correlated | 1 | 14,990 | 1.00 |
| 0.001 | correlated | 2 | 25,768 | 1.72 |
| 0.001 | correlated | 4 | 43,881 | 2.93 |
| 0.001 | correlated | 8 | 65,526 | 4.37 |
| 0.005 | plain | 1 | 5,019 | 1.00 |
| 0.005 | plain | 2 | 10,065 | 2.01 |
| 0.005 | plain | 4 | 18,535 | 3.69 |
| 0.005 | plain | 8 | 23,379 | 4.66 |
| 0.005 | correlated | 1 | 2,046 | 1.00 |
| 0.005 | correlated | 2 | 3,899 | 1.91 |
| 0.005 | correlated | 4 | 6,656 | 3.25 |
| 0.005 | correlated | 8 | 9,153 | 4.47 |
