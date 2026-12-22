# rust_matching vs PyMatching: Linux x86_64

2026-12-22; 12 CPUs; Python 3.14.4, stim 1.16.0, PyMatching 2.4.0; rustc 1.100.1 (20ddd0171 2026-11-25). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 84 measurements; predictions identical in 84.
- Ratio: geometric mean 0.83, best 0.40, worst 1.09.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.0005 | 120 | 100000 | 0 of 100000 | 0.13 | 0.12 | 0.92 | 0.34 | 0.33 | 0.98 | 10% | yes |
| 5 | 0.001 | 120 | 100000 | 1.10e-04 | 0.24 | 0.24 | 1.02 | 0.66 | 0.67 | 1.01 | 3% | yes |
| 5 | 0.002 | 120 | 100000 | 1.14e-03 | 0.49 | 0.52 | 1.07 | 1.38 | 1.42 | 1.03 | 2% | yes |
| 5 | 0.005 | 120 | 100000 | 1.67e-02 | 1.48 | 1.61 | 1.09 | 3.90 | 4.07 | 1.04 | 1% | yes |
| 5 | 0.01 | 120 | 100000 | 9.55e-02 | 3.62 | 3.87 | 1.07 | 9.12 | 9.40 | 1.03 | 1% | yes |
| 9 | 0.0005 | 720 | 100000 | 0 of 100000 | 0.88 | 0.79 | 0.90 | 2.36 | 2.19 | 0.93 | 1% | yes |
| 9 | 0.001 | 720 | 100000 | 0 of 100000 | 1.72 | 1.67 | 0.97 | 4.82 | 4.70 | 0.98 | 2% | yes |
| 9 | 0.002 | 720 | 100000 | 1.90e-04 | 3.79 | 3.72 | 0.98 | 10.55 | 10.13 | 0.96 | 1% | yes |
| 9 | 0.005 | 720 | 28230 | 7.93e-03 | 12.97 | 13.27 | 1.02 | 33.65 | 32.29 | 0.96 | 1% | yes |
| 9 | 0.01 | 720 | 10568 | 1.55e-01 | 37.11 | 38.38 | 1.03 | 90.96 | 89.44 | 0.98 | 0% | yes |
| 13 | 0.0005 | 2184 | 100000 | 0 of 100000 | 3.08 | 2.43 | 0.79 | 9.07 | 7.05 | 0.78 | 1% | yes |
| 13 | 0.001 | 2184 | 62119 | 0 of 62119 | 6.06 | 5.39 | 0.89 | 17.72 | 14.63 | 0.83 | 1% | yes |
| 13 | 0.002 | 2184 | 31326 | 0 of 31326 | 12.91 | 12.07 | 0.94 | 36.05 | 32.45 | 0.90 | 1% | yes |
| 13 | 0.005 | 2184 | 8208 | 4.14e-03 | 46.37 | 45.80 | 0.99 | 128.02 | 111.94 | 0.87 | 0% | yes |
| 13 | 0.01 | 2184 | 2593 | 2.20e-01 | 154.43 | 156.43 | 1.01 | 392.53 | 350.86 | 0.89 | 1% | yes |
| 17 | 0.0005 | 4896 | 50594 | 0 of 50594 | 7.63 | 5.82 | 0.76 | 22.31 | 16.72 | 0.75 | 1% | yes |
| 17 | 0.001 | 4896 | 26410 | 0 of 26410 | 14.75 | 12.40 | 0.84 | 46.87 | 34.65 | 0.74 | 6% | yes |
| 17 | 0.002 | 4896 | 12236 | 0 of 12236 | 31.67 | 28.19 | 0.89 | 103.30 | 76.76 | 0.74 | 1% | yes |
| 17 | 0.005 | 4896 | 3473 | 1.44e-03 | 119.37 | 111.25 | 0.93 | 358.14 | 267.42 | 0.75 | 1% | yes |
| 17 | 0.01 | 4896 | 926 | 2.80e-01 | 438.35 | 415.77 | 0.95 | 1154.10 | 931.17 | 0.81 | 1% | yes |
| 21 | 0.0005 | 9240 | 22871 | 0 of 22871 | 15.66 | 11.42 | 0.73 | 52.00 | 32.51 | 0.63 | 4% | yes |
| 21 | 0.001 | 9240 | 11559 | 0 of 11559 | 31.90 | 25.12 | 0.79 | 106.26 | 68.28 | 0.64 | 1% | yes |
| 21 | 0.002 | 9240 | 5458 | 0 of 5458 | 71.13 | 55.59 | 0.78 | 246.09 | 152.14 | 0.62 | 1% | yes |
| 21 | 0.005 | 9240 | 1420 | 0 of 1420 | 270.94 | 226.89 | 0.84 | 764.78 | 545.39 | 0.71 | 1% | yes |
| 21 | 0.01 | 9240 | 375 | 3.36e-01 | 1051.36 | 949.97 | 0.90 | 2637.42 | 2087.22 | 0.79 | 1% | yes |
| 25 | 0.0005 | 15600 | 11026 | 0 of 11026 | 29.52 | 20.12 | 0.68 | 103.75 | 57.33 | 0.55 | 1% | yes |
| 25 | 0.001 | 15600 | 5339 | 0 of 5339 | 58.92 | 42.32 | 0.72 | 219.89 | 119.24 | 0.54 | 1% | yes |
| 25 | 0.002 | 15600 | 2399 | 0 of 2399 | 143.11 | 99.00 | 0.69 | 499.60 | 270.82 | 0.54 | 1% | yes |
| 25 | 0.005 | 15600 | 699 | 1.43e-03 | 540.37 | 424.39 | 0.79 | 1584.34 | 999.01 | 0.63 | 1% | yes |
| 25 | 0.01 | 15600 | 200 | 4.25e-01 | 2175.96 | 1823.77 | 0.84 | 5347.15 | 3993.34 | 0.75 | 1% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 7.00e-05 | 0.47 | 0.46 | 0.99 | 1.28 | 1.29 | 1.00 | 2% | yes |
| 5 | 0.005 | 200 | 100000 | 1.18e-02 | 3.14 | 3.33 | 1.06 | 8.09 | 8.25 | 1.02 | 1% | yes |
| 9 | 0.001 | 1296 | 85987 | 0 of 85987 | 3.62 | 3.25 | 0.90 | 9.90 | 8.96 | 0.91 | 0% | yes |
| 9 | 0.005 | 1296 | 13336 | 4.50e-03 | 27.33 | 27.36 | 1.00 | 71.78 | 66.77 | 0.93 | 0% | yes |
| 13 | 0.001 | 4056 | 32723 | 0 of 32723 | 12.63 | 10.80 | 0.86 | 40.30 | 29.68 | 0.74 | 1% | yes |
| 13 | 0.005 | 4056 | 3949 | 1.77e-03 | 100.80 | 95.96 | 0.95 | 292.50 | 230.02 | 0.79 | 1% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.55 | 0.48 | 0.87 | 1.13 | 1.18 | 1.05 | 2% | yes |
| 25 | 0.01 | 624 | 67658 | 0 of 67658 | 5.82 | 5.71 | 0.98 | 13.01 | 13.21 | 1.01 | 1% | yes |
| 101 | 0.001 | 10200 | 34553 | 0 of 34553 | 11.43 | 8.57 | 0.75 | 27.42 | 19.82 | 0.72 | 2% | yes |
| 101 | 0.01 | 10200 | 2779 | 0 of 2779 | 121.11 | 102.44 | 0.85 | 358.36 | 255.19 | 0.71 | 1% | yes |
| 401 | 0.001 | 160800 | 727 | 0 of 727 | 486.19 | 223.49 | 0.46 | 1297.77 | 600.45 | 0.46 | 6% | yes |
| 401 | 0.01 | 160800 | 200 | 0 of 200 | 4716.89 | 2710.90 | 0.57 | 16947.15 | 6771.60 | 0.40 | 4% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 2.1 | 0.8 | 0.9 | 0.5 |
| rotated surface code | 5 | 120 | correlated | 3.3 | 1.9 | 1.2 | 0.8 |
| rotated surface code | 9 | 720 | plain | 8.4 | 4.2 | 2.8 | 2.2 |
| rotated surface code | 9 | 720 | correlated | 17.5 | 9.2 | 9.7 | 4.0 |
| rotated surface code | 13 | 2184 | plain | 20.5 | 9.7 | 7.7 | 5.7 |
| rotated surface code | 13 | 2184 | correlated | 54.4 | 26.5 | 32.4 | 13.0 |
| rotated surface code | 17 | 4896 | plain | 41.4 | 19.6 | 16.5 | 11.3 |
| rotated surface code | 17 | 4896 | correlated | 132.1 | 60.6 | 74.6 | 28.5 |
| rotated surface code | 21 | 9240 | plain | 72.8 | 36.2 | 31.1 | 19.8 |
| rotated surface code | 21 | 9240 | correlated | 292.9 | 123.6 | 144.6 | 58.6 |
| rotated surface code | 25 | 15600 | plain | 120.2 | 58.8 | 52.2 | 32.4 |
| rotated surface code | 25 | 15600 | correlated | 550.4 | 219.6 | 248.9 | 101.0 |
| unrotated surface code | 5 | 200 | plain | 3.4 | 1.5 | 1.1 | 0.9 |
| unrotated surface code | 5 | 200 | correlated | 6.0 | 3.4 | 2.6 | 1.5 |
| unrotated surface code | 9 | 1296 | plain | 16.5 | 7.1 | 6.2 | 4.2 |
| unrotated surface code | 9 | 1296 | correlated | 34.1 | 16.6 | 19.0 | 8.4 |
| unrotated surface code | 13 | 4056 | plain | 40.1 | 18.7 | 15.3 | 11.2 |
| unrotated surface code | 13 | 4056 | correlated | 113.9 | 52.5 | 62.8 | 26.6 |
| repetition code | 25 | 624 | plain | 1.5 | 0.6 | 1.2 | 0.6 |
| repetition code | 25 | 624 | correlated | 2.4 | 1.1 | 1.9 | 1.0 |
| repetition code | 101 | 10200 | plain | 19.3 | 7.4 | 17.8 | 7.6 |
| repetition code | 101 | 10200 | correlated | 35.4 | 15.3 | 28.2 | 15.8 |
| repetition code | 401 | 160800 | plain | 402.3 | 135.0 | 284.8 | 115.3 |
| repetition code | 401 | 160800 | correlated | 894.5 | 316.4 | 446.4 | 275.5 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.001 | plain | 100000 | 1.4 | 2.9 | 5.4 | 11.6 | 47.5 |
| 9 | 0.001 | correlated | 100000 | 4.1 | 7.9 | 13.8 | 22.4 | 125.6 |
| 9 | 0.005 | plain | 28230 | 11.9 | 20.9 | 35.1 | 48.8 | 78.8 |
| 9 | 0.005 | correlated | 28230 | 30.6 | 49.3 | 74.9 | 99.4 | 168.3 |
| 17 | 0.001 | plain | 26410 | 12.1 | 16.4 | 23.6 | 37.7 | 67.0 |
| 17 | 0.001 | correlated | 26410 | 33.9 | 45.3 | 59.2 | 75.7 | 267.6 |
| 17 | 0.005 | plain | 3473 | 106.3 | 142.7 | 199.4 | 353.9 | 386.1 |
| 17 | 0.005 | correlated | 3473 | 262.8 | 333.4 | 413.0 | 550.5 | 716.0 |
| 25 | 0.001 | plain | 5339 | 41.6 | 50.4 | 64.2 | 85.9 | 105.1 |
| 25 | 0.001 | correlated | 5339 | 119.7 | 142.6 | 172.6 | 219.6 | 362.5 |
| 25 | 0.005 | plain | 699 | 404.1 | 484.1 | 612.9 | 756.1 | 1289.9 |
| 25 | 0.005 | correlated | 699 | 978.0 | 1124.8 | 1359.2 | 1922.8 | 2010.6 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 41,179 | 1.00 |
| 0.001 | plain | 2 | 81,359 | 1.98 |
| 0.001 | plain | 4 | 155,309 | 3.77 |
| 0.001 | plain | 8 | 193,520 | 4.70 |
| 0.001 | correlated | 1 | 14,631 | 1.00 |
| 0.001 | correlated | 2 | 23,023 | 1.57 |
| 0.001 | correlated | 4 | 46,993 | 3.21 |
| 0.001 | correlated | 8 | 65,792 | 4.50 |
| 0.005 | plain | 1 | 4,421 | 1.00 |
| 0.005 | plain | 2 | 8,695 | 1.97 |
| 0.005 | plain | 4 | 15,782 | 3.57 |
| 0.005 | plain | 8 | 21,334 | 4.83 |
| 0.005 | correlated | 1 | 1,808 | 1.00 |
| 0.005 | correlated | 2 | 3,550 | 1.96 |
| 0.005 | correlated | 4 | 6,001 | 3.32 |
| 0.005 | correlated | 8 | 8,170 | 4.52 |
