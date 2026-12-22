# Run 1 vs run 2: time ratio rust_matching / PyMatching

Below 1: rust_matching is faster. The difference is measurement noise.

| code | d | p | mode | run 1 | run 2 | abs. difference |
|---|---|---|---|---|---|---|
| rotated surface code | 5 | 0.0005 | plain | 0.917 | 0.921 | 0.004 |
| rotated surface code | 5 | 0.0005 | correlated | 1.001 | 0.981 | 0.020 |
| rotated surface code | 5 | 0.001 | plain | 1.028 | 1.022 | 0.005 |
| rotated surface code | 5 | 0.001 | correlated | 1.012 | 1.007 | 0.005 |
| rotated surface code | 5 | 0.002 | plain | 1.062 | 1.065 | 0.003 |
| rotated surface code | 5 | 0.002 | correlated | 1.040 | 1.031 | 0.009 |
| rotated surface code | 5 | 0.005 | plain | 1.164 | 1.092 | 0.073 |
| rotated surface code | 5 | 0.005 | correlated | 1.045 | 1.043 | 0.002 |
| rotated surface code | 5 | 0.01 | plain | 1.131 | 1.071 | 0.060 |
| rotated surface code | 5 | 0.01 | correlated | 1.033 | 1.031 | 0.002 |
| rotated surface code | 9 | 0.0005 | plain | 0.867 | 0.900 | 0.033 |
| rotated surface code | 9 | 0.0005 | correlated | 0.912 | 0.931 | 0.019 |
| rotated surface code | 9 | 0.001 | plain | 0.946 | 0.970 | 0.024 |
| rotated surface code | 9 | 0.001 | correlated | 0.969 | 0.976 | 0.008 |
| rotated surface code | 9 | 0.002 | plain | 0.979 | 0.980 | 0.002 |
| rotated surface code | 9 | 0.002 | correlated | 0.943 | 0.960 | 0.017 |
| rotated surface code | 9 | 0.005 | plain | 1.026 | 1.023 | 0.003 |
| rotated surface code | 9 | 0.005 | correlated | 0.962 | 0.960 | 0.002 |
| rotated surface code | 9 | 0.01 | plain | 1.025 | 1.034 | 0.010 |
| rotated surface code | 9 | 0.01 | correlated | 0.987 | 0.983 | 0.004 |
| rotated surface code | 13 | 0.0005 | plain | 0.794 | 0.788 | 0.006 |
| rotated surface code | 13 | 0.0005 | correlated | 0.777 | 0.777 | 0.000 |
| rotated surface code | 13 | 0.001 | plain | 0.931 | 0.890 | 0.041 |
| rotated surface code | 13 | 0.001 | correlated | 0.796 | 0.826 | 0.030 |
| rotated surface code | 13 | 0.002 | plain | 0.950 | 0.935 | 0.015 |
| rotated surface code | 13 | 0.002 | correlated | 0.847 | 0.900 | 0.053 |
| rotated surface code | 13 | 0.005 | plain | 0.982 | 0.988 | 0.006 |
| rotated surface code | 13 | 0.005 | correlated | 0.873 | 0.874 | 0.001 |
| rotated surface code | 13 | 0.01 | plain | 0.989 | 1.013 | 0.024 |
| rotated surface code | 13 | 0.01 | correlated | 0.930 | 0.894 | 0.036 |
| rotated surface code | 17 | 0.0005 | plain | 0.756 | 0.763 | 0.007 |
| rotated surface code | 17 | 0.0005 | correlated | 0.687 | 0.749 | 0.063 |
| rotated surface code | 17 | 0.001 | plain | 0.833 | 0.840 | 0.008 |
| rotated surface code | 17 | 0.001 | correlated | 0.737 | 0.739 | 0.002 |
| rotated surface code | 17 | 0.002 | plain | 0.889 | 0.890 | 0.001 |
| rotated surface code | 17 | 0.002 | correlated | 0.769 | 0.743 | 0.026 |
| rotated surface code | 17 | 0.005 | plain | 0.932 | 0.932 | 0.000 |
| rotated surface code | 17 | 0.005 | correlated | 0.801 | 0.747 | 0.055 |
| rotated surface code | 17 | 0.01 | plain | 0.952 | 0.949 | 0.003 |
| rotated surface code | 17 | 0.01 | correlated | 0.822 | 0.807 | 0.015 |
| rotated surface code | 21 | 0.0005 | plain | 0.745 | 0.729 | 0.015 |
| rotated surface code | 21 | 0.0005 | correlated | 0.624 | 0.625 | 0.001 |
| rotated surface code | 21 | 0.001 | plain | 0.765 | 0.787 | 0.022 |
| rotated surface code | 21 | 0.001 | correlated | 0.655 | 0.643 | 0.012 |
| rotated surface code | 21 | 0.002 | plain | 0.827 | 0.782 | 0.045 |
| rotated surface code | 21 | 0.002 | correlated | 0.641 | 0.618 | 0.022 |
| rotated surface code | 21 | 0.005 | plain | 0.860 | 0.837 | 0.023 |
| rotated surface code | 21 | 0.005 | correlated | 0.707 | 0.713 | 0.006 |
| rotated surface code | 21 | 0.01 | plain | 0.891 | 0.904 | 0.013 |
| rotated surface code | 21 | 0.01 | correlated | 0.788 | 0.791 | 0.003 |
| rotated surface code | 25 | 0.0005 | plain | 0.714 | 0.681 | 0.032 |
| rotated surface code | 25 | 0.0005 | correlated | 0.526 | 0.553 | 0.026 |
| rotated surface code | 25 | 0.001 | plain | 0.696 | 0.718 | 0.022 |
| rotated surface code | 25 | 0.001 | correlated | 0.547 | 0.542 | 0.005 |
| rotated surface code | 25 | 0.002 | plain | 0.695 | 0.692 | 0.003 |
| rotated surface code | 25 | 0.002 | correlated | 0.556 | 0.542 | 0.014 |
| rotated surface code | 25 | 0.005 | plain | 0.787 | 0.785 | 0.001 |
| rotated surface code | 25 | 0.005 | correlated | 0.640 | 0.631 | 0.009 |
| rotated surface code | 25 | 0.01 | plain | 0.840 | 0.838 | 0.002 |
| rotated surface code | 25 | 0.01 | correlated | 0.711 | 0.747 | 0.035 |
| unrotated surface code | 5 | 0.001 | plain | 0.973 | 0.985 | 0.012 |
| unrotated surface code | 5 | 0.001 | correlated | 1.006 | 1.001 | 0.005 |
| unrotated surface code | 5 | 0.005 | plain | 1.061 | 1.062 | 0.001 |
| unrotated surface code | 5 | 0.005 | correlated | 1.027 | 1.021 | 0.006 |
| unrotated surface code | 9 | 0.001 | plain | 0.902 | 0.900 | 0.002 |
| unrotated surface code | 9 | 0.001 | correlated | 0.849 | 0.906 | 0.057 |
| unrotated surface code | 9 | 0.005 | plain | 0.989 | 1.001 | 0.012 |
| unrotated surface code | 9 | 0.005 | correlated | 0.933 | 0.930 | 0.002 |
| unrotated surface code | 13 | 0.001 | plain | 0.844 | 0.856 | 0.011 |
| unrotated surface code | 13 | 0.001 | correlated | 0.732 | 0.736 | 0.005 |
| unrotated surface code | 13 | 0.005 | plain | 0.945 | 0.952 | 0.008 |
| unrotated surface code | 13 | 0.005 | correlated | 0.765 | 0.786 | 0.021 |
| repetition code | 25 | 0.001 | plain | 0.831 | 0.870 | 0.039 |
| repetition code | 25 | 0.001 | correlated | 0.946 | 1.046 | 0.100 |
| repetition code | 25 | 0.01 | plain | 0.991 | 0.982 | 0.009 |
| repetition code | 25 | 0.01 | correlated | 1.026 | 1.015 | 0.011 |
| repetition code | 101 | 0.001 | plain | 0.711 | 0.750 | 0.039 |
| repetition code | 101 | 0.001 | correlated | 0.744 | 0.723 | 0.021 |
| repetition code | 101 | 0.01 | plain | 0.905 | 0.846 | 0.059 |
| repetition code | 101 | 0.01 | correlated | 0.712 | 0.712 | 0.000 |
| repetition code | 401 | 0.001 | plain | 0.442 | 0.460 | 0.018 |
| repetition code | 401 | 0.001 | correlated | 0.457 | 0.463 | 0.006 |
| repetition code | 401 | 0.01 | plain | 0.501 | 0.575 | 0.074 |
| repetition code | 401 | 0.01 | correlated | 0.401 | 0.400 | 0.001 |
