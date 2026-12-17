"""Writes formats.json: random shots written by stim.write_shot_data_file in every
format, for rusq_stab/tests/formats.rs. Run with the repo's .venv Python."""
import base64, json, os, tempfile
import numpy as np
import stim

rng = np.random.default_rng(7)
cases = []
# (num_measurements, num_detectors, num_observables) layouts, including r8 runs past 255
layouts = [(0, 1, 0), (0, 7, 1), (0, 8, 0), (0, 9, 2), (13, 0, 0), (0, 300, 1), (270, 0, 0), (0, 64, 0), (0, 255, 0)]
for m, d, o in layouts:
    n = m + d + o
    for density in [0.0, 0.03, 0.5, 1.0]:
        shots = 64 if n > 100 else 128
        data = rng.random((shots, n)) < density
        case = {"m": m, "d": d, "o": o, "shots": ["".join("1" if b else "0" for b in row) for row in data], "files": {}}
        for fmt in ["01", "b8", "r8", "hits", "dets", "ptb64"]:
            with tempfile.TemporaryDirectory() as t:
                p = os.path.join(t, "x")
                stim.write_shot_data_file(data=data, path=p, format=fmt,
                                          num_measurements=m, num_detectors=d, num_observables=o)
                case["files"][fmt] = base64.b64encode(open(p, "rb").read()).decode()
        cases.append(case)
json.dump(cases, open(os.path.join(os.path.dirname(__file__), "formats.json"), "w"))
print(len(cases), "cases")
