"""Writes cli.json: outputs of Stim's and PyMatching's command lines, for
rusq_cli/tests/cli.rs. Run with the repo's .venv Python (stim, pymatching)."""
import base64, json, os, subprocess, tempfile

BIN = os.path.dirname(os.path.abspath(os.sys.executable))
STIM, PYM = os.path.join(BIN, "stim"), os.path.join(BIN, "pymatching")
FORMATS = ["01", "b8", "r8", "hits", "dets", "ptb64"]
tmp = tempfile.mkdtemp()


def run(cmd, stdin=b""):
    r = subprocess.run(cmd, input=stdin, capture_output=True)
    # Stim's command line exits with 0 even when it fails, so check stderr too.
    assert r.returncode == 0 and not r.stderr, (cmd, r.stderr)
    return r.stdout


def b64(b):
    return base64.b64encode(b).decode()


out = {"gen": [], "analyze": [], "sample": [], "decode": [], "convert": []}

gens = [
    ["surface_code", "rotated_memory_z", 3, 3, ["--after_clifford_depolarization", "0.001"]],
    ["surface_code", "rotated_memory_x", 5, 2, ["--before_measure_flip_probability", "0.01",
                                                "--after_reset_flip_probability", "0.02"]],
    ["surface_code", "unrotated_memory_z", 3, 4, ["--before_round_data_depolarization", "0.003"]],
    ["repetition_code", "memory", 7, 10, ["--after_clifford_depolarization", "0.01"]],
    ["color_code", "memory_xyz", 5, 3, ["--after_clifford_depolarization", "0.002",
                                        "--before_measure_flip_probability", "0.002"]],
]
for code, task, d, r, noise in gens:
    args = ["--code", code, "--task", task, "--distance", str(d), "--rounds", str(r)] + noise
    text = run([STIM, "gen"] + args).decode()
    text = "".join(l + "\n" for l in text.splitlines() if not l.startswith("#"))
    out["gen"].append({"args": args, "circuit": text})

# analyze_errors with several flag sets on the generated circuits
flag_sets = [[], ["--decompose_errors"], ["--decompose_errors", "--fold_loops"],
             ["--fold_loops"], ["--approximate_disjoint_errors", "--decompose_errors"]]
for g in out["gen"]:
    for flags in flag_sets:
        # The color code's errors don't decompose into graphlike parts (Stim and Rusq agree).
        if "color_code" in g["args"] and "--decompose_errors" in flags:
            continue
        dem = run([STIM, "analyze_errors"] + flags, g["circuit"].encode()).decode()
        out["analyze"].append({"circuit": g["circuit"], "flags": flags, "dem": dem})
pc2 = "R 0 1\nPAULI_CHANNEL_2(" + ",".join(["0.01"] * 15) + ") 0 1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]\n"
for flags in [["--approximate_disjoint_errors"], ["--approximate_disjoint_errors", "0.5"]]:
    dem = run([STIM, "analyze_errors"] + flags, pc2.encode()).decode()
    out["analyze"].append({"circuit": pc2, "flags": flags, "dem": dem})
# A component above 0.5: approximated with the flag alone (threshold 1), not with 0.5.
pc1 = "R 0 1\nPAULI_CHANNEL_2(0, 0, 0, 0.6, 0, 0, 0, 0, 0, 0, 0, 0, 0.1, 0, 0) 0 1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]\n"
dem = run([STIM, "analyze_errors", "--approximate_disjoint_errors"], pc1.encode()).decode()
out["analyze"].append({"circuit": pc1, "flags": ["--approximate_disjoint_errors"], "dem": dem})

# noiseless sampling is deterministic: the bytes must match
det = "X 1 3\nH 4\nH 4\nCX 3 5\nM 0 1 2 3 4 5\nRX 7\nMX 7\nMPP Z0*Z1\nM !1\n"
big = "X " + " ".join(str(q) for q in range(0, 300, 3)) + "\nM " + " ".join(str(q) for q in range(300)) + "\n"
for circuit in [det, big]:
    for fmt in FORMATS:
        data = run([STIM, "sample", "--shots", "64", "--out_format", fmt], circuit.encode())
        out["sample"].append({"circuit": circuit, "format": fmt, "data": b64(data)})

# decoding: Stim samples, PyMatching predictions and mistake counts
for i, g in enumerate(out["gen"][:4]):
    c = os.path.join(tmp, f"c{i}.stim")
    open(c, "w").write(g["circuit"])
    dem = os.path.join(tmp, f"c{i}.dem")
    run([STIM, "analyze_errors", "--in", c, "--out", dem, "--decompose_errors"])
    dets, obs = os.path.join(tmp, "d.b8"), os.path.join(tmp, "o.b8")
    run([STIM, "detect", "--in", c, "--shots", "3000", "--seed", str(i), "--out", dets,
         "--out_format", "b8", "--obs_out", obs, "--obs_out_format", "b8"])
    pred = run([PYM, "predict", "--dem", dem, "--in", dets, "--in_format", "b8", "--out_format", "01"])
    count = run([PYM, "count_mistakes", "--dem", dem, "--in", dets, "--in_format", "b8",
                 "--obs_in", obs, "--obs_in_format", "b8"]).decode()
    # the same events with the observables appended, in r8
    app = run([STIM, "detect", "--in", c, "--shots", "3000", "--seed", str(i), "--out_format", "r8",
               "--append_observables"])
    count_app = run([PYM, "count_mistakes", "--dem", dem, "--in", "/dev/stdin", "--in_format", "r8",
                     "--in_includes_appended_observables"], app).decode()
    out["decode"].append({"dem": open(dem).read(), "dets_b8": b64(open(dets, "rb").read()),
                          "obs_b8": b64(open(obs, "rb").read()), "predictions_01": pred.decode(),
                          "count": count, "appended_r8": b64(app), "count_appended": count_app})

# convert between every pair of formats on detect output of the color code
c = os.path.join(tmp, "cc.stim")
open(c, "w").write(out["gen"][4]["circuit"])
src = run([STIM, "detect", "--in", c, "--shots", "128", "--seed", "5", "--out_format", "01",
           "--append_observables"])
import numpy as np
import stim
bits = np.array([[ch == "1" for ch in line] for line in src.decode().split()], dtype=np.bool_)
for fin in FORMATS:
    p = os.path.join(tmp, "in." + fin)
    stim.write_shot_data_file(data=bits, path=p, format=fin,
                              num_detectors=bits.shape[1] - 1, num_observables=1)
    data = open(p, "rb").read()
    # `stim convert` can't write ptb64 ("SAMPLE_FORMAT_PTB64 incompatible with
    # SingleMeasurementRecord"); the ptb64 writer is checked in rusq_stab/tests/formats.rs.
    for fout in [f for f in FORMATS if f != "ptb64"]:
        conv = run([STIM, "convert", "--in_format", fin, "--out_format", fout, "--circuit", c,
                    "--types", "DL"], data)
        out["convert"].append({"circuit": out["gen"][4]["circuit"], "in_format": fin,
                               "out_format": fout, "in": b64(data), "out": b64(conv)})

json.dump(out, open(os.path.join(os.path.dirname(__file__), "cli.json"), "w"))
print({k: len(v) for k, v in out.items()})
