"""Before / after tables from the four JSON files of benches/detailed.py."""
import json, math, sys, os
R = sys.argv[1]
def load(n):
    f = f"{R}/{n}.json"
    j = json.load(open(f)); return {(s["family"], s["d"], s["p"], s["mode"]): s for s in j["speed"]}, j
gm = lambda x: math.exp(sum(map(math.log, x)) / len(x))
D = {n: load(n)[0] for n in ("full-before", "full-after", "quick-before", "quick-after")}
print("identical:", {n: f"{sum(s['identical'] for s in d.values())} of {len(d)}" for n, d in D.items()})
def group(k): return "p <= 0.002" if k[2] <= .002 else "p >= 0.005"
def cmp(b, a):
    out = {}
    for k in b:
        x, y = b[k], a[k]
        c = (y["rs_us"] / y["pm_us"]) / (x["rs_us"] / x["pm_us"])  # change of the ratio to PyMatching
        noise = max(x["rs_spread"], y["rs_spread"], x["pm_spread"], y["pm_spread"], 0.05)  # 5%: same build, run to run (90th percentile)
        out[k] = dict(change=c, raw=y["rs_us"] / x["rs_us"], pm=y["pm_us"] / x["pm_us"], noise=noise, before=x["rs_us"] / x["pm_us"], after=y["rs_us"] / y["pm_us"])
    return out
C = {"full": cmp(D["full-before"], D["full-after"]), "quick": cmp(D["quick-before"], D["quick-after"])}
def verdict(v): return "faster" if 1 - v["change"] > v["noise"] else "slower" if v["change"] - 1 > v["noise"] else "within spread"
if __name__ == "__main__":
    for r, c in C.items():
        print(f"\n### {r}\n| mode | noise rate | family | rows | before / PM | after / PM | change of ratio | raw after/before | PM after/before | faster / within / slower |\n|---|---|---|---|---|---|---|---|---|---|")
        for m in ("plain", "correlated"):
            for g in ("p <= 0.002", "p >= 0.005"):
                for fam in ("all", "rotated surface code", "unrotated surface code", "repetition code"):
                    v = [x for k, x in c.items() if k[3] == m and group(k) == g and fam in ("all", k[0])]
                    if v:
                        t = [verdict(x) for x in v]; q = lambda n: gm([x[n] for x in v])
                        print(f"| {m} | {g} | {fam} | {len(v)} | {q('before'):.3f} | {q('after'):.3f} | {q('change'):.3f} | {q('raw'):.3f} | {q('pm'):.3f} | {t.count('faster')} / {t.count('within spread')} / {t.count('slower')} |")
        s = sorted(x["noise"] for x in c.values()); print("spread median", f"{s[len(s)//2]:.3f}", "max", f"{s[-1]:.3f}", "| PM run to run", f"{min(x['pm'] for x in c.values()):.3f}-{max(x['pm'] for x in c.values()):.3f}")
    print("\n### rows\n| family | d | p | mode | before | after | change | raw | PM a/b | spread | verdict | quick change |")
    for k, v in C["full"].items():
        q = C["quick"].get(k); print(f"| {k[0]} | {k[1]} | {k[2]} | {k[3]} | {v['before']:.2f} | {v['after']:.2f} | {v['change']:.3f} | {v['raw']:.3f} | {v['pm']:.3f} | {v['noise']:.1%} | {verdict(v)} | {format(q['change'], '.3f') if q else ''} |")
