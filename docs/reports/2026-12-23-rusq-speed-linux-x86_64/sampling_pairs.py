import json,subprocess,stim,statistics as st,sys
S=sys.argv[1]; bins={v:f"{S}/t-{v}/release/examples/sample_detectors" for v in("sse2","avx2")}
print("20 alternating pairs per circuit; seconds as printed by the example")
for d,shots in((3,20_000_000),(5,5_000_000),(11,500_000),(21,100_000)):
    c=stim.Circuit.generated("surface_code:rotated_memory_z",distance=d,rounds=d,after_clifford_depolarization=.001,after_reset_flip_probability=.001,before_measure_flip_probability=.001,before_round_data_depolarization=.001)
    p=f"{S}/w/ab{d}.stim"; c.to_file(p); t={v:[] for v in bins}; ev={}
    for i in range(20):
        for v in (("sse2","avx2") if i%2 else ("avx2","sse2")):
            o=json.loads(subprocess.run([bins[v],p,str(shots)],capture_output=True,text=True,check=True).stdout); t[v].append(o["seconds"]); ev.setdefault(v,set()).add(o["detection_events"])
    r=sorted(b/a for a,b in zip(t["sse2"],t["avx2"]))
    q=lambda x:f"{st.median(x):.4f} [{min(x):.4f}-{max(x):.4f}]"
    print(f"d={d} shots={shots} | SSE2 {q(t['sse2'])} | AVX2 {q(t['avx2'])} | AVX2/SSE2 median {st.median(r):.3f}, middle half {r[5]:.3f}-{r[14]:.3f} | same events {ev['sse2']==ev['avx2']}",flush=True)
