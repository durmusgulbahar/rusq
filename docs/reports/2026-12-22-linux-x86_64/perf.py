import json,math,statistics as st
R=[json.load(open(f'bench-run{n}/linux-x86_64.json')) for n in (1,2)]
key=lambda r:(r['family'],r['d'],r['p'],r['mode'])
gm=lambda x:math.exp(sum(map(math.log,x))/len(x))
cell=lambda x:f"{gm(x):.2f} [{min(x):.2f}-{max(x):.2f}]"
sp=[{key(r):r['rs_us']/r['pm_us'] for r in d['speed']} for d in R]
tm=[{key(r):r['rs_load_ms']/r['pm_load_ms'] for r in d['load']} for d in R]
mb=[{key(r):r['rs_mb']/r['pm_mb'] for r in d['load']} for d in R]
G=[("plain p<=0.002","plain",0),("plain p>=0.005","plain",1),("correlated p<=0.002","correlated",0),("correlated p>=0.005","correlated",1)]
sel=lambda s,m,h:{k:v for k,v in s.items() if k[3]==m and (k[2]>=.005)==bool(h)}
print("| run | "+" | ".join(g[0] for g in G)+" | load time | memory |\n|"+"---|"*7)
for i in (0,1): print(f"| {i+1} | "+" | ".join(cell(list(sel(sp[i],m,h).values())) for _,m,h in G)+f" | {cell(list(tm[i].values()))} | {cell(list(mb[i].values()))} |")
def noise(a,b):
    d=sorted(abs(a[k]-b[k]) for k in a); return st.median(d),d[math.ceil(.9*len(d))-1],d[-1]
def nc(a,b): return "%.3f / %.3f / %.3f"%noise(a,b)
print("| noise: median / p90 / max abs. ratio difference | "+" | ".join(nc(sel(sp[0],m,h),sel(sp[1],m,h)) for _,m,h in G)+f" | {nc(tm[0],tm[1])} | {nc(mb[0],mb[1])} |")
print("\nALL speed rows:",len(sp[0]),"gm",[round(gm(list(s.values())),3) for s in sp],"noise",nc(sp[0],sp[1]),"identical",[sum(r['identical'] for r in d['speed']) for d in R])
c=dict(faster=0,slower=0,within=0); sl=[]
for k in sp[0]:
    a,b=sp[0][k],sp[1][k]; n=max(abs(a-b),noise(sp[0],sp[1])[1])
    v='faster' if max(a,b)<1-n else 'slower' if min(a,b)>1+n else 'within'; c[v]+=1
    if v=='slower': sl.append((k,round(a,2),round(b,2)))
print(c); print(*sl,sep="\n")
print("largest differences"); 
for k in sorted(sp[0],key=lambda k:-abs(sp[0][k]-sp[1][k]))[:8]: print(k,round(sp[0][k],2),round(sp[1][k],2))
with open('bench-comparison.md','w') as f:
    f.write("# Run 1 vs run 2: time ratio rust_matching / PyMatching\n\nBelow 1: rust_matching is faster. The difference is measurement noise.\n\n| code | d | p | mode | run 1 | run 2 | abs. difference |\n|"+"---|"*7+"\n")
    for k in sp[0]: f.write("| "+" | ".join(map(str,k))+f" | {sp[0][k]:.3f} | {sp[1][k]:.3f} | {abs(sp[0][k]-sp[1][k]):.3f} |\n")
