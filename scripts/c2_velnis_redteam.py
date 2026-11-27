"""Red-team re-check of the velocity-innovation NIS analysis (POST HOC).
Copied from .scratch/velnis_redteam/rt.py (not in git). Changes vs the original: (1) results path resolved from this file's location;
(2) header line; (3) the `cells` list also has qscale, rscale 1.5/4, lever 4/8, transpose, yaw90 (added so every cell of paper A Table 1 is checked;
numbers of the original 18 cells are unchanged).
Run:  .venv/bin/python -I scripts/c2_velnis_redteam.py > runs/c2_velnis_20261031/redteam.md
Reads only the aggregate-per-run results.jsonl of runs/c2_velnis_20261031/out (not in git).
"""
import json,sys,numpy as np
from pathlib import Path
from collections import defaultdict
print("POST HOC - red-team re-check of runs/c2_velnis_20261031 (thresholds: ordered cross-seed pair differences; up = 95% quantile, asym = 2.5%/97.5% quantiles). Not part of the C2 preregistration.\n")
R=str(Path(__file__).resolve().parent.parent/"runs/c2_velnis_20261031/out/results.jsonl")
X=defaultdict(lambda:defaultdict(dict))
for l in open(R):
    if l.strip():
        c=json.loads(l)
        if not c.get("failed"): X[c["label"]][c["drive"]][c["seed"]]=c
drives=sorted(X["base"])
WIN=lambda lb:"bias" if lb.startswith("biasdrift") else "init"
def pairs(det,win,seeds,mode="ordered"):
    out=[]
    for d in drives:
        m=X["base"][d]; ks=[s for s in sorted(m) if s in seeds and np.isfinite(m[s]["det"][win][det])]
        out+= [m[a]["det"][win][det]-m[b]["det"][win][det] for a in ks for b in ks if a!=b]
    return np.array(out)
def thr(x):
    return dict(up=np.quantile(x,.95),absq=np.quantile(np.abs(x),.95),lo=np.quantile(x,.025),hi=np.quantile(x,.975),sym=np.quantile(x,.975))
def fa(x,t):
    return dict(up=np.mean(x>t["up"]),abs=np.mean(np.abs(x)>t["absq"]),asym=np.mean((x<t["lo"])|(x>t["hi"])))
A=set(range(1000,1006));B=set(range(1006,1012))
print("== heldout FA (cross-seed pairs, ordered)")
for det in ["nis_mean","nisv_mean","nispv_mean"]:
  for win in ["init","bias"]:
    for nm,(tr,te) in {"B->A":(B,A),"A->B":(A,B)}.items():
        t=thr(pairs(det,win,tr)); x=pairs(det,win,te); f=fa(x,t)
        print(det,win,nm,{k:round(v,3) for k,v in f.items()},"thr up %.2f abs %.2f lo/hi %.2f/%.2f"%(t["up"],t["absq"],t["lo"],t["hi"]))
# same-world pair check: baseline vs baseline same seed is zero; instead check variance of d: cross-seed vs ?
def power(lb,det,t,mode,idx=None,stat=None):
    win=WIN(lb);per=[]
    for d in drives:
        r=[]
        for s,c in X[lb][d].items():
            b=X["base"][d].get(s)
            if b is None: continue
            x=c["det"][win][det]-b["det"][win][det]
            if not np.isfinite(x): continue
            r.append({"up":x>t["up"],"abs":abs(x)>t["absq"],"asym":(x<t["lo"])|(x>t["hi"])}[mode])
        if r: per.append(np.mean(r))
    return np.array(per)
def boot(v,n=2000):
    rng=np.random.default_rng(0);m=v[rng.integers(0,len(v),(n,len(v)))].mean(1);return np.quantile(m,.025),np.quantile(m,.975)
cells=["delay:0.1","delay:0.3","delay:0.5","gap:0.5","gap:1","gap:2","gap:4","offset:0.5","offset:1","offset:2","offset:4","offset:8","offset:16","biasdrift:3","biasdrift:6","biasdrift:16","lever:16","rscale:2.5","lever:4","lever:8","qscale:0.3","qscale:0.1","rscale:1.5","rscale:4","transpose:1","yaw90:1"]
print("== power  (thr from all 12 baseline seeds, ordered pairs)")
T={(det,w):thr(pairs(det,w,A|B)) for det in ["nis_mean","nisv_mean","nispv_mean"] for w in ["init","bias"]}
for det in ["nisv_mean","nispv_mean","nis_mean"]:
  print(det)
  for lb in cells:
    t=T[(det,WIN(lb))];row=[]
    for mode in ["up","abs","asym"]:
        v=power(lb,det,t,mode);lo,hi=boot(v);row.append("%s %.2f[%.2f,%.2f]"%(mode,v.mean(),lo,hi))
    print(" ",lb.ljust(13)," | ".join(row))
for det in ["nisv_mean","nispv_mean","nis_mean"]:
  for w in ["init","bias"]: print("thr",det,w,{k:round(float(v),2) for k,v in T[(det,w)].items()})

print("\n== extra: same-world d spread vs cross-seed baseline spread (nisv_mean init)")
def sw(lb,det,win):
    o=[]
    for d in drives:
        for s,c in X[lb][d].items():
            b=X["base"][d].get(s)
            if b: o.append(c["det"][win][det]-b["det"][win][det])
    return np.array(o)
cs=pairs("nisv_mean","init",A|B)
print("cross-seed d: sd %.2f IQR %.2f q95 %.2f"%(cs.std(),np.subtract(*np.quantile(cs,[.75,.25])),np.quantile(cs,.95)))
for lb in ["delay:0.1","delay:0.3","delay:0.5","gap:1","gap:2"]:
    x=sw(lb,"nisv_mean","init");print(lb,"same-world d: sd %.2f IQR %.2f med %.2f q95 %.2f"%(x.std(),np.subtract(*np.quantile(x,[.75,.25])),np.median(x),np.quantile(x,.95)))
print("\n== per-drive baseline level & held-out FA (up thr from B applied to A)")
t=thr(pairs("nisv_mean","init",B))
for d in drives:
    m=X["base"][d];v=[m[s]["det"]["init"]["nisv_mean"] for s in sorted(m)]
    ks=[s for s in sorted(m) if s in A]
    x=np.array([m[a]["det"]["init"]["nisv_mean"]-m[b]["det"]["init"]["nisv_mean"] for a in ks for b in ks if a!=b])
    print(d[-18:],"base mean %.2f med %.2f max %.1f  FA_up %.2f"%(np.mean(v),np.median(v),max(v),np.mean(x>t["up"])))
print("\n== log-ratio statistic")
def lpairs(det,win,seeds):
    o=[]
    for d in drives:
        m=X["base"][d];ks=[s for s in sorted(m) if s in seeds]
        o+=[np.log(m[a]["det"][win][det])-np.log(m[b]["det"][win][det]) for a in ks for b in ks if a!=b]
    return np.array(o)
for det in ["nisv_mean","nispv_mean"]:
  for nm,(tr,te) in {"B->A":(B,A),"A->B":(A,B)}.items():
    x=lpairs(det,"init",tr);y=lpairs(det,"init",te);print(det,nm,"FA_up heldout %.3f"%np.mean(y>np.quantile(x,.95)))
  tl=np.quantile(lpairs(det,"init",A|B),.95);tb=np.quantile(lpairs(det,"bias",A|B),.95)
  print(det,"logthr up init %.3f bias %.3f"%(tl,tb))
  for lb in cells:
    w=WIN(lb);t_=tl if w=="init" else tb;per=[]
    for d in drives:
        r=[]
        for s,c in X[lb][d].items():
            b=X["base"][d].get(s)
            if b: r.append(np.log(c["det"][w][det])-np.log(b["det"][w][det])>t_)
        if r: per.append(np.mean(r))
    v=np.array(per);lo,hi=boot(v);print("  ",lb.ljust(13),"%.2f[%.2f,%.2f]"%(v.mean(),lo,hi))

# ---------------------------------------------------------------------------------------------------------------
# v4 additions (round-2 closed-door S1/S8; POST HOC). Everything below is computed from results.jsonl; nothing hard-coded
# except the labels of the cells and the rule constants HEAVY_FA / the quantile levels.
# ---------------------------------------------------------------------------------------------------------------
print("\n\n######## v4 ADDITIONS: one-sided nisv_mean threshold sensitivity (init window) ########")
DET="nisv_mean"
def pairs_d(det,win,seeds,dr):
    out=[]
    for d in dr:
        m=X["base"][d]; ks=[s for s in sorted(m) if s in seeds and np.isfinite(m[s]["det"][win][det])]
        out+= [m[a]["det"][win][det]-m[b]["det"][win][det] for a in ks for b in ks if a!=b]
    return np.array(out)
def power_thr(lb,det,thr_up,dr):
    win=WIN(lb);per=[]
    for d in dr:
        r=[]
        for s,c in X[lb][d].items():
            b=X["base"][d].get(s)
            if b is None: continue
            x=c["det"][win][det]-b["det"][win][det]
            if np.isfinite(x): r.append(x>thr_up)
        if r: per.append(np.mean(r))
    return np.array(per)
def fa_thr(det,win,thr_up,dr,seeds=A|B):
    return float(np.mean(pairs_d(det,win,seeds,dr)>thr_up))
def fmt(v):
    lo,hi=boot(v); return "%.2f[%.2f,%.2f]"%(v.mean(),lo,hi)
CELLS2=["delay:0.5","gap:2"]
pool=pairs_d(DET,"init",A|B,drives)
tA=np.quantile(pairs_d(DET,"init",A,drives),.95); tB=np.quantile(pairs_d(DET,"init",B,drives),.95)
q={p:float(np.quantile(pool,p)) for p in (.90,.95,.975)}
print("pooled thresholds (all 17 drives, ordered cross-seed pairs): q90 %.3f q95 %.3f q97.5 %.3f"%(q[.90],q[.95],q[.975]))
print("seed-half q95 thresholds (computed): A-only %.3f  B-only %.3f   (the reviewer's 0.93 / 1.20 are these two, rounded)"%(tA,tB))
print("\n-- (a) power at reviewer-style fixed thresholds: rounded 0.93 / 0.98 / 1.20 (drive-cluster bootstrap CI over 17 drives)")
for lb in CELLS2:
    print(" ",lb.ljust(10)," | ".join("thr %.2f: %s"%(t,fmt(power_thr(lb,DET,t,drives))) for t in (0.93,0.98,1.20)))
print("\n-- (b) power at the computed seed-half q95 thresholds and pooled q95 (unrounded)")
for lb in CELLS2:
    print(" ",lb.ljust(10)," | ".join("%s %.3f: %s"%(n,t,fmt(power_thr(lb,DET,t,drives))) for n,t in (("A-half",tA),("pooled",q[.95]),("B-half",tB))))
print("\n-- (c) power at pooled quantile thresholds q90 / q95 / q97.5 (nominal one-sided FA 10% / 5% / 2.5%), with in-sample FA over all drives")
for lb in CELLS2:
    print(" ",lb.ljust(10)," | ".join("q%s=%.2f: %s"%(("%g"%(p*100)),q[p],fmt(power_thr(lb,DET,q[p],drives))) for p in (.90,.95,.975)))
print("  in-sample FA (pooled pairs > thr):"," ".join("q%g=%.3f"%(p*100,fa_thr(DET,"init",q[p],drives)) for p in (.90,.95,.975)))

# heavy-tail drives: determined by held-out one-sided FA per drive (threshold from the other seed half), pooled over both directions
HEAVY_FA=0.10   # 2x the nominal 5%; rule only, the drive list is computed
print("\n-- (d) heavy-tail drives, rule: per-drive held-out one-sided FA (q95 from the other seed half) > %.2f in EITHER direction (B->A as in the per-drive table above, or A->B)"%HEAVY_FA)
heavy=[]
for d in drives:
    xa=pairs_d(DET,"init",A,[d]); xb=pairs_d(DET,"init",B,[d])
    fBA=np.mean(xa>tB); fAB=np.mean(xb>tA)   # B->A: threshold from B applied to A pairs
    if max(fBA,fAB)>HEAVY_FA: heavy.append(d)
    print("  ",d[-18:],"FA B->A %.3f  A->B %.3f"%(fBA,fAB),"<- heavy" if d in heavy else "")
print("  heavy drives (%d): %s"%(len(heavy),", ".join(h[-18:] for h in heavy)))
keep=[d for d in drives if d not in heavy]
pk=pairs_d(DET,"init",A|B,keep)
qk={p:float(np.quantile(pk,p)) for p in (.90,.95,.975)}
print("  thresholds recomputed on the remaining %d drives: q90 %.3f q95 %.3f q97.5 %.3f"%(len(keep),qk[.90],qk[.95],qk[.975]))
print("  held-out FA on the remaining drives (thr from the other half, both directions): %.3f"%np.mean(np.concatenate([
      pairs_d(DET,"init",A,keep)>np.quantile(pairs_d(DET,"init",B,keep),.95), pairs_d(DET,"init",B,keep)>np.quantile(pairs_d(DET,"init",A,keep),.95)])))
print("  FA of the all-drive pooled q95 (%.3f) on the remaining drives only: %.3f ; on the heavy drives only: %.3f"%(
      q[.95],fa_thr(DET,"init",q[.95],keep),fa_thr(DET,"init",q[.95],heavy)))
print("  power on the remaining drives (cluster CI over %d drives):"%len(keep))
for lb in CELLS2:
    print("   ",lb.ljust(10),"thr all-drive q95 %.2f: %s | thr recomputed q95 %.2f: %s | recomputed q90 %.2f: %s | recomputed q97.5 %.2f: %s"%(
        q[.95],fmt(power_thr(lb,DET,q[.95],keep)),qk[.95],fmt(power_thr(lb,DET,qk[.95],keep)),qk[.90],fmt(power_thr(lb,DET,qk[.90],keep)),qk[.975],fmt(power_thr(lb,DET,qk[.975],keep))))
for lb in CELLS2:
    print("   ",lb.ljust(10),"fixed thresholds on the remaining drives: "+" | ".join("thr %.2f: %s"%(t,fmt(power_thr(lb,DET,t,keep))) for t in (0.93,0.98,1.20)))
print("  (recomputed thresholds are what a user would obtain from a baseline without the heavy-tail drives; the all-drive q95 shows the effect of removing drives from the evaluation only)")

# tail-allocation confound: two-sided 2.5/97.5 vs one-sided q95 on the same pooled pairs
print("\n-- (e) tail allocation: one-sided upper 5%% vs two-sided 2.5%% per tail (pooled, all drives): upper q95 %.2f vs upper q97.5 %.2f ; remaining drives: %.2f vs %.2f"%(q[.95],q[.975],qk[.95],qk[.975]))
for lb in CELLS2:
    print(" ",lb.ljust(10),"power one-sided q95 %s | upper-tail-only at q97.5 (2.5%%/tail upper cut) %s"%(fmt(power_thr(lb,DET,q[.95],drives)),fmt(power_thr(lb,DET,q[.975],drives))))

# log-ratio per-drive held-out FA (round-2 reviewer asked for it)
print("\n-- (f) log-ratio statistic (nisv_mean): per-drive held-out one-sided FA (q95 from the other half; B->A / A->B, heavy = either > %.2f)"%HEAVY_FA)
tlA=np.quantile(lpairs(DET,"init",A),.95); tlB=np.quantile(lpairs(DET,"init",B),.95)
fl={}
for d in drives:
    def lp(seeds):
        m=X["base"][d];ks=[s for s in sorted(m) if s in seeds]
        return np.array([np.log(m[a]["det"]["init"][DET])-np.log(m[b]["det"]["init"][DET]) for a in ks for b in ks if a!=b])
    fl[d]=max(np.mean(lp(A)>tlB),np.mean(lp(B)>tlA))
    print("  ",d[-18:],"FA B->A %.3f A->B %.3f"%(np.mean(lp(A)>tlB),np.mean(lp(B)>tlA)))
print("  max per-drive FA (either direction) %.3f ; drives with FA>%.2f: %d ; pooled held-out FA %.3f ; thresholds A-half %.3f B-half %.3f"%(max(fl.values()),HEAVY_FA,sum(v>HEAVY_FA for v in fl.values()),
      np.mean(np.concatenate([lpairs(DET,"init",A)>tlB,lpairs(DET,"init",B)>tlA])),tlA,tlB))
print("  log-ratio heavy drives (FA>%.2f): %s"%(HEAVY_FA,", ".join(d[-18:] for d in drives if fl[d]>HEAVY_FA) or "none"))
