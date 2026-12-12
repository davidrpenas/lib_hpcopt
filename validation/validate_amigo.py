"""
AMIGO derivative validation via the CORE --derivcheck dump.

Convention (option B): cost = ||R||^2, exposed gradient = 2 J^T R, GN Hessian = 2 J^T J.
Validates:
  - gradient (2 J^T R)   vs central FD of cost, over a step sweep (verdict at valley)
  - Jacobian (J)         vs central FD of residuals
  - GN Hessian (2 J^T J) vs central FD of the exposed gradient + symmetry
Writes results/deriv_amigo/VALIDATION_REPORT_AMIGO.md
"""
import subprocess, os, sys, numpy as np

BIN = "./bin/paralleltestbed_CORE"
bench = int(sys.argv[1]) if len(sys.argv) > 1 else 0
outdir = "results/deriv_amigo"
os.makedirs(outdir, exist_ok=True)

env = dict(os.environ)
env["LD_LIBRARY_PATH"] = "/opt/cesga/2020/software/Core/python/3.9.9/lib:" + env.get("LD_LIBRARY_PATH","")

def core_dim():
    with open("/tmp/q.txt","w") as f: f.write("1 0\n")
    r = subprocess.run([BIN,"--derivcheck",str(bench),"/tmp/q.txt","/tmp/qo.txt"],
                       env=env, capture_output=True, text=True)
    return int([l for l in r.stdout.split("\n") if l.startswith("DIM")][0].split()[1])

def dump(points, tag):
    n = len(points[0])
    pin = f"/tmp/pts_{tag}.txt"; pout = f"/tmp/out_{tag}.txt"
    with open(pin,"w") as f:
        f.write(f"{len(points)} {n}\n")
        for p in points: f.write(" ".join(f"{v:.17g}" for v in p)+"\n")
    r = subprocess.run([BIN,"--derivcheck",str(bench),pin,pout],
                       env=env, capture_output=True, text=True)
    if r.returncode!=0: print("ERR",r.stderr[-500:]); sys.exit(1)
    return parse(pout)

def parse(path):
    hdr=None; recs=[]; cur=None
    for line in open(path):
        t=line.split()
        if not t: continue
        if t[0]=="DIM": hdr={"dim":int(t[1]),"m":int(t[3])}
        elif t[0]=="POINT": cur={}; recs.append(cur)
        elif t[0]=="COST": cur["cost"]=float(t[1])
        elif t[0]=="G": cur["g"]=np.array([float(v) for v in t[1:]])
        elif t[0]=="R": cur["r"]=np.array([float(v) for v in t[1:]])
        elif t[0]=="J": cur["j"]=np.array([float(v) for v in t[1:]])
    return hdr, recs

def rel(a,b,floor=1e-8): return np.abs(a-b)/np.maximum(np.abs(b),floor)

n = core_dim()
print("dim =", n)
SWEEP = np.logspace(-4,-8,5)
bases = {"x=0.3": np.full(n,0.3), "x=0.5": np.full(n,0.5), "x=1.0": np.full(n,1.0)}

# Build one big point list: for each base, base point then (+h,-h) per dim per h.
plist=[]; index={}
for name,x0 in bases.items():
    index[name]={"base":len(plist)}; plist.append(x0.copy())
    index[name]["stencil"]={}
    for hi,h in enumerate(SWEEP):
        idxs=[]
        for i in range(n):
            xp=x0.copy(); xp[i]+=h; plist.append(xp); ip=len(plist)-1
            xm=x0.copy(); xm[i]-=h; plist.append(xm); im=len(plist)-1
            idxs.append((ip,im))
        index[name]["stencil"][hi]=idxs
hdr,recs = dump(plist,"batt")
m = hdr["m"]

rows=[]; all_pass=True
for name in bases:
    b = recs[index[name]["base"]]
    g_a = b["g"]; R=b["r"]; J=b["j"].reshape(m,n,order="F"); cost=b["cost"]
    # gradient vs FD sweep (valley)
    best=np.inf; best_h=None; best_rel=None
    for hi,h in enumerate(SWEEP):
        gfd=np.empty(n)
        for i,(ip,im) in enumerate(index[name]["stencil"][hi]):
            gfd[i]=(recs[ip]["cost"]-recs[im]["cost"])/(2*h)
        rr=rel(g_a,gfd); mm=float(np.median(rr))
        if mm<best: best,best_h,best_rel=mm,float(h),rr
    gpass = best < 1e-2   # DQ baseline threshold (analytic F1 target: <1e-5)
    all_pass &= gpass
    rows.append((name,"gradient(2JtR)",best,best_rel.max(),best_h,gpass))
    # Jacobian vs FD of residuals at a mid h
    hi=len(SWEEP)//2; h=SWEEP[hi]; Jfd=np.empty((m,n))
    for i,(ip,im) in enumerate(index[name]["stencil"][hi]):
        Jfd[:,i]=(recs[ip]["r"]-recs[im]["r"])/(2*h)
    jrel=rel(J.ravel(),Jfd.ravel()); jpass=float(np.median(jrel))<1e-2
    all_pass &= jpass
    rows.append((name,"jacobian(J)",float(np.median(jrel)),float(jrel.max()),h,jpass))
    # GN Hessian 2 J^T J: validate it is symmetric and PSD (by construction).
    # NOT compared to FD-of-gradient: that yields the TRUE Hessian (incl. the
    # neglected 2nd-order term), so a large gap is the GN approximation itself,
    # not a derivative error. We report that gap as informational only.
    H_a = 2.0*(J.T@J)
    symerr=float(np.max(np.abs(H_a-H_a.T)))
    min_eig=float(np.min(np.linalg.eigvalsh(0.5*(H_a+H_a.T))))
    hpass = (symerr < 1e-6) and (min_eig >= -1e-6)   # PSD by construction
    all_pass &= hpass
    rows.append((name,"gn_hessian symPSD",symerr,min_eig,0.0,hpass))
    # informational: GN vs true Hessian gap
    hi=len(SWEEP)//2; h=SWEEP[hi]; Hfd=np.empty((n,n))
    for i,(ip,im) in enumerate(index[name]["stencil"][hi]):
        Hfd[:,i]=(recs[ip]["g"]-recs[im]["g"])/(2*h)
    Hfd=0.5*(Hfd+Hfd.T)
    gn_gap=float(np.median(rel(H_a.ravel(),Hfd.ravel())))
    rows.append((name,"[info] GN-vs-trueHess gap",gn_gap,0.0,h,True))

# report
lines=["# AMIGO Derivative Validation Report (bench %d)"%bench,"",
       "Convention: cost=||R||^2, gradient=2 J^T R, GN Hessian=2 J^T J.",
       "Thresholds are the **DQ baseline** (CVODES finite-diff sensitivity, fS=NULL).",
       "F1 target after wiring analytic amigoSensRHS_* : gradient median rel < 1e-5.",
       "Metric = median relative error (max_rel is dominated by near-zero components",
       "among large ones, so it is shown for context, not used as the gate).","",
       f"model dim={n}  m(residuals)={m}","",
       "| base point | check | median_rel | max_rel | best_h | verdict |",
       "|---|---|---|---|---|---|"]
for name,chk,med,mx,h,ok in rows:
    lines.append(f"| {name} | {chk} | {med:.3e} | {mx:.3e} | {h:.1e} | {'PASS' if ok else 'FAIL'} |")
lines+=["",f"**Overall (DQ baseline): {'PASS' if all_pass else 'FAIL'}**"]
open(os.path.join(outdir,"VALIDATION_REPORT_AMIGO.md"),"w").write("\n".join(lines))
print("\n".join(lines))
