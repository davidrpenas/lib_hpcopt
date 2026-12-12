import sys, os, csv, glob
import numpy as np, h5py
outdir = sys.argv[1]
res = os.path.join(outdir, "results.h5")
tol = 1e-9
kinds = {"convergence":"convergence_id{k}.csv","gantt":"gantt_id{k}.csv",
         "hyper_gantt":"hyper_gantt_id{k}.csv","percentage":"percentage_id{k}.csv"}
def read_csv(p):
    with open(p) as f:
        r=csv.reader(f); h=[x.strip() for x in next(r)]
        rows=[[float(x) for x in row] for row in r if row and any(c.strip() for c in row)]
    return h, np.array(rows) if rows else np.zeros((0,len(h)))
checks=mism=0
with h5py.File(res,"r") as hf:
    for w in [k for k in hf if k.startswith("worker_")]:
        idp=int(w.split("_")[1]); g=hf[w]
        for kind,pat in kinds.items():
            cp=os.path.join(outdir,pat.format(k=idp))
            hp=f"csv/{kind}"
            if not os.path.exists(cp) and hp not in g: continue
            if os.path.exists(cp) != (hp in g):
                if kind=="percentage" and idp!=0: continue
                if kind=="convergence" and idp==0: continue
                print(f"  {w} {kind}: presence CSV={os.path.exists(cp)} H5={hp in g} MISMATCH"); mism+=1; continue
            hdr,arr=read_csv(cp); gg=g[hp]
            cols=[np.asarray(gg[c]) for c in hdr if c in gg]
            if len(cols)!=len(hdr): print(f"  {w} {kind}: column mismatch"); mism+=1; continue
            h5arr=np.column_stack(cols) if cols else np.zeros((0,len(hdr)))
            checks+=1
            if arr.shape!=h5arr.shape: print(f"  {w} {kind}: shape CSV{arr.shape} H5{h5arr.shape}"); mism+=1
            elif arr.size and not np.allclose(arr,h5arr,rtol=0,atol=tol):
                print(f"  {w} {kind}: values differ max|d|={np.max(np.abs(arr-h5arr)):.2e}"); mism+=1
print(f"comparisons={checks} mismatches={mism}", "ALL MATCH" if mism==0 and checks>0 else "DIFFERENCES")
