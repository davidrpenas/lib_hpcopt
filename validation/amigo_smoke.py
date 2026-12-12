import subprocess, os, sys, numpy as np

BIN = "./bin/paralleltestbed_CORE"
bench = int(sys.argv[1]) if len(sys.argv) > 1 else 0
x0val = float(sys.argv[2]) if len(sys.argv) > 2 else 0.5
h = 1e-6

env = dict(os.environ)
env["LD_LIBRARY_PATH"] = "/opt/cesga/2020/software/Core/python/3.9.9/lib:" + env.get("LD_LIBRARY_PATH","")

def run(points):
    np_ = len(points); dim = len(points[0])
    with open("/tmp/pts.txt","w") as f:
        f.write(f"{np_} {dim}\n")
        for p in points:
            f.write(" ".join(f"{v:.17g}" for v in p) + "\n")
    r = subprocess.run([BIN,"--derivcheck",str(bench),"/tmp/pts.txt","/tmp/out.txt"],
                       env=env, capture_output=True, text=True)
    if r.returncode != 0:
        print("STDERR:", r.stderr[-800:]); sys.exit(1)
    return parse("/tmp/out.txt")

def parse(path):
    recs=[]; cur=None
    for line in open(path):
        t=line.split()
        if not t: continue
        if t[0]=="DIM":  # header: DIM n M m NP np
            hdr={"dim":int(t[1]),"m":int(t[3]),"np":int(t[5])}
        elif t[0]=="POINT":
            cur={}; recs.append(cur)
        elif t[0]=="COST": cur["cost"]=float(t[1])
        elif t[0]=="G": cur["g"]=np.array([float(v) for v in t[1:]])
        elif t[0]=="R": cur["r"]=np.array([float(v) for v in t[1:]])
        elif t[0]=="J": cur["j"]=np.array([float(v) for v in t[1:]])
    return hdr, recs

# query dim first
with open("/tmp/q.txt","w") as f: f.write("1 0\n")
q = subprocess.run([BIN,"--derivcheck",str(bench),"/tmp/q.txt","/tmp/qo.txt"],
                   env=env, capture_output=True, text=True)
dim = int([l for l in q.stdout.split("\n") if l.startswith("DIM")][0].split()[1])
print("model dim =", dim)

x0 = np.full(dim, x0val)
pts=[x0.copy()]
for i in range(dim):
    xp=x0.copy(); xp[i]+=h; pts.append(xp)
    xm=x0.copy(); xm[i]-=h; pts.append(xm)

hdr, recs = run(pts)
m = hdr["m"]
base = recs[0]
g_a = base["g"]; R = base["r"]; cost = base["cost"]
print(f"m={m}  cost={cost:.8g}  0.5||R||^2={0.5*R@R:.8g}  ||g_analytic||={np.linalg.norm(g_a):.6g}")

g_fd = np.empty(dim)
for i in range(dim):
    cp = recs[1+2*i]["cost"]; cm = recs[2+2*i]["cost"]
    g_fd[i] = (cp-cm)/(2*h)
rel = np.abs(g_a-g_fd)/np.maximum(np.abs(g_fd),1e-8)
print("g_analytic[:5] =", np.array2string(g_a[:5], precision=4))
print("g_fd[:5]       =", np.array2string(g_fd[:5], precision=4))
print(f"gradient median rel err = {np.median(rel):.3e}   max rel err = {rel.max():.3e}")
print("NOTE: cost==0.5||R||^2 ?", np.isclose(cost, 0.5*R@R, rtol=1e-6))
