#!/usr/bin/env python3
"""Generate B-series shade variants, B6 templates, and campaign inputs."""
import os, re

# the repository root: this script lives in tools/
L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AM = os.path.join(L, "inputs", "AMIGO")
CAMP = os.path.join(L, "inputs", "campaign")
os.makedirs(CAMP, exist_ok=True)

# --- B6 bounds from BioPredyn/B6/ggn.c (returnlowerbound/returnupperbound) ---
LB6 = [10.0]*4 + [-2.0]*29 + [5.0]*4      # 37 values
UB6 = [30.0]*4 + [ 2.0]*29 + [15.0]*4     # 37 values
assert len(LB6) == 37 and len(UB6) == 37
lb6 = ",".join(repr(v) for v in LB6)
ub6 = ",".join(repr(v) for v in UB6)


def set_field(xml, tag, val):
    return re.sub(r"<%s>[^<]*</%s>" % (tag, tag), "<%s> %s </%s>" % (tag, val, tag), xml, count=1)

def add_hdf5(xml):
    if "hdf5_output" in xml:
        return re.sub(r"<hdf5_output>[^<]*</hdf5_output>", "<hdf5_output> 1 </hdf5_output>", xml)
    return re.sub(r"(<verbose>[^<]*</verbose>)", r"\1\n        <hdf5_output> 1 </hdf5_output>", xml, count=1)

def to_shade(xml):
    return xml.replace('<method name="saCeSS">', '<method name="shade">')


# ---- 1. shade template variants for B2/B4/B5 ----
for b in ["B2", "B4", "B5"]:
    src = os.path.join(AM, "TEMPLATE_%s_SACESS.xml" % b)
    xml = open(src).read()
    open(os.path.join(AM, "TEMPLATE_%s_SHADE.xml" % b), "w").write(to_shade(xml))
    print("wrote TEMPLATE_%s_SHADE.xml" % b)

# ---- 2. B6 templates (base on B5 structure; override id/dim/vtr/bounds) ----
b5 = open(os.path.join(AM, "TEMPLATE_B5_SACESS.xml")).read()
b6 = set_field(b5, "id", "8")
b6 = set_field(b6, "dim", "37")
b6 = set_field(b6, "vtr", "1e-8")          # unreachable target -> full-time robustness run
b6 = re.sub(r"<ub>.*?</ub>", "<ub>\n%s\n        </ub>" % ub6, b6, flags=re.S)
b6 = re.sub(r"<lb>.*?</lb>", "<lb>\n%s\n        </lb>" % lb6, b6, flags=re.S)
open(os.path.join(AM, "TEMPLATE_B6_SACESS.xml"), "w").write(b6)
open(os.path.join(AM, "TEMPLATE_B6_SHADE.xml"), "w").write(to_shade(b6))
print("wrote TEMPLATE_B6_SACESS.xml and TEMPLATE_B6_SHADE.xml")

# ---- 3. campaign inputs: maxtime=3h, hdf5 on, one per (problem, method) ----
MAXTIME = "10800"   # 3 hours
problems = {
    "B2": ("TEMPLATE_B2_SACESS.xml", "TEMPLATE_B2_SHADE.xml"),
    "B4": ("TEMPLATE_B4_SACESS.xml", "TEMPLATE_B4_SHADE.xml"),
    "B5": ("TEMPLATE_B5_SACESS.xml", "TEMPLATE_B5_SHADE.xml"),
    "B6": ("TEMPLATE_B6_SACESS.xml", "TEMPLATE_B6_SHADE.xml"),
}
for prob, (sac, sha) in problems.items():
    for method, fn in [("sacess", sac), ("shade", sha)]:
        xml = open(os.path.join(AM, fn)).read()
        xml = set_field(xml, "maxtime", MAXTIME)
        xml = add_hdf5(xml)
        out = os.path.join(CAMP, "%s_%s.xml" % (prob, method))
        open(out, "w").write(xml)
        print("wrote campaign/%s_%s.xml" % (prob, method))

print("DONE")
