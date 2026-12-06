#!/usr/bin/env python3
"""Frozen PC852 first gate. Floating best-response only proposes; all verdicts exact."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import argparse, hashlib, json, time
import numpy as np

ROOT=Path(__file__).resolve().parent
freeze=ROOT/"A44-SOURCE-FREEZE.json"
cfg=json.loads(freeze.read_text())
assert hashlib.sha256(freeze.read_bytes()).hexdigest()=="12bcb129111d7c80ef2fbe44ab665d3ac84504aedcd5dc17d6e8f7f0f7d996c4"
assert hashlib.sha256((ROOT/"A44-Hrga.txt").read_bytes()).hexdigest()==cfg["source_sha256"]
ETA=F(cfg["eta"])
raw=cfg["raw_f"]; C=raw["joint"]; A=raw["alice"]; B=raw["bob"]

def require(test,message):
    if not test: raise AssertionError(message)

def local_raw(a,b,aa=A,bb=B,cc=C,const=0):
    return const+sum(x*y for x,y in zip(a,aa))+sum(x*y for x,y in zip(b,bb))+sum(cc[i][j]*a[i]*b[j] for i in range(len(a)) for j in range(len(b)))

def bound_controls():
    # f>=0, equivalently -f<=0. Independent row-conditioned minimization.
    bits=list(product((0,1),repeat=5))
    values=[local_raw(a,b) for a in bits for b in bits]
    low=min(values)
    alternate=min(sum(A[i]*a[i] for i in range(5))+
                  sum(min(0,B[j]+sum(C[i][j]*a[i] for i in range(5))) for j in range(5)) for a in bits)
    require(low==alternate==0,"local exact bound or convention mismatch")
    # Mapping a three-outcome deterministic table to selected bit (+ only).
    aa=("+","-","none","+","-"); bb=("none","+","-","none","+")
    full_local=local_raw(tuple(v=="+" for v in aa),tuple(v=="+" for v in bb))
    require(full_local>=0,"three-outcome local binning control fails")
    # Independently derive all no-click-0 normalization from raw coefficients.
    loss_weights=[F(B[j])+sum(F(C[i][j],2) for i in range(5)) for j in range(5)]
    require(loss_weights==[F(1,2)]*4+[F(0)],"loss assignment mismatch")
    return {"local_bit_assignments":len(values),"minimum_raw_f":low,
            "independent_min":alternate,"min_count":values.count(low),
            "three_outcome_local_raw_f":full_local,
            "no_click_increment_weights":[str(x) for x in loss_weights]}

def i3322_control():
    # Original Brunner Eq(2) I <= 0. Complement Bob's original selected bits
    # so physical no-click becomes 0 in the new selected indicators.
    G=cfg["I3322_control_C_original"]
    a0=[-2,-1,0]; b0=[-1,0,0]
    at=[a0[i]+sum(G[i]) for i in range(3)]; bt=[-x for x in b0]
    gt=[[-x for x in row] for row in G]; c0=sum(b0)
    require((at,bt,c0)==([1,0,0],[1,0,0],-1),"I3322 relabeling mismatch")
    bits=list(product((0,1),repeat=3))
    require(max(local_raw(a,b,at,bt,gt,c0) for a in bits for b in bits)==0,"I3322 local upper bound")
    # Vector (u*sqrt(3),v,0); all dot products exactly rational.
    vs=[(F(1,2),F(1,2)),(F(1,2),F(-1,2)),(F(0),F(1))]
    gram=[[3*u*x+v*y for x,y in vs] for u,v in vs]
    require(all(gram[i][i]==1 for i in range(3)),"I3322 exact norm")
    def score(e):
        return F(c0)+sum(F(x,2) for x in at)+e*sum(F(y,2) for y in bt)+sum(F(gt[i][j])*e*(1-gram[i][j])/4 for i in range(3) for j in range(3))
    checks={str(e):str(score(e)) for e in (F(3,5),F(2,3),F(7,10))}
    for e in (F(3,5),F(2,3),F(7,10)):
        require(score(e)==-F(1,2)+3*e/4,"I3322 score mismatch")
    require(score(F(3,5))<0 and score(F(2,3))==0 and score(F(7,10))>0,"I3322 threshold control")
    return {"local_bound":0,"gram":[[str(x) for x in row] for row in gram],"scores":checks}

def opt(dim):
    # Maximizing S=sum raw C_ij x_i·y_j maximizes I=-f.
    weights=np.asarray(C,dtype=np.float64)
    xs=[];ys=[]
    for seed in range(256):
        rng=np.random.default_rng(seed)
        x,y=rng.normal(size=(5,dim)),rng.normal(size=(5,dim))
        x/=np.linalg.norm(x,axis=-1,keepdims=True)
        y/=np.linalg.norm(y,axis=-1,keepdims=True)
        xs.append(x);ys.append(y)
    x=np.asarray(xs);y=np.asarray(ys)
    def normalized(proposed,old):
        n=np.linalg.norm(proposed,axis=-1,keepdims=True)
        return np.where(n>0,proposed/np.where(n>0,n,1),old)
    for _ in range(1000):
        x=normalized(weights@y,x)
        y=normalized(weights.T@x,y)
    s=np.einsum("ij,sik,sjk->s",weights,x,y)
    i=int(np.argmax(s)); v=float(s[i])
    require(np.isfinite(s).all() and np.max(np.abs(np.linalg.norm(x,axis=-1)-1))<1e-12
            and np.max(np.abs(np.linalg.norm(y,axis=-1)-1))<1e-12,"nonfinite or nonunit float proposal")
    return {"dimension":dim,"best_seed":i,"S":v,"all_S":s.tolist(),
            "x":x[i].tolist(),"y":y[i].tolist(),
            "float_I":-1+float(ETA)*(v/4-1)}

def rational_sphere(vec,D):
    x,y,z=vec; s=1 if z>=0 else -1
    u=F(round(D*x/(1+s*z)),D); v=F(round(D*y/(1+s*z)),D)
    den=1+u*u+v*v
    return ((2*u/den,2*v/den,s*(1-u*u-v*v)/den),{"chart":s,"u":str(u),"v":str(v)})

def dot(x,y):return sum(a*b for a,b in zip(x,y))
def check_vectors(vs):
    require(len(vs)==5 and all(len(x)==3 and dot(x,x)==1 for x in vs),"non-unit rational direction")

def exact_certificate(x,y):
    check_vectors(x);check_vectors(y)
    I=F(0);joint=[]; ma=[];mb=[]
    for i in range(5):
        for j in range(5):
            t=dot(x[i],y[j])
            # All nine observed outcomes. 'none' A vanishes for perfect A.
            table={(a,b):ETA*(1-a*b*t)/4 for a in (-1,1) for b in (-1,1)}
            table.update({(a,0):(1-ETA)/2 for a in (-1,1)})
            table.update({(0,b):F(0) for b in (-1,0,1)})
            require(len(table)==9 and all(v>=0 for v in table.values()) and sum(table.values())==1,"full loss table invalid")
            pa=sum(v for (a,b),v in table.items() if a==1)
            pb=sum(v for (a,b),v in table.items() if b==1)
            require(pa==F(1,2) and pb==ETA/2,"loss table marginals")
            joint.append(table[(1,1)])
    # Direct score from full table's selected event; independent affine form.
    I=-sum(F(a,2) for a in A)-ETA*sum(F(b,2) for b in B)-sum(F(C[i][j])*joint[5*i+j] for i in range(5) for j in range(5))
    S=sum(F(C[i][j])*dot(x[i],y[j]) for i in range(5) for j in range(5))
    slope=S/4-1
    require(I==-1+ETA*slope,"direct/full-table and affine scores disagree")
    threshold=1/slope if slope>0 else None
    return {"S":str(S),"affine_intercept":"-1","slope":str(slope),"I_at_eta":str(I),
            "I_decimal":float(I),"threshold":str(threshold) if threshold is not None else None,
            "threshold_decimal":float(threshold) if threshold is not None else None,
            "strict":I>0 and slope>0 and threshold<ETA,
            "full_tables_checked":25}

def main():
    arg=argparse.ArgumentParser();arg.add_argument("--out",type=Path,required=True);a=arg.parse_args()
    t=time.monotonic()
    out={"eta":str(ETA),"source_freeze_sha256":hashlib.sha256(freeze.read_bytes()).hexdigest(),
         "controls":{}}
    out["controls"]["local"]=bound_controls()
    out["controls"]["I3322"]=i3322_control()
    # Near-boundary adverse nonunit input must be rejected by same checker.
    bad=[(F(1),F(0),F(0))]*4+[(F(1001,1000),F(0),F(0))]
    try:check_vectors(bad)
    except AssertionError as exc:require("non-unit" in str(exc),"wrong adverse rejection")
    else:raise AssertionError("nonunit mutation accepted")
    out["controls"]["nonunit_rejected"]=True
    # Coplanar search is a negative numerical control, not a proof of bound.
    coplanar=opt(2);out["controls"]["coplanar"]=coplanar
    require(coplanar["float_I"]<=0,"coplanar control unexpectedly violates")
    result=opt(3);out["proposal"]=result
    out["rationalization_trials"]=[]
    for D in (1000,10000,100000):
        x=[rational_sphere(v,D) for v in result["x"]]
        y=[rational_sphere(v,D) for v in result["y"]]
        xvec=[v[0] for v in x]; yvec=[v[0] for v in y]
        cert=exact_certificate(xvec,yvec)
        out["rationalization_trials"].append({"D":D,**cert})
        if cert["strict"]:
            out["witness"]={"D":D,"x_charts":[v[1] for v in x],"y_charts":[v[1] for v in y],
                            "x":[[str(z) for z in v] for v in xvec],"y":[[str(z) for z in v] for v in yvec],
                            **cert}
            break
    out["gate_pass"]=bool(out.get("witness"));out["elapsed_seconds"]=time.monotonic()-t
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"gate_pass":out["gate_pass"],"local_min":out["controls"]["local"]["minimum_raw_f"],
                      "I3322":out["controls"]["I3322"]["scores"],"coplanar_I":coplanar["float_I"],
                      "best_seed":result["best_seed"],"float_I":result["float_I"],
                      "exact_I":out.get("witness",{}).get("I_decimal"),
                      "threshold":out.get("witness",{}).get("threshold_decimal"),
                      "elapsed_seconds":out["elapsed_seconds"]},indent=2))
    return 0 if out["gate_pass"] else 2
if __name__=="__main__": raise SystemExit(main())
