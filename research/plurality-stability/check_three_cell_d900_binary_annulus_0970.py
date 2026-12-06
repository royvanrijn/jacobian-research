"""Directed replay of the annular price with simultaneous signed kernel residuals."""
import argparse
from bisect import bisect_right
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import arb, arb_mat, arb_poly, ctx
import numpy as np

from check_three_cell_d900_binary_annulus import (
    laguerre_polynomial, moments, score_curvature, score_function,
)
from check_three_cell_d900_binary_annulus_0950 import (
    INPUT as PRIOR_PRICE, LEFT_PRICE, LOWER_PRICE, SCALE, chord as prior_chord,
    compiled_panel, verify as verify_prior, verify_left_price, left_endpoint,
)
from check_three_cell_d900_binary_cap import D900, check_rows, polynomials, simplex
from check_three_cell_radial_angular_prices import enclose

INPUT = Path(__file__).with_name("three_cell_d900_binary_annulus_0970.json.xz")
FEATURE_SCALE = 2**22


def rounded(value):
    """Return a dyadic within one unit of every value in the input ball."""
    k = round(float(value.mid())*FEATURE_SCALE)
    assert abs(value*FEATURE_SCALE-k)<1, (value,k)
    return k


def function_specs(maximum,mode):
    result=[(0,0,Q(1,2)),(0,mode+1,Q(3,2))]
    for m in range(1,maximum+1):
        result.extend(((m,min(m,mode),Q(1)),(m,mode+1+min(m,mode),Q(2)),(m,mode+1+min(m,mode),Q(1))))
    return tuple(result)


def widths(mode, maximum, mesh, inside):
    """Return the common width-triangle cost data and bounded dyadic features."""
    sine = [None]+[
        tuple(enclose(Q(m*j,mesh)).sin_pi()/(m*arb.pi())
              for j in range(mesh+1)) for m in range(1,max(mode-1,maximum)+1)
    ]
    outputs,features = [],[]
    for j in range(mesh+1):
        e = enclose(Q(mesh-j if inside else j,mesh))
        w = enclose(Q(mesh-j,mesh))
        for k in range(mesh-j+1):
            l = mesh-j-k
            v = enclose(Q(k-l,mesh))
            h,g = [v*v/2],[3*e*e/2]
            cols = [v,enclose(Q(j,mesh)-inside)]
            for m in range(1,len(sine)):
                a,b,c = sine[m][k],(-1)**m*sine[m][l],sine[m][j]
                diff,total = a-b,a+b
                if m<mode:
                    h.append(diff*diff)
                    g.append(2*c*c+total*total)
                if m<=maximum:
                    cols.extend((diff,c,-total))
            outputs.append((0,0,w,e,tuple(h),tuple(g)))
            features.append(tuple(map(rounded,cols)))
    assert all(abs(v)<=FEATURE_SCALE for row in features for v in row)
    return tuple(outputs),np.asarray(features,dtype=np.int64)


def width_curvature_error(h,g,mesh):
    """Lower curvature suffices for upper dependent rounding."""
    hdiff = tuple(w-h[-1] for w in h[:-1])
    gdiff = tuple(w-g[-1] for w in g[:-1])
    def pos(x):
        return max(arb(0),x.upper())
    bound = 2*pos(-hdiff[0])+3*pos(-gdiff[0])
    for a,b in zip(hdiff[1:],gdiff[1:],strict=True):
        bound += 4*pos(a)+8*pos(-a)+8*pos(b)+12*pos(-b)
    return (bound/(3*mesh**2)).upper()


def gamma_tail(t,shape,count):
    if t is None:
        return (arb(0),)*count
    out = [t.gamma_upper(shape)]
    term = arb(0) if t.is_zero() else t**shape*(-t).exp()
    for j in range(count-1):
        out.append((shape+j)*out[-1]+term)
        term *= t
    return tuple(out)


def residual_data(rate, degree, specs, intervals, weights, templates):
    """Exact finite Laguerre actions and tangent constants."""
    fixed,norms,scores,means = arb(0),[],[],[]
    masses=tuple(((-a).exp() if a is not None else arb(0))-
                 ((-b).exp() if b is not None else arb(0))
                 for a,b in zip(intervals[:-1],intervals[1:],strict=True))
    for m in range(max(s[0] for s in specs)+1):
        basis = polynomials(rate,degree,m)
        tails = [gamma_tail(t,1+arb(m)/2,degree+1) for t in intervals]
        for j,(k,row,multiplier) in enumerate(specs):
            if k!=m:
                continue
            probe = templates[j]
            if m==0:
                mean = sum(b*w for b,w in zip(probe,masses,strict=True))
                probe = tuple(b-mean for b in probe)
                templates[j]=probe
            means.append(2*enclose(multiplier)*sum(a*b*w for a,b,w in zip(weights[row],probe,masses,strict=True)) if m==0 else arb(0))
            norm2 = sum(b*b*w for b,w in zip(probe,masses,strict=True))
            norm = norm2.sqrt().upper()
            norms.append(norm)
            projected=[]
            for l in range(degree+1):
                projected.append([sum(b*(a[l]-c[l]) for b,a,c in
                                      zip(probe,tails[:-1],tails[1:],strict=True))])
            coef = basis*arb_mat(projected)
            coeffs = basis.transpose()*coef
            const = sum(a*b*b*w for a,b,w in zip(weights[row],probe,masses,strict=True))
            const -= sum(coef[i,0]*coef[i,0] for i in range(degree))
            fixed += enclose(multiplier)*const
            p = [arb(0)]*(2*degree+m+1)
            for i in range(degree+1):
                p[2*i+m]=coeffs[i,0]
            scores.append(arb_poly(p)*(2*enclose(multiplier)))
    assert len(scores)==len(norms)==len(specs)
    return fixed,scores,norms,means


def endpoint_values(specs,base,coef,local,basis,divisions):
    """Maximize the stored directed lattice pressure at one radial endpoint."""
    g,h = base
    co = list(coef)
    co[0]+=h
    co[1]+=g
    integers=tuple(map(rounded,co))
    size=sum(abs(x) for x in integers)
    assert size*FEATURE_SCALE+max(abs(v) for v in local)<2**62
    scores=basis@np.asarray(integers,dtype=np.int64)+local
    maximum=int(np.max(scores))
    error=enclose(Q(size+len(co)*(FEATURE_SCALE+1),FEATURE_SCALE**2))
    ans=enclose(Q(maximum,FEATURE_SCALE**2))+error
    # The univariate angular probes have second derivatives bounded by m*pi.
    # A two-label angular feature has the same operator-norm bound, since
    # its two coordinates occur as separate summands.
    hessian = sum(abs(a)*m*arb.pi() for a,(m,_,_) in zip(co[2:],specs[2:],strict=True))
    return ans+(hessian/(3*divisions**2)).upper()


def verify(record):
    rate=Q(record["rate"])
    shell=Q(record["shell"])
    n,mode,maximum=record["degree"],record["mode"],record["maximum"]
    mesh=record["width_mesh"]
    assert Q(".892")<=rate<Q(1) and Q(0)<shell<Q(2,3) and 1<=maximum<=16 and 2<=mode<=16 and mesh>=80
    cap=36
    ctx.prec=max(1250,20*n)
    a,b=tuple(-enclose(x).log() for x in (Q(1,3)+shell,shell))
    def tpoint(x):
        return a if x=="a" else b if x=="b" else enclose(Q(x))
    assert "a" in record["cuts"] and "b" in record["cuts"]
    cuts=tuple(map(tpoint,record["cuts"]))
    assert cuts[0].is_zero() and cuts[-1]>cap and all(u<v for u,v in zip(cuts[:-1],cuts[1:],strict=True))
    rows=tuple(tuple(enclose(Q(x))for x in row)for row in record["rows"])
    assert len(rows)==2*(mode+1) and all(len(row)==len(cuts)-1 for row in rows)
    assert all(x>0 for row in rows for x in row)
    # Every explicitly tested high harmonic uses the same row as the
    # tail group, but needs its own finite Gram test for the signed debit.
    modes=tuple((m,)for m in range(mode))+(tuple(range(mode,max(mode,maximum)+1)),)
    tail=check_rows(rate,n,list(cuts[:-1])+[None],rows,modes*2)
    raw_keys=tuple(record["template_cuts"])
    raw_points=tuple(map(tpoint,raw_keys))
    assert raw_points[0].is_zero() and raw_points[-1]==cap
    assert all(u<v for u,v in zip(raw_points[:-1],raw_points[1:],strict=True))
    specs=function_specs(maximum,mode)
    samples=tuple(tuple(enclose(Q(v,2**24)) for v in row) for row in record["tests"])
    assert len(samples)==len(specs) and all(len(row)==len(raw_points)-1 for row in samples)
    included=tuple(x for x,t in zip(record["cuts"],cuts,strict=True) if t<cap)
    keys=sorted(set(included)|set(raw_keys),key=lambda x:float(tpoint(x).mid()))
    endpoints=tuple(map(tpoint,keys))
    assert all(u<v for u,v in zip(endpoints[:-1],endpoints[1:],strict=True))
    tail_cuts=tuple(x for x in cuts[:-1] if x>cap)
    intervals=endpoints+tail_cuts
    anchors=tuple((u+v)/2 for u,v in zip(intervals[:-1],intervals[1:],strict=True))+(intervals[-1]+1,)
    indices=tuple(bisect_right(cuts,t)-1 for t in anchors)
    zindices=tuple(bisect_right(raw_points,t)-1 for t in anchors[:len(endpoints)-1])
    ws=[tuple(row[j] for j in indices) for row in rows]
    tests=[tuple(row[j] for j in zindices)+(arb(0),)*(len(tail_cuts)+1) for row in samples]
    fixed,score,norms,means=residual_data(rate,n,specs,intervals+(None,),ws,tests)
    print("Signed template fixed offset",fixed.upper().str(12),"mean prices",tuple(float(v.mid()) for v in means[:2]),flush=True)

    d=enclose(1-rate**2)
    k=enclose(rate**2/(1-rate**2))
    lam,xi,mu,eta=map(lambda x:enclose(Q(x)),record["prices"])
    assert lam>=0 and xi>=0
    M=moments(a,b,160)
    ref=arb(1)/9+sum(enclose(rate**(2*i))*m*m for i,m in enumerate(M,1))+enclose(Q(2,9)*rate**322)
    yref=sum(enclose(c)*m for c,m in zip(D900,M))
    budget=lam*(yref-enclose(Q(record["y_min"])))-xi*enclose(Q(record["v_min"]))
    poisson_degree=int(cap*rate**2/(1-rate**2))+220
    U=score_function(a,b,d,k,arb(0),degree=poisson_degree)
    U=score_function(a,b,d,k,U(a),degree=poisson_degree)
    second=score_curvature(a,b,d,k,degree=poisson_degree)
    probe=laguerre_polynomial(D900)
    pp=arb_poly([arb(0),arb(0),arb(1)])
    polynomials_u=[probe(pp),*score]
    dd=[p.derivative().derivative() for p in polynomials_u]
    charts=tuple(tuple(p(arb_poly([enclose(Q(j,16)),arb(1)])) for p in dd)
                 for j in range(97))
    step=record["radial_steps"]
    mesh_keys=sorted(set(keys)|{str(Q(j,step)**2) for j in range(6*step+1)},
                     key=lambda x:float(tpoint(x).mid()))
    ms=tuple(map(tpoint,mesh_keys))
    assert all(u<v for u,v in zip(ms[:-1],ms[1:],strict=True))
    us=tuple(t.sqrt() for t in ms)
    vals=[]
    sp=arb.pi().sqrt()/2
    for z,u in zip(ms,us,strict=True):
        dens=(-z).exp()
        outer=-u*dens+sp*u.erf()
        v=probe(z)
        vals.append((dens,outer,(3*U(z)-lam*v+mu,xi*v+eta),tuple(p(u) for p in score)))
    grids=tuple(widths(mode,maximum,mesh,inside)for inside in (0,1))
    seen={}
    integral=arb(0)
    errors=[arb(0)]*2
    for j,(left,right) in enumerate(zip(us[:-1],us[1:],strict=True)):
        t=(ms[j]+ms[j+1])/2
        panel=bisect_right(endpoints,t)-1
        assert endpoints[panel]<=ms[j] or keys[panel]==mesh_keys[j]
        assert endpoints[panel+1]>=ms[j+1] or keys[panel+1]==mesh_keys[j+1]
        idx=indices[panel]
        inside=int(a<t<b)
        key=idx,inside
        if key not in seen:
            h,g=[row[idx]for row in rows[:mode+1]],[row[idx]for row in rows[mode+1:]]
            raw,feat=grids[inside]
            rr,_=compiled_panel(raw,h,g,tail,mesh)
            err=width_curvature_error(h,g,mesh)
            costs=np.asarray([value*(FEATURE_SCALE**2//SCALE)for _,_,value in rr],dtype=np.int64)
            seen[key]=costs,feat,err
        costs,feat,cerr=seen[key]
        corr=tuple(2*enclose(s)*ws[row][panel]*tests[i][panel]-means[i]
                   for i,(_,row,s) in enumerate(specs))
        dl,ol,bl,vl=vals[j]
        dr,orr,br,vr=vals[j+1]
        mass=dl-dr
        wr=(orr-ol-left*mass)/(right-left)
        wl=mass-wr
        assert wr>0 and wl>0
        place=min(96,int(16*float(((left+right)/2).mid())))
        chart=left.union(right)-enclose(Q(place,16))
        curvature=3*(4*ms[j+1]*second+4*k)
        curvature+=(lam+xi)*abs(charts[place][0](chart))
        curvature+=sum(abs(p(chart)) for p in charts[place][1:])
        rad_err=(curvature*(right-left)**2/8).upper()
        err=rad_err+cerr
        errors[0]+=mass*rad_err
        errors[1]+=mass*cerr
        for base,value,weight in ((bl,vl,wl),(br,vr,wr)):
            tcoeff=tuple(x-y for x,y in zip(value,corr,strict=True))
            integral+=weight*(endpoint_values(specs,base,tcoeff,costs,feat,mesh)+err)
    last=bisect_right(cuts,arb(cap))-1
    hf=max(x.upper()for row in rows[:mode+1] for x in row[last:])
    gf=max(x.upper()for row in rows[mode+1:] for x in row[last:])
    small=(-arb(cap)).exp()
    tail_bound=small*(3+abs(mu)+abs(eta)+3*(gf+tail)/2+(hf+tail)/2)
    tail_bound+=small.sqrt()*(lam+xi)*enclose(sum(q*q for q in D900)).sqrt()
    tail_bound+=sum(2*enclose(s)*(small*max(rows[row][last:])*abs(t[-1])+small.sqrt()*norm)
                    for (_,row,s),t,norm in zip(specs,tests,norms,strict=True))
    tail_bound+=small*sum(abs(x) for x in means)
    gain=(arb(1)/6+3*ref/2-simplex(rate)+budget+fixed+integral+tail_bound).upper()
    print("Signed",str(rate),"price",gain.str(15),"integral",integral.upper().str(14),
          "tail",tail_bound.upper().str(6),"errors",[float(x.upper())for x in errors],flush=True)
    assert gain < -enclose(Q(record["margin"]))
    return gain

def chord(entry,prior):
    """Join the endpoint prices for each fixed profile."""
    left,right=Q(prior["rate"]),Q(entry["rate"])
    assert left==Q(".950") and right==Q(".970")
    assert Q(prior["y_min"])==Q(entry["y_min"]) and Q(prior["v_min"])==Q(entry["v_min"])
    a,b,c=Q(".243"),Q(".244"),Q(".873")
    assert a*a<1-right*right and b*b<2*(1-right) and c*c<1-right*right/4
    bound=3/(2*Q("3.14")**2)*(1/(a*a)+right*(Q("22/7")-b)/a**3+right*Q("11/7")/(8*c**3))
    assert bound<34
    left_score=simplex(left)-enclose(Q(prior["margin"]))
    right_score=simplex(right)-enclose(Q(entry["margin"]))
    panels=32
    values=[]
    for j in range(panels+1):
        u=Q(j,panels)
        values.append((simplex(left+u*(right-left))-enclose(1-u)*left_score-enclose(u)*right_score).lower())
    reserve=min(values)-enclose(34*((right-left)/panels)**2/8)
    assert reserve>enclose(Q(".00038"))
    print("Triangle on [.950,.970], deficit lower",reserve.lower().str(12),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-left",action="store_true")
    args=parser.parse_args()
    with lzma.open(INPUT,"rt") as source:
        entry=json.load(source)
    prior=json.loads(PRIOR_PRICE.read_text())
    verify(entry)
    chord(entry,prior)
    if args.full_left:
        left_price=json.loads(LEFT_PRICE.read_text())
        verify_prior(prior)
        prior_chord(prior,left_price)
        verify_left_price(left_price)
        left_endpoint(LOWER_PRICE,True)



if __name__=="__main__":
    main()
