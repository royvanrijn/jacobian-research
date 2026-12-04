"""One floating-point pass over the remaining stage-74 amplitude and raw bins.

This is a diagnostic of the scalar comparison at the pinned state.
It does not certify the signs of its margins.
"""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
from unittest.mock import patch
import numpy as np
from scipy.special import erf
from scipy.optimize import minimize
from flint import ctx
import check_three_cell_stage74_wide_angular as stage74
import check_three_cell_stage74_wide_angular_extension as current

ctx.prec = 100
stage, rawrows = stage74.read_receipt()
with patch.object(stage74.prior.c, "F1", stage74.FIRST):
    data = stage74.prepare(stage)
_, _, rho, delta, rawcost, pg, center, pf, cf, U, C, floor, a2, a3, a4, row, ww = data
def f(x):
    return float(x.mid())
rho, delta, rawcost, center, cf, U, C, floor, a2, a3, a4, ww = map(f,(
    rho, delta, rawcost, center, cf, U, C, floor, a2, a3, a4, ww))
def poly(p, x):
    return np.polynomial.polynomial.polyval(x,[f(c) for c in p.coeffs()])
alpha = rho/(2*np.pi)
eps = .07
K = 2.1
rminus = .786
rho2 = rho*rho
d = 1-rho2
d_minus = 1-rminus*rminus
zeta = 1+rho*K/4
sw = 2*(a2-floor)/(a3+np.sqrt(a3*a3+4*a4*(a2-floor)))
coords = np.linspace(.5,2.2,81)
anodes = (coords[:-1]+coords[1:])/2
cdfs = erf(np.sqrt(zeta)*coords)-2*np.sqrt(zeta)*coords*np.exp(-zeta*coords**2)/np.sqrt(np.pi)
amass = np.diff(cdfs)
cos_min = np.cos(np.pi*(1/3+eps))
cap_d = np.sqrt(2/3)
plain_c = np.sin(np.pi*(1/3-eps))**2*(1-np.cos(2*np.pi*eps))/(12*np.pi**2*eps**2)
vertex_c = .0975
rawlimit = min(float(Q(stage["mu_raw_profile_upper"])), 2/3)
print("state constants", {"rho":rho,"delta":delta,"rawcost":rawcost,"U":U,"C":C,"floor":floor,"a2":a2,"a3":a3,"a4":a4,"ww":ww,"theta_cap_absolute":rawlimit,"max_price":floor-rawcost,"switch":sw}, flush=True)

class Quadrature:
    def __init__(self,y,step=0):
        self.y = y
        self.row = poly(row,y)
        exp = np.exp(-rho2*y*y)
        W = y*self.row*exp/4
        self.shape = alpha*8/np.sqrt(np.pi)/self.row
        self.weight = W*2*y*np.exp(-d*y*y)*step
        self.H = (poly(pg,y)*exp-center)/W
        self.dmodal = (poly(pf,y)*exp-cf)/(W*delta)
        self.dbal = 1/(W*delta)

    def vals(self, prices, amplitude, cap):
        lam,bet,price = prices
        H = self.H+lam*self.dmodal+bet*self.dbal
        h = np.abs(H)
        tau = self.shape
        budget = rawcost+price
        f0 = floor-budget
        c = a2-budget
        u = a3*amplitude
        v = a4*amplitude**2
        k = sw/amplitude
        t_cap = min(k, cap)
        coef_j = delta+tau*f0
        coef_f = delta+tau*c

        # The quartic derivative is concave on the positive half-line.
        # Bisect its first zero up to the derivative's maximizer.
        disc = np.maximum(0,(6*tau*u)**2+96*tau*v*coef_f)
        turning = np.maximum(0,4*coef_f/(6*tau*u+np.sqrt(disc)))
        left = np.zeros_like(h)
        right = np.minimum(t_cap,turning)
        target = 2*delta*h

        for _ in range(25):
            mid = (left+right)/2
            g = mid*(2*coef_f+mid*(-3*tau*u-mid*4*tau*v))
            left = np.where(g<target,mid,left)
            right = np.where(g>=target,mid,right)
        x = (left+right)/2

        def value(t):
            return delta*(t-h)**2 + (np.maximum(f0,c-u*t-v*t*t)*tau)*t*t

        ans = value(x)
        val_bdy = value(t_cap)
        x = np.where(val_bdy<ans,t_cap,x)
        ans = np.minimum(ans,val_bdy)
        if cap > k:
            t_tail = np.where(coef_j>0,np.clip(delta*h/np.maximum(coef_j,1e-100),k,cap),cap)
            val_tail = value(t_tail)
            x = np.where(val_tail<ans,t_tail,x)
            ans = np.minimum(ans,val_tail)
        return ans, np.copysign(x,H), H

steps = 768
uniform = Quadrature((np.arange(steps)+.5)*6/steps,6/steps)
angular = Quadrature(anodes)

def scalar(prices,lo,hi,rl,rh,detail=False,quad=uniform):
    lam,bet,price = prices
    vals, x, H = quad.vals(prices,hi,cap_d/lo)
    a = min((price*t-C*hi**2*t*t,t) for t in (rl,rh))
    target = U+(lam*lam+ww*bet*bet)/delta
    val = float(np.sum(quad.weight*vals))+alpha*a[0]-target
    if detail:
        return val,x,H,a[1]
    diff = 2*delta*(H-x)*quad.weight
    grad = np.array([diff@quad.dmodal-2*lam/delta,
                     diff@quad.dbal-2*ww*bet/delta,
                    -(quad.weight*quad.shape)@(x*x)+alpha*a[1]])
    return -val,-grad

def common_good(bad, links):
    active = np.ones(len(bad),bool)
    degrees = links.sum(axis=1)
    fixed = np.zeros_like(bad)
    constant = 0.
    updated = True
    while updated:
        updated = False
        for i in np.flatnonzero(active):
            if bad[i] >= fixed[i]+degrees[i]:
                active[i] = False
                constant += fixed[i]
                degrees[active] -= links[i,active]
                fixed[active] += links[i,active]
                updated=True
            elif bad[i] <= fixed[i]:
                active[i] = False
                constant += bad[i]
                degrees[active] -= links[i,active]
                updated=True
    return (constant + fixed[active].sum()+degrees[active].sum()/2
             + np.minimum(0,bad[active]-fixed[active]-degrees[active]).sum())

def angular_penalty(prices,lo,hi):
    _,h,H = angular.vals(prices,hi,cap_d/lo)
    tau = angular.shape
    f0 = floor-rawcost-prices[2]
    hz = hi*np.abs(h)
    b = delta+tau*(f0-2*a3*hz-a4*(2*sw*hz+3*hz**2))
    valid = (hz<sw)&(np.abs(h)<cap_d/lo)&(b>0)
    residual = b*angular.row*np.sqrt(np.pi)*np.exp((zeta-1)*anodes**2)/(8*zeta**1.5)
    distance_sq=np.maximum(0,eps*np.sqrt(1.5)/hi-np.abs(h))**2
    result = np.zeros(3)
    for retain in (valid, valid&(distance_sq>0)):
        i = np.flatnonzero(retain)
        if not len(i):
            continue
        y = anodes[i]
        m = amass[i]
        total = m.sum()
        residuals = residual[i]
        local_dsq = distance_sq[i]
        inv = 2*total/residuals
        invpair = inv[:,None]+inv[None,:]
        bad = local_dsq/inv
        bpair = np.minimum(bad[:,None],bad[None,:])
        simplebad = residuals*local_dsq*m
        gap = np.abs(np.subtract.outer(h[i],h[i]))
        g2 = gap**2
        coeff = np.pi*rminus/(2*zeta**3)*(d/d_minus)**2
        radial = np.exp(K*rminus*d/(4*d_minus)*np.subtract.outer(y,y)**2)
        aleft = 2*rminus*d/d_minus*np.outer(y,y)
        shift = np.minimum(np.pi*hi*cap_d*gap,2*np.pi*eps)
        for j,c1 in enumerate((plain_c,vertex_c,vertex_c)):
            kern = coeff*c1*radial
            good = g2/(invpair+1/kern)
            if j==2:
                for scale in (.5,.667,.75,.875,1,1.25,1.5):
                    t = scale*gap
                    Kt = (1-cos_min*cos_min)/cos_min*np.cos(np.pi*(1/3+eps)-np.minimum(shift*scale,2*np.pi*eps))
                    gain = np.maximum(0,K-Kt)*aleft/4
                    small = g2/(invpair+np.exp(-gain)/kern)
                    large = np.where(t*(1+kern*invpair)>gap,kern*t*t+(gap-t)**2/invpair,
                                     g2/(invpair+1/kern))
                    good = np.maximum(good,np.minimum(small,large))
            both=m[:,None]*m[None,:]
            links=2*both*good
            paired=np.sum(both*np.minimum(good,bpair))
            result[j]=max(result[j],paired,common_good(simplebad,links))
    return result, np.count_nonzero(valid)

def solve(lo,hi,rl,rh,warm):
    opt=minimize(scalar,warm,args=(lo,hi,rl,rh),jac=True,
                 bounds=((-0.4,1.8),(-0.9,.35),(-12,min(.688,floor-rawcost-.0002))),
                 method="L-BFGS-B",options={"maxiter":45,"ftol":2e-10,"gtol":1e-6})
    prices=opt.x if -opt.fun >= scalar(warm,lo,hi,rl,rh,detail=True)[0] else warm
    base,_,_,endpoint=scalar(prices,lo,hi,rl,rh,detail=True)
    b,n=angular_penalty(prices,lo,hi)
    return dict(raw=[rl,rh], endpoint=endpoint, prices=prices.tolist(), base=base, bonus=b.tolist(),
                margin=(base+b).tolist(), good=n, status=bool(opt.success))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(".scratch/pis-stage74-frontier"))
    args = parser.parse_args()
    scratch = args.output_dir
    scratch.mkdir(parents=True, exist_ok=True)
    edges = [.084,.085,.087,.09,.095,.1,.11,.125,.145,.17,.2,.225,.245,float(Q(stage['amplitude_bound']))]
    rrows = []
    for r, p in zip(rawrows,current.PRICES):
        if r[0] == Q(47,50):
            for s in (
                "47/50 97/100 1433/10000 -213/5000 83/1000",
                "97/100 1 71/625 -33/1000 643/2000",
                "1 103/100 549/5000 -159/5000 44/125",
                "103/100 423/400 219/2500 -123/5000 5189/10000",
            ):
                rrows.append([float(Q(v)) for v in s.split()])
        else:
            rrows.append([float(v) for v in (*r[:2],*p)])
    rows=[]
    for lo,hi in zip(edges, edges[1:]):
        restricted = min(1.775,rawlimit/lo**2)
        bins=[(rl,min(rh,restricted),[lam,bet,price]) for rl,rh,lam,bet,price in rrows if rl<restricted]
        out=[]
        prev={(r["raw"][0],r["raw"][1]):r["prices"] for r in rows[-1]["raw_rows"]} if rows else {}
        for rl,rh,warm in bins:
            out.append(solve(lo,hi,rl,rh,prev.get((rl,rh),warm)))
        result = {"amplitude":[lo,hi], "raw_rows":out}
        rows.append(result)
        worst = sorted(out,key=lambda item:item["margin"][-1])[0]
        print("A",lo,hi,"raw",len(out),"min",worst,"flags",sum(item["margin"][-1]>0 for item in out), flush=True)
        (scratch/"stage74-full-bounded-sweep.json").write_text(json.dumps(rows,indent=2)+"\n")

    worst_region = min(rows,key=lambda a:min(r["margin"][-1] for r in a["raw_rows"]))
    worst = min(worst_region["raw_rows"],key=lambda r:r["margin"][-1])
    print("global worst",worst_region["amplitude"],worst,flush=True)
    dense_steps = 4096
    dense = Quadrature((np.arange(dense_steps)+.5)*6/dense_steps,6/dense_steps)
    for ident,region in [("entire",worst_region),("first_stall",next((a for a in rows if min(r["margin"][-1] for r in a["raw_rows"])<=0),rows[0]))]:
        lo,hi=region["amplitude"]
        r=min(region["raw_rows"],key=lambda r:r["margin"][-1])
        mid=(lo+hi)*.5
        rawmid=np.mean(r["raw"])
        amp_profile=np.linspace(0.1,4,300)
        geom=Quadrature(amp_profile)
        _,opt,norm=geom.vals(r["prices"],mid,cap_d/mid)
        pp=(1/3+mid*opt[:,None]*np.array([2,-1,-1])[None,:]/np.sqrt(6))
        # A numerical minimizer of scalar support is diagnostic. Its moments
        # need not realize the raw bin or the balance, nor a partition deficit.
        recalc=scalar(r["prices"],lo,hi,*r["raw"],detail=True,quad=dense)[0]
        _,xs,_=dense.vals(r["prices"],mid,cap_d/mid)
        nu=2*d*dense.y*np.exp(-d*dense.y**2)*6/dense_steps
        mu1=4/np.sqrt(np.pi)*dense.y**2*np.exp(-dense.y**2)*6/dense_steps
        print(ident,"dense scalar",recalc,"diagnostic balance normalized",nu@xs,
              "diagnostic raw normalized",mu1@(xs*xs),"clipped",np.count_nonzero((pp<0)|(pp>1)),flush=True)
        witness={"row":r,"A":[lo,hi],"mid_A":mid,"raw_mid":rawmid,"y":amp_profile.tolist(),
                 "widths":pp.tolist(),"scalar_minimum":opt.tolist(),"center":norm.tolist()}
        (scratch/f"stage74-{ident}-profile.json").write_text(json.dumps(witness))

if __name__ == "__main__":
    main()
