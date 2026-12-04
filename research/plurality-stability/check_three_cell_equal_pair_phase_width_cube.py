"""Directed Taylor-mixture comparison with equal-pair angular phase penalty."""
import argparse
import numpy as np
from flint import arb, ctx, fmpq as Q

ctx.prec = 100
PI = arb.pi()
SQ2 = arb(2).sqrt()
RAY = (PI/2).sqrt()

def coefficient_mixtures(m, pieces):
    # Positive term: use a uniform interpolation remainder for the cosine,
    # then upper-bound the exponential of its linear interpolant by a chord.
    # Negative term: use the lower chord of the concave cosine with Jensen.
    p, n = [arb(0) for _ in range(pieces+1)], []
    spread = 2*PI*(Q(1,3)-m)
    err = spread*spread/(8*pieces**2)
    positive = [(2*PI/3-spread*j/pieces).cos()+err for j in range(pieces+1)]
    negative = [(PI*(Q(1,2)-m)*j/pieces).cos() for j in range(pieces+1)]
    for j in range(pieces):
        t = Q(j,pieces)
        step = Q(1,pieces)
        right = step*((1-t)-2*step/3)
        left = step*((1-t)-step/3)
        weight = left+right
        p[j] += 2*arb(left)/3
        p[j+1] += 2*arb(right)/3
        mean = (left*negative[j]+right*negative[j+1])/weight
        n.append((weight,mean))
    # Mass w_j sum is one in each kernel, computed from rationals.
    p = [(w,e) for w,e in zip(p,positive)]
    p.append((Q(1,3),-arb(1)/2))
    return n,p


def verify(low, high, panels, tail, width, pieces):
    lo, hi = arb(low), arb(high)
    assert 0<lo and lo<hi and hi<1 and panels>0 and tail>0
    m = Q(width)
    assert Q(1,5) <= m <= Q(1,4)
    gamma=Q(1,50)
    epsilon=Q(1,2500)
    q0=Q(9,10**6)
    assert Q(89,100) < lo and hi < Q(91,100)
    assert 3*arb(2).sqrt()+740*q0*arb(3).sqrt() < Q(43,10)
    assert Q(89,100)/(4*q0) > (3+6*Q(91,100)*q0*q0
            +Q(43,10)**2/(Q(49,25)*epsilon)+2*740**2*q0*q0)
    mass_sine=(PI*m).sin()
    assert Q(9,160)*mass_sine/(1+mass_sine)>gamma
    num, pos = coefficient_mixtures(m,pieces)
    return verify_phase_mixtures(lo, hi, panels, tail, num, pos, gamma)


def verify_phase_mixtures(lo, hi, panels, tail, num, pos, gamma, measure_cap=2):
    nlow = [(w,c*lo) for w,c in num]
    plow = [(w,c*(lo if c<0 else hi)) for w,c in pos]
    a, ahi = nlow[0][1], num[0][1]*hi
    assert all(0<c and c<a for w,c in nlow[1:])
    assert all(c<0 or c>0 for w,c in pos)
    assert all((-a<c and c<a) for w,c in plow)
    A = 1+a*a
    tau = ahi
    Ashift = A-2*tau
    assert Ashift>0 and tau>hi*hi
    ee=arb(1).exp()
    assert 8*hi*hi/(ee*tau)+4*hi/ee+tau/ee+4*tau/(ee*ee)<6
    assert 2*(2+4*gamma/ee)**2<9
    all_upper = [(w,c*hi) for w,c in num]+plow
    coef = arb(measure_cap)
    L = arb(tail)
    delta = L/panels
    q = A/2 - 2*ahi*ahi/A
    qb = A/2-hi*hi
    assert q > 0 and qb > 0
    ktail = (9*coef**2*(2*PI/A).sqrt()*(-q*L*L).exp()/(2*q*L)).sqrt()
    btail = (coef*(-qb*L*L).exp()/(2*qb*L)).sqrt()

    nodes = [j*delta for j in range(panels+1)]
    weights = [arb(0) for _ in nodes]
    edges, mass = [], []
    x2 = [x*x for x in nodes]
    exp = [(-Ashift*s/2).exp() for s in x2]
    inv_sd = Ashift.sqrt()
    erfc = [(inv_sd*x/SQ2).erfc() for x in nodes]
    old_mass, old_second_moment = arb(0), arb(0)
    old_inv_sd=A.sqrt()
    old_exp=[(-A*s/2).exp() for s in x2]
    old_erfc=[(old_inv_sd*x/SQ2).erfc() for x in nodes]
    tail_m = nlow[0][0]*a*RAY*(-a*L/SQ2).erfc()
    tail_m -= sum(2*w*c*RAY*((c*c-a*a)*L*L/2).exp()
                  for w,c in plow if c>0)
    assert tail_m>1/coef, tail_m
    # q, qb and both tails use d_omega <= coef * exp(-A*x*x/2) dx.
    # Only nonpositive P exponents need an operator perturbation for r.
    p_deriv = sum(w*(-c) for w,c in pos if c<0)
    row_lists = [
        (w*c*RAY, (c*c-a*a)/2, -c/SQ2, True)
        for w,c in nlow
    ] + [
        (-w*c*RAY, (c*c-a*a)/2, -c/SQ2, c<0)
        for w,c in plow
    ]
    erfc_vals = [[(argument*x).erfc() for x in nodes]
                 for _,_,argument,_ in row_lists]
    exp_vals = [[(decay*x*x).exp() for x in nodes]
                 for _,decay,_,_ in row_lists]
    for i, (l,u) in enumerate(zip(nodes[:-1],nodes[1:])):
        m = arb(0)
        for s,(weight,_,argument,positive_row) in enumerate(row_lists):
            if positive_row:
                # A nonnegative term: interval lower endpoints for both factors.
                e_ix = i+1
                w_ix = i if argument<0 else i+1
                m += weight*exp_vals[s][e_ix]*erfc_vals[s][w_ix]
            else:
                # A negative term: interval upper endpoints for both factors.
                m += weight*exp_vals[s][i]*erfc_vals[s][i+1]
        z=hi*u
        d_moment=(1+z*z)*RAY*(z*z/2).exp()*(z/SQ2).erfc()-z
        m+=4*gamma*lo*d_moment*(-a*a*u*u/2).exp()
        assert m > 1/coef, (i,m)
        mu = RAY*(erfc[i]-erfc[i+1])/(inv_sd*m)
        t1 = (exp[i]-exp[i+1])/(Ashift*m)
        t2 = (mu+(l*exp[i]-u*exp[i+1])/m)/Ashift
        weights[i] += (u*u*mu-2*u*t1+t2)/delta**2
        weights[i+1] += (l*l*mu-2*l*t1+t2)/delta**2
        edges.append(((u+l)*t1-l*u*mu-t2)/delta**2)
        mass.append(mu)
        old_mu=RAY*(old_erfc[i]-old_erfc[i+1])/(old_inv_sd*m)
        old_second_moment+=(old_mu+(l*old_exp[i]-u*old_exp[i+1])/m)/A
        old_mass += old_mu
        assert m*(a*a*l*l/2).exp()>2*hi*RAY/3
    assert tail_m*(a*a*L*L/2).exp()>2*hi*RAY/3
    assert old_mass+coef*(-A*L*L/2).exp()/(A*L)<1
    variance_tail=coef*(-A*L*L/2).exp()*(L/A+1/(A*A*L))
    kt=ktail+(p_deriv+4*gamma)*(hi-lo)*(old_second_moment+variance_tail)
    print("truncation and rate errors", str(kt), flush=True)

    d = [v.sqrt() for v in weights]
    gd, gl = [arb(1)], []
    for i, e in enumerate(edges):
        gl.append(e/(d[i]*d[i+1]*gd[i]))
        gd.append((1-gl[-1]**2).sqrt())
    def transformed_balance(rate):
        b_hat = [s*((rate*rate-tau)*x*x/2).exp() for s,x in zip(d,nodes)]
        b_box = [gd[i]*b_hat[i] + (gl[i]*b_hat[i+1] if i<panels else 0)
                 for i in range(panels+1)]
        b = np.array([float(w) for w in b_box])
        b_round = sum((v-arb(float(w))).abs_upper()**2 for v,w in zip(b_box,b)).sqrt()
        return b,b_round

    b_lo,b_round_lo=transformed_balance(lo)
    b_hi,b_round_hi=transformed_balance(hi)
    b=(b_lo+b_hi)/2
    b_round=b_round_lo+b_round_hi
    fourth=3*PI.sqrt()/(8*qb*qb*qb.sqrt())
    eighth=105*PI.sqrt()/(32*qb*qb*qb*qb*qb.sqrt())
    balance_rate=(hi-lo)**2/8*(2*coef*(fourth+hi**4*eighth)).sqrt()
    bt=btail + delta**2/8*(tau-lo*lo)*sum(mass).sqrt()+balance_rate
    n=panels+1
    kcenter=np.empty((n,n))
    kround2=arb(0)
    previous=None
    gaussian=[(-tau*s/2).exp() for s in x2]
    for i in range(n-1,-1,-1):
        radius=nodes[i]
        vals=[]
        # Uniform mesh: each exponential row is propagated by multiplication.
        step_exp=[(k*radius*delta).exp() for w,k in all_upper]
        theta=[w*(k*radius*radius).exp() for w,k in all_upper]
        phase_step=(-lo*radius*delta).exp()
        phase=4*gamma*lo*radius*(-lo*radius*radius).exp()
        for j in range(i,n):
            vals.append((sum(theta)+phase*nodes[j])*d[i]*d[j]*gaussian[i]*gaussian[j])
            theta=[t*z for t,z in zip(theta,step_exp)]
            phase*=phase_step
        for j in range(i,n):
            k1 = gd[i]*(gd[j]*vals[j-i]+(gl[j]*vals[j+1-i] if j<panels else 0))
            if i<panels:
                mixed=vals[1] if j==i else previous[j-i-1]
                k1 += gl[i]*(gd[j]*mixed+(gl[j]*previous[j-i] if j<panels else 0))
            val = float(k1)
            kcenter[i,j]=kcenter[j,i]=val
            kround2+=(1 if i==j else 2)*(k1-arb(val)).abs_upper()**2
        previous=vals
    gaussian_difference=((4*delta+(2*PI/tau).sqrt())*coef*sum(mass)).sqrt()
    phase_interpolation=((4*delta+(4*PI/tau).sqrt())*coef*sum(mass)).sqrt()
    error = kt + delta**2/8*(arb(24)/5*tau*gaussian_difference+48*gamma*phase_interpolation)+kround2.sqrt()
    print("total kernel enclosure", str(error), flush=True)

    bnorm2=b@b
    col=kcenter@b
    v=col/bnorm2-(b@col)/(2*bnorm2*bnorm2)*b
    rank_error=arb(2000*n)/2**52
    vnorm=sum(arb(float(w))**2 for w in v).sqrt()
    final_error=rank_error+error+2*vnorm*(bt+b_round)
    print("rank corrected enclosure", str(final_error), "correction norm",str(vnorm),flush=True)
    level=float(arb(1)-final_error.upper()-arb("0.0007"))
    for b_ep in (b_lo,b_hi):
        sym=kcenter-np.outer(b_ep,v)-np.outer(v,b_ep)
        sym=(sym+sym.T)/2
        assert all(np.max(np.abs(w))<10 for w in (kcenter,b_ep,v,sym))
        head=level*np.eye(n)-sym
        try:
            factor=np.linalg.cholesky(head)
        except np.linalg.LinAlgError:
            from scipy.linalg import eigh
            print("diagnostic numerical upper eigenvalue",eigh(sym,subset_by_index=(n-1,n-1),eigvals_only=True), "test level", level)
            raise
        assert np.max(np.abs(factor))<3
        residual=np.max(np.abs(head-factor@factor.T))
        certified=arb(level)+n*arb(float(residual))+arb(100*n**3)/2**52+final_error
        assert certified < arb(2499)/2500, (certified, final_error)
        print("directed endpoint upper bound", certified, flush=True)
    assert vnorm < 1

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--low",default="0.899")
    p.add_argument("--high",default="0.901")
    p.add_argument("--panels",type=int,default=950)
    p.add_argument("--tail",type=int,default=44)
    p.add_argument("--pieces",type=int,default=4)
    p.add_argument("--width",default="6/25")
    a=p.parse_args()
    verify(a.low,a.high,a.panels,a.tail,a.width,a.pieces)
