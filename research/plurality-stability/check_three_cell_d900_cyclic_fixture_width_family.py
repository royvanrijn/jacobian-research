
"""Directed width-family and joint angular bounds for the .920 fixture."""

import json
from pathlib import Path
from fractions import Fraction as Q
from math import comb,factorial
from flint import arb,ctx
from check_three_cell_d900_transport_winner_tube_0920 import real
from check_three_cell_radial_purity_extension import simplex
ctx.prec=420
N=192
MAXDEG=112
MAXHARM=42
PACKET = Path(__file__).with_name("three_cell_d900_cyclic_frequency_obstruction_0920.json")
data = json.loads(PACKET.read_text())
assert list(map(Q, data["survival_knots"])) == [Q(j, 12) for j in range(13)]
q = [[Q(v) for v in row] for row in data["width_knots"]]
assert all(len(row) == 3 and 0 < min(row) and sum(row) == 1 for row in q)
tau = Q(1, 3)

def reference():
    step=[]
    for a,b in zip(q,q[1:],strict=False):
        for j in range(N//12):
            z=Q(2*j+1,2*(N//12))
            step.append([(1-z)*x+z*y for x,y in zip(a,b,strict=True)])
    assert all(sum(x[i] for x in step)/N==Q(1,3)for i in range(3))
    err=sum(sum(abs(a-b) for a,b in zip(x,y))for x,y in zip(q,q[1:]))/(4*N)
    amp=sum(sum(abs(x-tau)for x in row)for row in step)/N
    return step[::-1],err,amp

def project():
    t=[-real(1-Q(j,N)).log() for j in range(N)]
    weights={}
    for n in range(MAXDEG+1):
        alpha=1+real(Q(n,2))
        z=[x.gamma_upper(alpha)for x in t]+[arb(0)]
        weights[n]=[a-b for a,b in zip(z,z[1:])]
    proj={}
    for ell in range(MAXHARM+1):
        for n in range(ell,MAXDEG+1,2):
            j=(n-ell)//2
            coeff=[real(Q((-1)**k*comb(j+ell,j-k),factorial(k)))for k in range(j+1)]
            root=real(Q(factorial(j),factorial(j+ell))).sqrt()
            columns=[weights[ell+2*k] for k in range(j+1)]
            proj[n,ell]=[root*sum(c*x for c,x in zip(coeff,v,strict=True))for v in zip(*columns,strict=True)]
    return proj

def angular_weights(step,amp,proj):
    out=[arb(0)for n in range(MAXDEG+1)]
    p=[[(1-amp)*tau+amp*x for x in v]for v in step]
    pr=[[real(v)for v in row]for row in p]
    pi=arb.pi()
    angular_trace=arb(0)
    for ell in range(MAXHARM+1):
        a=pr if ell==0 else [[(pi*ell*x).sin()/(pi*ell)for x in row]for row in pr]
        angular_trace+=(1 if ell==0 else 2)*sum(sum(x*x for x in v)for v in a)/N
        a=list(zip(*a,strict=True))
        for n in range(ell,MAXDEG+1,2):
            w=proj[n,ell]
            out[n]+=(1 if ell==0 else 2)*sum(sum(x*y for x,y in zip(w,v,strict=True))**2 for v in a)
    return out, 1-angular_trace

def deficit(r, head, angular_tail):
    total=sum(r**n*x for n,x in enumerate(head))
    mass=1-sum(head)
    # Omitted angular frequencies are all at least MAXHARM+1.
    assert mass > angular_tail > 0
    tail=(r**(MAXHARM+1)-r**(MAXDEG+1))*angular_tail+r**(MAXDEG+1)*mass
    return total+tail-simplex(r)


def affine_width(y):
    index=min(int(y*12),11)
    value=y*12-index
    return [(1-value)*a+value*b for a,b in zip(q[index],q[index+1],strict=True)]

def reserve():
    # Two distinct ordinary angular moment triples from the same partition.
    r=real(Q(".9199")).union(real(Q(".9201")))
    center=real(Q(".920"))
    eps=real(Q(1,8000))
    angular_mass=[]
    intervals=((Q(".70"),Q(".83")),(Q(".83"),Q(".96")))
    for a,b in intervals:
        endpoints=sorted({a+(b-a)*Q(k,192) for k in range(193)}
                         | {Q(k,12)for k in range(13)if a<Q(k,12)<b})
        t=[-real(y).log()for y in endpoints]
        gamma=lambda z:(z/(1-center)).gamma_upper(real(Q(3,2)))/real(Q(3,2)).gamma()
        masses=[gamma(u)-gamma(s)for s,u in zip(t,t[1:])]
        rows=list(zip(endpoints[:-1],endpoints[1:],masses,strict=True))
        bounds=t[-1].union(t[0])
        factor=((1-center)/(1-r))**real(Q(3,2))*((1/(1-center)-1/(1-r))*bounds).exp()
        angular_mass.append(([(affine_width(lo),affine_width(hi),mass)for lo,hi,mass in rows],factor))
    # p and p_lambda differ by at most eps in total L1 under the common tilt on these bins.
    required=real(Q(1,40000))
    end=arb(0)
    for j in range(100):
        a,b=Q(".8")+Q(j,500),Q(".8")+Q(j+1,500)
        pair=[]
        for rows,factor in angular_mass:
            values=[arb(0)for _ in range(3)]
            for low,high,mass in rows:
                for i,(l,h)in enumerate(zip(low,high,strict=True)):
                    corner=[tau+z*(x-tau)for x in (l,h)for z in (a,b)]
                    p=real(min(corner)).union(real(max(corner)))
                    values[i]+=mass*p.sin_pi()/arb.pi()
            pair.append([value*factor+arb(0,eps.upper())for value in values])
        A,B=pair
        assert min(A+B)>0
        # The second and third label pair determines incompatibility.
        kA=(A[0]**2-A[1]**2-A[2]**2)/(2*A[1]*A[2])
        kB=(B[0]**2-B[1]**2-B[2]**2)/(2*B[1]*B[2])
        c=max((a/b).upper()for a,b in zip(A,B,strict=True))/(A[1]*A[2])
        c+=max((b/a).upper()for a,b in zip(A,B,strict=True))/(B[1]*B[2])
        d=(2*(1/(A[1]*B[1])+1/(A[2]*B[2]))).sqrt()
        assert kB-kA>c*required+d*required.sqrt(),(a,b,kB-kA,c*required+d*required.sqrt())
        end=arb.pi()*r*(1-r)/(1+r)**2*required
        assert end>real(Q(15,10000000))
    print("joint angular reserve",float(end.lower()),flush=True)

def verify_high_rate_perimeter_constants():
    r = real(Q(".9950016"))
    d = 1-r*r
    lipschitz = r/(2*arb.pi()*d).sqrt()
    derivative = 3/(4*arb.pi()**2)*(
        2*(-r).acos()/d.sqrt() + (r/2).acos()/(1-r*r/4).sqrt()
    )
    assert lipschitz < 4 and derivative < real(Q(11, 5))**2
    cost = 4*Q(4)*Q(11, 5)*Q(1, 100000)**2 + Q(2, 10**9)
    assert Q(30, 10**9)-cost > Q(24, 10**9)
    print("High-rate core transfer cost bound", cost)


def main():
    step, radial_error, amplitude_norm = reference()
    radius = Q(13, 1000)
    width_error = radial_error + amplitude_norm/200 + radius
    proj = project()
    worst = (float("-inf"), None, None)
    for j in range(20):
        amplitude = Q(161, 200) + Q(j, 100)
        head, angular_tail = angular_weights(step, amplitude, proj)
        for k in range(58):
            lo = Q(223, 250) + Q(k, 1000)
            hi = lo + Q(1, 1000)
            rate = real(lo).union(real(hi))
            gain = deficit(rate, head, angular_tail) + real(width_error)
            assert gain < real(Q(-1, 1000)), (amplitude, lo, gain)
            worst = max(worst, (float(gain.upper()), amplitude, lo))

    # Width averaging at fixed angle and the large-oscillation example.
    r = real(Q(19, 20))
    assert r/(2*arb.pi()*(1-r*r)).sqrt() < real(Q(5, 4))
    slope = max(
        12*sum(abs(a-b) for a, b in zip(left, right, strict=True))
        for left, right in zip(q, q[1:])
    )
    assert slope < Q(25, 4)
    assert (-arb(1)/2).exp() < real(Q(5, 8))
    norm = sum(
        sum(x*x+x*y+y*y for x, y in zip(left, right, strict=True))/36
        for left, right in zip(q, q[1:])
    )
    assert 2*(1-real(norm)-(-arb(18)).exp())-real(Q(1, 128)) > real(Q(21, 20))
    print("Width Riemann and amplitude errors", radial_error, amplitude_norm/200)
    print("All 1160 rate/amplitude slabs, worst gain", worst, flush=True)
    reserve()
    verify_high_rate_perimeter_constants()


if __name__ == "__main__":
    main()
