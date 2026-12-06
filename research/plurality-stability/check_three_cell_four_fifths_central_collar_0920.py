"""Directed core width exclusion with four-fifths companion occupancy."""

from fractions import Fraction as Q
from flint import arb, ctx
from check_three_cell_two_annulus_switch_0920 import W, outside_earlier_tests
from three_cell_d900_labelled_radial import ac

CORE = (Q(".9968"), Q(1))
OUTER = (Q(".92310"), Q(".93035"))
COMPENSATION = (Q(1,4), Q(1,3))

def core_fixture():
    windows = ((CORE, (Q(4,5), Q(1,5), Q(0))),
               (OUTER, (Q(".779"), Q(".1105"), Q(".1105"))))
    cuts=sorted({x for a,b,w in W for x in (a,b)}
                | {z for ((a,b),_) in windows for z in (a,b)}
                | set(COMPENSATION))
    trial = []
    displacement = [Q(0)]*3
    for a,b in zip(cuts[:-1],cuts[1:],strict=True):
        base = next(w for lo,hi,w in W if lo<=a and b<=hi)
        step = next(w for ((lo,hi),w) in windows if lo<=a and b<=hi) if any(
                    lo<=a and b<=hi for ((lo,hi),_) in windows
                ) else base
        trial.append((a,b,step))
        for i in range(3):
            displacement[i]+=(b-a)*(step[i]-base[i])
    A,B = COMPENSATION
    profile=[]
    for a,b,w in trial:
        if A<=a and b<=B:
            w=tuple(v-x/(B-A) for v,x in zip(w,displacement,strict=True))
        assert min(w)>=0 and sum(w)==1
        if profile and profile[-1][2]==w:
            profile[-1]=(profile[-1][0],b,w)
        else:
            profile.append((a,b,w))
    assert all(sum((b-a)*w[i] for a,b,w in profile)==Q(1,3) for i in range(3))
    return profile

def verify():
    ctx.prec=150
    x=arb("0.04")
    stop=arb(".922")
    threshold=(8*arb.pi()/3)*(arb(5)/2)*stop*(-arb(1)/2).exp()/(2*arb.pi()).sqrt()
    threshold*=((arb(1)/2+stop/(1-stop))*x*x).exp()
    assert threshold<arb("4.77")
    assert arb(128).log()>threshold
    assert (arb.pi()/5).cos()>ac(Q(4,5))
    assert (-2*x*x).exp()>ac(CORE[0])
    for q in (Q(".38"),Q(".40")):
        assert ac(OUTER[0])<(-ac(q*q/2)).exp()<ac(OUTER[1])
    profile=core_fixture()
    head=outside_earlier_tests(profile)
    print("heads",*(x.str(12) for x in head),"upper reciprocal budget",threshold.str(10),
          "lower mixed logarithmic measure",arb(128).log().str(10),flush=True)

if __name__=="__main__":
    verify()
