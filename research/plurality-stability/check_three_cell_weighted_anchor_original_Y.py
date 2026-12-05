"""Directed budgets for original noncyclic Y from finite weighted anchors."""
from math import factorial
from flint import arb, ctx

ctx.prec=100
rlo,rhi=arb(9)/10,arb(91)/100
q,s=arb(49)/50,arb(22)/25
v=s*(1-q)/(q*(1-s))
cap=arb(8)/9


def coefficient_checks():
    ell=(q/rhi).log()
    assert 60*ell>2
    for n in range(1,61):
        assert n*n<120*((q/rhi)**n-1),n
    B=arb(3)/50
    # Anchor budget S_s(lambda R)<=.00018 B.
    moment_ratio=(cap/B)**(1-v)*(arb(18)/100000)**v
    measured=120*(moment_ratio-1)
    assert measured<210
    print("Conditional original Y/B upper bound:",measured)


def positive_head(rate,threshold,N):
    # R(t,theta)=1_{t>=threshold}(T(3theta)-p*).
    # Polar exponential kernel and Gamma tilt, all terms positive.
    d=1-rate*rate
    x=threshold/d
    A=arb(0)
    moments={}
    for k in range(1,N//3+1):
        if k%3==0:
            continue
        m=3*k
        for j in range((N-m)//2+1):
            n=m+2*j
            if n not in moments:
                moments[n]=x.gamma_upper(1+arb(n)/2)
            A+=rate**n*moments[n]**2/(factorial(j)*factorial(j+m)*k*k)
    return d*9/(2*arb.pi()**2)*A


def feasibility_examples():
    # For ordinary partitions, inside radius take T; outside take T(3theta).
    # Their noncyclic part is exactly the polar R in positive_head.
    moderate_T=arb(8)/5
    B=positive_head(rlo,moderate_T,140)
    G=positive_head(s,6*moderate_T,180)+(arb(2)/3)*(1+s)*s**181
    assert B>arb(3)/50 and G<B*arb(18)/100000
    print("Ordinary realization of measured moderate-B budget: B >",B," and G/B <",G/B)


if __name__=="__main__":
    coefficient_checks()
    feasibility_examples()
