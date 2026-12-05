
from flint import arb, ctx

ctx.prec=100

def maximum(items):
    return max(a.upper() for a in items)

def mixed_head_check():
    mass=arb(27)/160
    price=arb(8)/5
    pi=arb.pi()
    slope=(arb(1)/2).sqrt()
    intercept=slope/pi-slope/4
    first=intercept/(1-slope)
    second=(1/pi-intercept)/slope
    assert 0<first<second<arb(1)/2
    probes=[(arb(0),arb(0)),(first,first),(second,1/pi),
            (1-second,1/pi),(1-first,first),(arb(1),arb(0))]
    width=arb(1)/10
    step=160
    n_alpha=512
    # Positive weights for the linear interpolant on [i*h,(i+1)*h].
    right=(1-(1+width)*(-width).exp())/width
    left=1-(-width).exp()-right
    assert left>0 and right>0
    powers=[]
    for i in range(step+1):
        t=i*width
        powers.append((t,t*t/2,(t*t*t/2).sqrt() if i else arb(0),(-t).exp()))
    tail=(1+1/pi)*(-16*arb(1)).exp()*(16*16+2*16+2)/2
    maxb=arb(0)
    for i in range(n_alpha):
        a,b=arb(i)/n_alpha,arb(i+1)/n_alpha
        middle=min(max(arb(1)/2,a),b)
        d=2*(middle*(1-middle)).sqrt()
        prev=arb(0)
        accum=arb(0)
        for j in range(1,step+1):
            t,t2,t32,gauss=powers[j]
            extreme=a if j>20 else b
            c=extreme*t+(1-extreme)*t2-price
            vals=[u*c+v*d*t32 for u,v in probes]
            upper=maximum(vals)
            accum+=powers[j-1][3]*(left*prev+right*upper)
            prev=upper
        new=price*mass+accum+tail
        if new.upper()>maxb:
            maxb=new.upper()
    print("Combined nonradial head support:",maxb)
    assert maxb<arb(74)/100

def radial_check():
    mass=arb(27)/160
    price=arb(16)/25
    a,b=arb(1)/5,arb(9)/5
    bound=price*mass+1-price-(a*a+1-price)*(-a).exp()+(
        b*b+1-price)*(-b).exp()
    print("Radial quadratic head support:",bound)
    assert bound<arb(74)/100


def trace_and_spectrum_check():
    lo,hi=arb(9)/10,arb(91)/100
    B=arb(6)/100
    dc=(6*hi+4)/(2*hi+1)
    density=B*(1+hi)/(2*hi)*(2+1/hi)/(arb(7)/2)*dc.exp()
    assert density>arb(2)/3
    print("UA6 example outer trace, lower bound:",density)
    assert arb(21)/100 > (arb(1)/20)/lo**2
    contact_ratio=(arb(1)/20)/hi+arb(74)/100+(arb(21)/100)*hi
    assert contact_ratio<arb(99)/100
    print("Support branch contact ratio, upper bound:",contact_ratio)


if __name__=="__main__":
    mixed_head_check()
    radial_check()
    trace_and_spectrum_check()
