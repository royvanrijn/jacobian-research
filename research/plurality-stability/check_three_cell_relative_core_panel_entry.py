"""Verify the relative core-panel entry condition at correlation 19/20."""

from fractions import Fraction as Q
from math import factorial
from flint import arb,ctx
from check_three_cell_radial_support_pressure import enclose
from check_three_cell_sharp_aligned_pair import lower_rows

def jensen(mesh=80,J=128):
    ctx.prec=300
    rho=enclose(Q(19,20))
    d=1-rho*rho
    k=rho*rho/d
    xlo=enclose(Q(1,40000))
    c=enclose(Q(97,100))
    tau=enclose(Q(1,20))
    al=[]
    for n in range(1,J+1):
        a=1+arb(n)/2
        gm=(arb(4)/d).gamma_lower(a)-(xlo*xlo/d).gamma_lower(a)
        al.append((tau-tau*tau/2)/2*gm*(2*rho/d.sqrt())**n
                  *(c**n-(c-1)**n)/factorial(n))
    low=arb(10)
    edges=[Q(1,40000)]+[Q(j,mesh) for j in range(1,2*mesh+1)]
    for aa,bb in zip(edges,edges[1:]):
        a,b=map(enclose,(aa,bb))
        v0,v1,curv=arb(0),arb(0),arb(0)
        e0,e1=(-k*a*a).exp(),(-k*b*b).exp()
        for n,p in enumerate(al,1):
            m=n-int(bb<=1)
            v0+=p*e0*a**m
            v1+=p*e1*b**m
            if aa< Q(1,100):
              curv+=p*e0*4*k*k*b**(m+2)
              if m>=2:
                curv+=p*e0*m*(m-1)*b**(m-2)
            else:
              curv+=p*e0*b**m*max(abs(m/a-2*k*a).upper(),abs(m/b-2*k*b).upper())**2
        out=min(v0.lower(),v1.lower())-(b-a)**2*curv/8
        low=min(low,out.lower())
    return low

def verify():
    ctx.prec = 300
    rho = enclose(Q(19, 20))
    d = 1 - rho**2
    kappa = rho**2 / d
    q = 2 * rho / d
    # Relative first-order kernel oscillation constants.
    assert q < 20 and kappa < 10 and (2 * kappa / arb(1).exp()).sqrt() < 3
    assert (arb.pi()*d / enclose(Q(99,100))).sqrt() < enclose(Q(57,100))
    assert d/enclose(Q(99,100)) < enclose(Q(1,10))
    assert (arb.pi().sqrt()/2 * (d/enclose(Q(99,100)))**(arb(3)/2)
            < enclose(Q(29,1000)))
    assert (3*arb.pi().sqrt()/4 * (d/enclose(Q(99,100)))**(arb(5)/2)
            < enclose(Q(9,1000)))
    assert 2*enclose(Q(102,100))/d < 21
    max_mesh = enclose(Q(1,1000))
    beta = enclose(Q(1,100))
    inflation = (4*max_mesh+max_mesh**2+(1-beta)*(2*max_mesh)**2/(beta*d)).exp()
    assert inflation < enclose(Q(102,100))
    assert 1/(arb(1).exp()*enclose(Q(1,4))*(1-max_mesh)) < enclose(Q(3,2))
    assert 1/(arb(1).exp()*(1-max_mesh)) < enclose(Q(37,100))
    assert 42*(40+20*3)*(-10*(rho*3-2)**2).exp() < 5
    def m0(x):
        return Q(57,100)*x+Q(1,10)
    def m1(x):
        return Q(1,10)*x+Q(29,1000)
    def m2(x):
        return Q(57,100)*x*x+Q(1,5)*x+Q(29,1000)
    def m4(x):
        return (Q(57,100)*x**4+Q(2,5)*x**3+
                Q(174,1000)*x*x+Q(1,25)*x+Q(9,1000))
    x_small=Q(1,4)
    term_x=21*20*(m1(2)+Q(2,1000)*m0(2))
    term_x+=max(21*Q(3,2)*m0(2),21*40*(m2(x_small)+Q(1,1000)*m0(x_small)))
    term_x+=21*3*Q(1,10)
    term_y_small=21*20*Q(1001,1000)*(
        Q(100004,100000)*m2(x_small)+40*m4(x_small))
    term_y_mid=21*20*(Q(1,10)*3*m0(3)+Q(8,1000)*m0(3)+
                       Q(1,10)*3+Q(29,1000)*4)
    term_y_mid+=21*Q(37,100)*(Q(57,100)*3+Q(1,10)*4)
    term_y_mid+=21*20*4*(Q(1,100)+Q(1,1000)*Q(29,1000))
    assert term_x+max(term_y_small,term_y_mid,Q(5)) < 1000

    # Permit larger relative intervals at small radii. The contribution
    # to the y-derivative charge from y <= end is uniformly bounded by
    # the integral of y^2 there.
    bands = ((Q(1,50), 18), (Q(3,20), 6), (Q(1,4), 2))
    def limited_x(end):
        return (420*(m1(end)+Q(2,1000)*m0(end))+
                840*(m2(end)+Q(1,1000)*m0(end))+
                21*Q(1,10)*min(3,20*end))
    def limited_y(end):
        return 420*Q(1001,1000)*(Q(100004,100000)*m2(end)+40*m4(end))
    def tail_y(end):
        return 420*Q(3001,1000)*(1+20*end*end)*end**3/3
    extra_y = sum((multiplier-1)*tail_y(end) for end,multiplier in bands)
    maxima = [multiplier*limited_x(end)+limited_y(end)+extra_y
              for end,multiplier in bands]
    maxima.append(term_x+max(term_y_mid,Q(5))+extra_y)
    adaptive_bound=max(maxima)
    assert adaptive_bound<1000

    delta = enclose(Q(1,50))
    b = arb(1)/3
    tau = enclose(Q(1,20))
    lowest = (1-tau)*(b-delta)
    highest = (1-tau)*(b+delta)+tau
    assert highest < arb(1)/2
    assert 2*(arb.pi()*lowest).sin()*(arb.pi()*(b-delta)).sin() > 1
    assert (arb.pi()*(2*delta+tau*(1-b+delta))).cos() > enclose(Q(97,100))
    j0=jensen()
    assert j0/(1+max_mesh)>enclose(Q(1,25))

    # SCB gives this base coercivity for every admissible mask.
    ap_floor=arb(10)
    for a,b,w,near in lower_rows(Q(19,20),4):
        bnd=w if near or (b is None or b>=1) else w/enclose(b).sqrt()
        ap_floor=min(ap_floor,bnd.lower())
    assert ap_floor*(1-enclose(Q(1204,10**8)))>enclose(Q(4,5))
    # The core step row used in SCB is larger than the needed global floor.
    from check_three_cell_sparse_core_width_basin import polar_coefficients,row_point
    A,M,_=polar_coefficients(Q(1,50),128)
    core_floor=min((w if near else w/enclose(b).sqrt()).lower()
                   for a,b,w,near,core in row_point(Q(19,20),Q(4),150,A,M)
                   if core)
    assert core_floor*(1-enclose(Q(1204,10**8)))>enclose(Q(4,5))
    assert (1-Q('0.999556'))*Q(4,5)>Q(1,3000)
    # Ordinary core means, not nodal interpolation values.
    h=Q(1,600000)
    mu=Q(1,3000)
    J=Q(1,25)
    assert bands[0][1]*h < Q(1,1000)
    # |f'| <= 2/5 in the first band and < 3 everywhere.
    f_variance = (9 + (18**2*Q(4,25)-9)*Q(2,3)*Q(1,50)**3+
                  (6**2-1)*9*Q(2,3)*Q(3,20)**3+
                  (2**2-1)*9*Q(2,3)*Q(1,4)**3)
    assert f_variance<(Q(16,5))**2
    assert Q(2)*Q(5,3)*Q(16,5)/Q(39,400)<110
    assert Q(16,5)**2/Q(39,400)<106
    residual=J-2000*h-106*h*h
    mixed=4110*h
    assert residual>0 and mixed*mixed<4*mu*residual
    start=Q(1,40000)
    count=600000
    for end,multiplier in (*bands,(Q(1),1)):
        ratio=enclose(end/start).log()/enclose(1+multiplier*h).log()
        proposed=int(float(ratio.upper()))+2
        assert ratio<proposed
        count+=proposed
        start=end
    assert count<2020000
    print('Jensen lower',float(j0),'adaptive row oscillation divided by h',
          float(adaptive_bound),'allowed base h',h,'node bound',count,
          'quadratic margin',float(4*mu*residual-mixed*mixed))

if __name__=='__main__':
    verify()
