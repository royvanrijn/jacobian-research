"""Directed infinitesimal obstruction to AP6 plus its standard reserves."""
from fractions import Fraction as Q
from flint import arb, ctx
from check_three_cell_aligned_pair_midpoint import cosine_weights
from check_three_cell_radial_angular_prices import enclose

N = 665
RATE = Q(19,20)
EXPONENTS = (Q(1,4), Q(4), Q(32), Q(384))
AMPLITUDES = (Q(1,24), Q(1,12), Q(1,5), Q(1))

def calculate(rate):
    scale=1-rate**2
    pi=arb.pi()
    z=(arb(1)/4)
    factors=[z*z/2]+[
        z*arb.sin_pi(2*m*z)/(2*m*pi)+(arb.cos_pi(2*m*z)-1)/(2*m*pi)**2
        for m in range(1,N+1)
    ]
    b=[scale,scale*rate*pi/2]
    for n in range(2,N+1):
        b.append(b[n-2]*rate*rate*n/(n-1))
    mean=sum(f/(1+a) for a,f in zip(EXPONENTS,AMPLITUDES))
    exponents=(*EXPONENTS,Q(0))
    coeff=(*AMPLITUDES,-mean)
    assert sum(abs(v) for v in coeff)<Q(3,2)
    qp,qt,cap,angular,linear,alternative=map(arb,(0,0,0,0,0,0))
    for n in range(N+1):
        cosine=cosine_weights(n)
        assert sum(c for m,c in cosine)==1
        D=sum(enclose(c) if m==0 else
              6*(2*(m%2==1)-enclose(Q(9,4))*(m%3!=0))*enclose(c)/(m*pi)**2
              for m,c in cosine)
        half=arb(-1)**n/(2**n)
        def gamma_a(s):
            return (1+enclose(s)*scale)**(-1-arb(n)/2)
        f1=sum(enclose(v)*gamma_a(a) for a,v in zip(exponents,coeff))
        f2=sum(enclose(v*w)*gamma_a(a+b0)
               for a,v in zip(exponents,coeff) for b0,w in zip(exponents,coeff))
        qp+=b[n]*((D-1)*f2+(D+1)*f1**2)/2
        qt+=b[n]*((half-1)*f2+(half+1)*f1**2)/2
        if n>=2:
            k=12*sum(enclose(c)*factors[m] for m,c in cosine)
            cap+=b[n]*k*(f2+f1**2)/2
        if n>=1:
            angular+=b[n]*n*enclose(Q(-3,16))**(n-1)*(f2-f1**2)/4
            linear+=b[n]*n*(-1)**(n-1)*(arb(1)/2-arb(3)/(2*pi*pi))*(f2+f1**2)/2
            g=enclose(Q(12,100))*n*enclose(Q(-1,2))**(n-1)
            if n>=2:
                g+=enclose(Q(347,4000))*n*(n-1)*enclose(Q(-1,2))**(n-2)
            alternative+=2*b[n]*g*(f2-f1**2)
    upper=rate.upper()
    # |D_n| <3 and ||f||_infty <= sum(abs(coeff)) < 3/2.
    # Since ((D-1)E f²+(D+1)(E f)²)/2
    # = D(E f²+(E f)²)/2 - Var(f)/2, absolute value <8.
    # The same cap holds for all three other coefficients.
    tail=8*scale.upper()*upper**(N+1)*((N+2)/(1-upper)+upper/(1-upper)**2)
    tail_linear=8*scale.upper()*upper**(N+1)*(
        (N+2)**2/(1-upper) + 2*(N+2)*upper/(1-upper)**2
        + upper*(1+upper)/(1-upper)**3)
    return (tuple(v+arb(0,tail.upper()) for v in (qp,qt,cap,angular,alternative))
             + (linear+arb(0,tail_linear.upper()),)),tail

def verify():
    ctx.prec=256
    (phase_only,aligned,cap,angle,alternative,linear),tail=calculate(enclose(RATE))
    assert enclose(Q(3388,10**7))<phase_only<enclose(Q(33881,10**8))
    assert aligned<enclose(-Q(1223,10**7))
    assert phase_only/(phase_only-aligned)>enclose(Q(367,500))
    assert phase_only-cap-angle>enclose(Q(9,10**6))
    print("AP6 quadratic",phase_only.str(15))
    print("Full aligned quadratic",aligned.str(15))
    print("Necessary midpoint fraction", (phase_only/(phase_only-aligned)).str(15))
    print("AP5 maximum",cap.str(15),"optimized local angular deduction",angle.str(15))
    print("Positive even after both deductions",(phase_only-cap-angle).str(15))
    assert linear>enclose(Q(1713,10**7))
    assert phase_only-cap-angle-linear<enclose(-Q(1619,10**7))
    assert phase_only-cap-alternative<enclose(-Q(138,10**7))
    print("Additional midpoint linear extraction",linear.str(15))
    print("Older angular correction plus both midpoint deductions",(phase_only-cap-angle-linear).str(15))
    print("New joint angular comparator plus the AP5 cap",(phase_only-cap-alternative).str(15))
    print("Absolute directed polar tail",tail.str(8))

if __name__=="__main__":
    verify()
