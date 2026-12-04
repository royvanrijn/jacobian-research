"""Directed weighted tangential Schur comparison for the full-depth swap branch."""
from fractions import Fraction
from flint import arb, ctx


def A(value):
    ratio = Fraction(value)
    return arb(ratio.numerator)/ratio.denominator


def CDF(x):
    return (1 + (x/arb(2).sqrt()).erf())/2


def normal_probability(lo, hi, mean_lo, mean_hi, sigma_lo, sigma_hi):
    midpoint=(lo+hi)/2
    mean=max(mean_lo,min(mean_hi,midpoint))
    if lo<=mean<=hi:
        sigma=sigma_lo
    else:
        left,right=sorted([abs(lo-mean),abs(hi-mean)])
        extremum=((A(right)**2-A(left)**2)/(2*A(right/left).log())).sqrt()
        if extremum<sigma_lo:
            sigma=sigma_lo
        elif extremum>sigma_hi:
            sigma=sigma_hi
        else:
            # At the global maximum in sigma, even if a directed comparison
            # against a variance endpoint happens to remain undecided.
            sigma=extremum
    return CDF(A(hi-mean)/sigma)-CDF(A(lo-mean)/sigma)


def directed_schur(a,b,xlo,xhi,n=64):
    a,b,xlo,xhi=map(Fraction,[a,b,xlo,xhi])
    sigma_lo,sigma_hi=(1-A(b)**2).sqrt(),(1-A(a)**2).sqrt()
    cuts=[xlo+(xhi-xlo)*j/n for j in range(n+1)]
    scale=2**40
    table=[]
    for i in range(n):
        low,high=a*cuts[i],b*cuts[i+1]
        row=[]
        for j in range(n):
            upper=normal_probability(cuts[j],cuts[j+1],low,high,sigma_lo,sigma_hi)
            entry=int((scale*upper).upper().ceil().unique_fmpz())
            assert upper<A(Fraction(entry,scale))
            row.append(entry)
        table.append(row)
    weights=[1]*n
    for _ in range(35):
        action=[sum(a*b for a,b in zip(row,weights,strict=True)) for row in table]
        divisor=max(action)
        weights=[max(1,(10**9*x+divisor-1)//divisor) for x in action]
    rational=max(Fraction(sum(a*b for a,b in zip(row,weights,strict=True)),scale*w)
                 for row,w in zip(table,weights,strict=True))
    return A(rational)


def branch(a,b,R,J,h,xlo,delta,mmax,threshold):
    schur=directed_schur(a,b,xlo,R)
    a,b,R,J,h,xlo,delta,mmax,threshold=map(A,[a,b,R,J,h,xlo,delta,mmax,threshold])
    sda,sdb=(1-a*a).sqrt(),(1-b*b).sqrt()
    r0=(2*arb(2).log()).sqrt()
    z0=(r0*r0-h*h).sqrt()
    assert xlo<z0
    phi0=1/(2*arb.pi()).sqrt()
    c0=CDF(a*r0*arb(3).sqrt()/(2*sda))*(2*CDF(a*h/sda)-1)/h
    C=phi0*(CDF(R)-CDF(z0))
    def M(s):
        return (b*s*s/(1+b)).exp()/(1-b*b)
    theta_small=(b*h*h/(1+b)).exp()*schur/(
        a*CDF(a*xlo/sda)*(-(b*h/sdb)**2/2).exp()
    )
    theta_large=2*M(R)*mmax/(c0*h)
    theta=max(theta_small.upper(),theta_large.upper())
    assert mmax<C*h and theta<1
    S0=arb(2).sqrt()*A("0.00024")
    base=c0*S0*S0/C
    relative=1-(theta.sqrt()+(2*M(J)/base).sqrt()*delta)**2
    assert relative>0
    margin=base*relative
    assert margin>threshold, (schur,theta_small,theta_large,margin)
    return schur,theta_small,theta_large,margin


def main():
    ctx.prec=120
    rows=[
        ("0.90","0.91","2.80","1","0.085","1.17","0.000010","0.00026","0.0000000988"),
        ("0.90","0.91","2.95","1","0.13", "1.16","0.000003","0.00026","0.0000000107"),
    ]
    for row in rows:
        print(row,branch(*row))
    for R,h,delta,threshold in (
        ("2.60","0.076","0.00001","0.0000000450"),
        ("2.70","0.090","0.000005","0.0000000233"),
    ):
        lowest=None
        for n in range(360,380):
            a,b=Fraction(n,400),Fraction(n+1,400)
            _,_,_,margin=branch(a,b,R,"1",h,"1.17",delta,"0.00026",threshold)
            if lowest is None or margin<lowest:
                lowest=margin
        print("Full [0.90,0.95]",R,delta,lowest)



if __name__=="__main__":
    main()
