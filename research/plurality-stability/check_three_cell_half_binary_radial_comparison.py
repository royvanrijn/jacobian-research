from flint import arb, ctx, fmpq as Q
from math import comb, factorial

ONE = Q(1)
LO, HI = Q(8985,10000), Q(9028,10000)
CAPS = [Q(217,1000),Q(153,1000),Q(124,1000),Q(109,1000)]
QUANTILE_HEADS = [(-99,595),(-463,334),(-449,251),(-404,247)]

ROOT_LEFT = [
    [(109899,), (40499,)],
    [(96366,303633),(36659,363340)],
    [(72401,187637,639961),(29049,248553,622396)],
    [(55346,138409,469650,936593),(22405,193518,442825,941251)],
]

def evaluate(coeff, x):
    out = Q(0)
    for k in reversed(coeff):
        out = x*out+k
    return out

def positive_integral(coeff, roots):
    covers = [(Q(n,100000),Q(n+2,100000)) for n in roots]
    assert len(covers)==len(coeff)-1
    assert covers[0][0]>0
    assert all(covers[j][1]<covers[j+1][0] for j in range(len(covers)-1))
    # Sign changes in as many disjoint rational intervals as the degree
    # certify that all roots are simple, real, positive, and covered.
    assert all(evaluate(coeff,left)*evaluate(coeff,right)<0 for left,right in covers)

    antiderivative = [Q(0) for _ in coeff]
    for k in reversed(range(len(coeff))):
        antiderivative[k] = (k+1)*antiderivative[k+1]-coeff[k] if k+1<len(coeff) else -coeff[k]

    def primitive(x):
        return arb(evaluate(antiderivative,x))*(-arb(x)).exp()

    pos = arb(0)
    previous = Q(0)
    for left,right in covers:
        middle = (previous+left)/2
        value = evaluate(coeff,middle)
        assert value!=0
        if value > 0:
            pos += primitive(left)-primitive(previous)
        pos += (right-left)*(-arb(left)).exp()*evaluate([abs(c) for c in coeff],right)
        previous=right
    value = evaluate(coeff, previous+1)
    assert value!=0
    if value>0:
        pos -= primitive(previous)
    return pos

def _verify_radial_ranges():
    ctx.prec = 100
    ranges=[]
    for j,(qs,cap) in enumerate(zip(QUANTILE_HEADS,CAPS),1):
        coefficients = [Q((-1)**k*comb(j,k),factorial(k)) for k in range(j+1)]
        down, up = (Q(v,1000) for v in qs)
        lp = [-v for v in coefficients]; lp[0]+=down
        hp = coefficients.copy(); hp[0]-=up
        neg = -arb(down)/3 + positive_integral(lp,ROOT_LEFT[j-1][0])
        pos = arb(up)/3 + positive_integral(hp,ROOT_LEFT[j-1][1])
        # Work with exact outward endpoint caps for the range [-a,b].
        a,b = neg.upper(),pos.upper()
        assert a>0 and b>0 and a<2*b and b<2*a
        norm_bound = a*a+b*b+(a-b)*(a-b)
        assert norm_bound<cap
        print("Radial weight cap",2*j,norm_bound)
        ranges.append((a,b,down,up))
    return ranges


def verify_radial_caps():
    """Replay the four separate radial head caps and return rational bounds."""
    _verify_radial_ranges()
    return tuple(CAPS)


def verify_comparison():
    ranges = _verify_radial_ranges()
    PI = arb.pi()
    d = 2*ONE/3*(1-HI**6)-Q(71,1000)
    d += (HI**6-HI**8)*(2*ONE/3-sum(CAPS[:3]))
    d += (HI**8-HI**10)*(2*ONE/3-sum(CAPS))
    assert LO*LO>Q(4,5)
    assert d>Q(1,4)
    angular = arb(0)
    last = arb(0)
    k = LO/(1-LO*LO)
    for j in range(1,53):
        a=Q(j,100)
        z=k*a*a
        weight=arb(z)*(-arb(z*z)/4).exp()/(PI*PI)
        mass=arb(d)-2*(1-(-arb(a*a)/2).exp())
        assert weight-last>0
        assert mass>0
        angular+=(weight-last)*mass
        last=weight

    a, b = arb(LO).asin(), arb(LO/2).asin()
    simplex=arb(1)/3+3*(a+b)*(PI+a-b)/(4*PI*PI)
    binary=arb(1)-arb(LO).acos()/PI
    gap_bound=arb(d)/4+angular+simplex-binary
    assert gap_bound>Q(11,1000)
    print("Radial missing-label difference floor",arb(d))
    print("Additional half-arc angular loss",angular)
    print("Uniform half-binary loss to simplex",gap_bound)

    def angular_lower(diff_floor, steps):
        total,last = arb(0),arb(0)
        for j in range(1,steps+1):
            a=Q(j,100)
            z=k*a*a
            weight=arb(z)*(-arb(z*z)/4).exp()/(PI*PI)
            mass=arb(diff_floor)-2*(1-(-arb(a*a)/2).exp())
            assert weight-last>0
            assert mass>0
            total+=(weight-last)*mass
            last=weight
        return total

    eta=Q(7,200)
    balanced_margin=(Q(1,4)-eta)*d+angular+simplex-binary-2*HI**2*eta**2
    assert balanced_margin>Q(3,10000)
    print("Uniform balanced-mask variable-width margin",balanced_margin)

    eta=Q(9,500)
    scale=(1+6*eta)**2/4
    pcaps=[]
    for neg,pos,down,up in ranges:
        a = ((1+2*eta)*neg-4*eta/3*down).upper()
        b = ((1+2*eta)*pos+4*eta/3*up).upper()
        assert a>0 and b>0 and a<2*b and b<2*a
        pcaps.append((a*a+b*b+(a-b)*(a-b)).upper()/4)
    radial_gap=arb((1-HI**6)/6-Q(71,1000)*scale)
    tail_6=arb(1)/6-sum(pcaps[:3])
    tail_8=arb(1)/6-sum(pcaps)
    assert tail_6>0
    radial_gap+=(HI**6-HI**8)*tail_6
    if tail_8>0:
        radial_gap+=(HI**8-HI**10)*tail_8
    diff_floor=(radial_gap-2*HI**6*eta**2)/(Q(1,4)+eta)
    angular_var=angular_lower(diff_floor,47)
    unbalanced_margin=radial_gap+angular_var+simplex-binary-2*HI**6*eta**2
    assert unbalanced_margin>Q(3,10000)
    print("Uniform unbalanced-mask variable-width radial gap",radial_gap)
    print("Uniform unbalanced-mask variable-width difference floor",diff_floor)
    print("Uniform unbalanced-mask variable-width margin",unbalanced_margin)


def verify_fixed_palettes():
    ctx.prec = 100
    pi=arb.pi()
    a=2*pi/3
    d = 2*ONE/3*(1-HI**6)-Q(71,1000)
    d += (HI**6-HI**8)*(2*ONE/3-sum(CAPS[:3]))
    d += (HI**8-HI**10)*(2*ONE/3-sum(CAPS))
    k=LO/(1-LO*LO)

    def upper_density(t):
        theta=a*t
        cosine=theta.cos()
        z=max((LO*cosine).upper(),(HI*cosine).upper())
        v=1-z*z
        return (1-LO*LO)*(1/v+z*(pi/2+z.asin())/(v*v.sqrt()))

    n=1024
    integral=arb(0)
    for j in range(n):
        integral+=Q(2*j+1,2*n*n)*upper_density(Q(j,n))
    end=upper_density(Q(1))
    low_label_self=Q(8,9)*integral+Q(2,9)*end
    high_label_self=Q(2,3)*integral+end/3
    assert low_label_self<Q(276,1000)
    assert high_label_self<Q(225,1000)
    angular,last=arb(0),arb(0)
    for j in range(1,53):
        t=Q(j,100)
        z=k*t*t
        weight=arb(z)*(-arb(z*z)/4).exp()/(pi*pi)
        mass=arb(d)-2*(1-(-arb(t*t)/2).exp())
        assert weight-last>0
        assert mass>0
        angular+=(weight-last)*mass
        last=weight
    low_label_margin=arb(d)+2*angular-low_label_self
    high_label_margin=arb(d)-high_label_self
    assert low_label_margin>Q(8,1000)
    assert high_label_margin>Q(3,100)
    print("Fixed-palette low-label normalized margin",low_label_margin)
    print("Fixed-palette high-label normalized margin",high_label_margin)


if __name__ == "__main__":
    verify_comparison()
    verify_fixed_palettes()
