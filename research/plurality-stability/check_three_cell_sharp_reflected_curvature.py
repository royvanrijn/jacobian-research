"""Directed reflection-even Hermite curvature for the .775-to-.78 join."""
from fractions import Fraction
from math import comb, factorial
from unittest.mock import patch

from flint import arb, arb_poly, ctx

import check_three_cell_two_anchor_curvature as head
flat = head.flat

Q = Fraction
RATIOS = (Q(1), Q(1,2), Q(13,25), Q(1), Q(13,25), Q(13,25))
CONSTANTS = {1: Q(393,1000), 2: Q(161,500)}


def enclose(x):
    return arb(x.numerator)/x.denominator


def certify_ratio(mode):
    omega = mode*arb.pi()
    center = (omega/3).sin()
    ratio = enclose(RATIOS[mode])
    epsilon = arb(1)/100
    if not (abs((omega/3).cos())+omega*epsilon)**2 < ratio:
        raise ValueError(f"No central angular estimate at harmonic {mode}")

    def widths(t,y):
        return [t,(1-t)/2-y,(1-t)/2+y]

    def value(p):
        a = [((omega*x).sin()-center)/omega for x in p]
        return ratio*sum((x-arb(1)/3)*(x-arb(1)/3) for x in p)-sum(v*v for v in a)

    def gradient(p):
        first = [2*(ratio*(x-arb(1)/3)-((omega*x).sin()-center)*(omega*x).cos()/omega)
                 for x in p]
        return first[0]-(first[1]+first[2])/2,first[2]-first[1]

    boxes=[(Q(0),Q(1,3),Q(0),Q(1,2))]
    accepted=0
    visited=0
    while boxes:
        t0,t1,y0,y1=boxes.pop()
        visited+=1
        if 3*t0+2*y0>1:
            continue
        t1=min(t1,(1-2*y0)/3)
        y1=min(y1,(1-3*t0)/2)
        p=widths(enclose(t0).union(enclose(t1)),enclose(y0).union(enclose(y1)))
        if all(abs(x-arb(1)/3)<=epsilon for x in p) or value(p)>0:
            accepted+=1
            continue
        pt=widths(enclose((t0+t1)/2),enclose((y0+y1)/2))
        dt,dy=gradient(p)
        if value(pt)>enclose(t1-t0)*abs(dt)/2+enclose(y1-y0)*abs(dy)/2:
            accepted+=1
            continue
        if visited>1_000_000 or max(t1-t0,y1-y0)<Q(1,2**25):
            raise ValueError(f"Unverified harmonic {mode} box {t0,t1,y0,y1}")
        if t1-t0>=y1-y0:
            t=(t0+t1)/2
            boxes.extend(((t0,t,y0,y1),(t,t1,y0,y1)))
        else:
            y=(y0+y1)/2
            boxes.extend(((t0,t1,y0,y),(t0,t1,y,y1)))
    return visited,accepted


def polar_heads(degree_limit,scale):
    if degree_limit>5:
        raise ValueError("The fixed angle bounds cover the first five degrees")
    # t=|x|²/2=d*y². A degree-m orthonormal polar basis uses
    # sqrt(j!/(j+k)!) t^(k/2) L_j^k(t), 2j+k=m.
    t=arb_poly([arb(0),arb(0),scale**2/2])
    result=[]
    for degree in range(1,degree_limit+1):
        sq=arb_poly([0])
        for j in range(degree//2+1):
            k=degree-2*j
            radial=sum((arb((-1)**i*comb(j+k,j-i))/factorial(i)*t**i
                        for i in range(j+1)),arb_poly([0]))
            if k:
                sq+=2*enclose(RATIOS[k])*factorial(j)/factorial(j+k)*t**k*radial**2
            else:
                sq+=(radial-enclose(CONSTANTS[j]))**2
        result.append(sq)
    return result


def loss_curvature(a, radius, positive_part):
    phi_zero = (2 * arb.pi()).rsqrt()
    a2 = a**2
    angular = phi_zero * enclose(positive_part) * a * (-3 * a2 / 8).exp()
    angular += 2 * phi_zero**2 * (-a2 / 2).exp()
    return (arb.pi() * radius**2 * angular).upper()


def row_loss_cap(row_data, u, panels, positive_part=Q(9,8)):
    d, kappa, row = row_data
    scale = (2 * d).sqrt()
    core = arb(1) / 20
    # Cancel the initial row's first power of y at the origin.
    a = u * scale * core
    phi_zero = (2 * arb.pi()).rsqrt()
    angular = phi_zero * enclose(positive_part) * a + 2 * phi_zero**2
    bound = (4 * arb.pi() * scale**2 * core * angular * (kappa * core**2).exp() / row[0]).upper()
    step = (10 - core) / panels
    for j in range(panels):
        lo = core + j * step
        hi = lo + step
        radius = scale * lo.union(hi)
        weight = (lo * row(lo) * (-kappa * hi**2).exp() / 4).lower()
        assert weight > 0
        bound = max(bound, (loss_curvature(u * radius, radius, positive_part) / weight).upper())
    # In the exterior every positive term y^n exp(-c u^2 2d y^2) decreases.
    assert 200 * (3 * u.lower()**2 * 2 * d / 8) > 5
    exterior = flat.base.enclose(flat.EXTERIOR_FLOOR)
    radius = scale * 10
    return max(bound, (loss_curvature(u * radius, radius, positive_part) / exterior).upper())


# Uniform squared operator norm bounds for radial harmonics 0 through 5.
RADIAL_BOUNDS = tuple(map(Q, ("1.78", "1.41", "1.28", "1.01", "0.65", "0.26")))
JOINED_HEAD_BOUND = Q("5.83")


def laguerre(j,k,t):
    return sum((arb((-1)**i*comb(j+k,j-i))/factorial(i)*t**i
                    for i in range(j+1)),arb_poly([0]))


def polynomial_rows(d,k):
    degree = [m for m in range(1,6) if m >= k and (m-k)%2==0]
    t = arb_poly([0,0,d])
    j = [(m-k)//2 for m in degree]
    row = [laguerre(b,k,t)*(arb(factorial(b))/factorial(b+k)).sqrt() for b in j]
    common = t**k
    if not k:
        row.append(arb_poly([1]))
    pairs=[(i,j,common*a*b) for i,a in enumerate(row) for j,b in enumerate(row) if i<=j]
    return degree,pairs


def gram_integrals(data,panels):
    d,kappa,row = data
    families=[polynomial_rows(d,k) for k in range(6)]
    basis=[(k,i,j,p) for k,(_,pairs) in enumerate(families) for i,j,p in pairs]
    out={}
    rhs={}
    for k,i,j,p in basis:
        result=arb(0)
        for power, coeff in enumerate(p.coeffs()):
            order=1+arb(power)/2
            result+=coeff*(100*d).gamma_upper(order)/d**(order-1)
        rhs[k,i,j]=result/head.flat.base.enclose(head.flat.EXTERIOR_FLOOR)
        out[k,i,j]=arb(0)
    h=arb(10)/panels
    # The radial Jacobian cancels the leading y of the core row.
    for p in range(panels):
        lo=p*h
        hi=(p+1)*h
        x=lo.union(hi)
        weight=8*d*((kappa-d)*x**2).exp()/row(x)
        assert weight>0
        for k,i,j,poly in basis:
            out[k,i,j]+=h*weight*poly(x)
    for k,i,j,_ in basis:
        out[k,i,j]+=rhs[k,i,j]
        out[k,j,i]=out[k,i,j]
    # Remove the ordinary balance representer of the radial harmonic.
    balanced_count=len(families[0][0])
    for i in range(balanced_count):
        for j in range(balanced_count):
            out[0,i,j]-=out[0,i,balanced_count]*out[0,j,balanced_count]/out[0,balanced_count,balanced_count]
    return [family[0] for family in families],out


def certify_blocks(data, u, v, panels):
    degree,G=gram_integrals(data,panels)
    for i in range(8):
        t=(u+i*(v-u)/8).union(u+(i+1)*(v-u)/8)
        adverse=[max(arb(0),(m*t**(m-2)*(1+t*t)**(-arb(m)/2-2)*
                              (3*t*t+1-m)).upper()).sqrt() for m in range(1,6)]
        # Each fixed positive diagonal dominates the true curvature weights.
        for k,ms in enumerate(degree):
            matrix=[[(enclose(RADIAL_BOUNDS[k]) if a==b else arb(0))
                     -G[k,a,b]*adverse[m-1]*adverse[n-1]
                     for b,n in enumerate(ms)] for a,m in enumerate(ms)]
            for j in range(len(ms)):
                pivot=matrix[j][j]
                if not pivot>0:
                    raise ValueError(f"No positive radial pivot in harmonic {k}, step {i}, entry {j}: {pivot}")
                for a in range(j+1,len(ms)):
                    for b in range(j+1,len(ms)):
                        matrix[a][b]-=matrix[a][j]*matrix[j][b]/pivot


def check_joint_ratio():
    angles=[k*arb.pi() for k in range(1,6)]
    centers=[(a/3).sin() for a in angles]
    price=[2*enclose(K) for K in RADIAL_BOUNDS[1:]]
    remaining=enclose(JOINED_HEAD_BOUND-RADIAL_BOUNDS[0])
    epsilon=arb(1)/1000
    assert sum(w*(abs((a/3).cos())+a*epsilon)**2
               for w,a in zip(price,angles,strict=True))<remaining

    def widths(t,y):
        return [t,(1-t)/2-y,(1-t)/2+y]

    def value(p):
        transfer = ([((a*x).sin()-c)/a for x in p]
                    for a,c in zip(angles,centers,strict=True))
        penalty = sum(w*sum(d*d for d in values)
                      for w,values in zip(price,transfer,strict=True))
        return remaining*sum((x-arb(1)/3)*(x-arb(1)/3) for x in p)-penalty

    def gradient(p):
        vals=[2*(remaining*(x-arb(1)/3)-sum(w*((a*x).sin()-c)*(a*x).cos()/a
                                            for w,a,c in zip(price,angles,centers,strict=True)))
              for x in p]
        return vals[0]-(vals[1]+vals[2])/2,vals[2]-vals[1]

    boxes=[(Q(0),Q(1,3),Q(0),Q(1,2))]
    visited=0
    while boxes:
        t0,t1,y0,y1=boxes.pop()
        visited+=1
        if 3*t0+2*y0>1:
            continue
        t1=min(t1,(1-2*y0)/3)
        y1=min(y1,(1-3*t0)/2)
        p=widths(enclose(t0).union(enclose(t1)),enclose(y0).union(enclose(y1)))
        if all(abs(x-arb(1)/3)<=epsilon for x in p) or value(p)>0:
            continue
        pt=widths(enclose((t0+t1)/2),enclose((y0+y1)/2))
        dt,dy=gradient(p)
        if value(pt)>enclose(t1-t0)*abs(dt)/2+enclose(y1-y0)*abs(dy)/2:
            continue
        if visited>1_000_000 or max(t1-t0,y1-y0)<Q(1,2**25):
            raise ValueError(f"Unverified joint angular ratio {t0,t1,y0,y1}")
        if t1-t0>=y1-y0:
            t=(t0+t1)/2
            boxes.extend(((t0,t,y0,y1),(t,t1,y0,y1)))
        else:
            y=(y0+y1)/2
            boxes.extend(((t0,t1,y0,y),(t0,t1,y,y1)))
    print("Joint angular ratio verified:",visited,flush=True)



def main():
    ctx.prec=128
    for harmonic in (1,2,4,5):
        print(f"Harmonic {harmonic}, gain {RATIOS[harmonic]}, boxes {certify_ratio(harmonic)}",
              flush=True)
    lo,hi=Q(31,40),Q(39,50)
    r,s=map(head.flat.base.enclose,(lo,hi))
    u,v=r/(1-r*r).sqrt(),s/(1-s*s).sqrt()
    if not (10*r>7 and 3*v*v<5 and flat.flat_row_lower(arb(7))>
            flat.base.enclose(flat.EXTERIOR_FLOOR)):
        raise ValueError('The flat row or the nonnegative high-degree curvature failed')
    k=arb(0)
    with patch.object(head,"hermite_heads",polar_heads):
        for endpoint in (lo,hi):
            data=head.initial_row_data(endpoint,endpoint)
            projected=head.head_norms(data,5,panels=1400)
            for i in range(4):
                t=(u+i*(v-u)/4).union(u+(i+1)*(v-u)/4)
                value=row_loss_cap(data,t,2000)
                for m,radius in enumerate(projected,1):
                    curvature=m*t**(m-2)*(1+t*t)**(-arb(m)/2-2)*(3*t*t+1-m)
                    value+=max(arb(0),curvature.upper())*radius
                k=max(k,value.upper())
    chord=(k*(v-u)**2/8).upper()
    print("Combined upper curvature",k,"quarter chord coefficient",chord)
    req=(2*chord.sqrt()-(arb(1)/500).sqrt())**2
    print("Upper endpoint reserve larger than",req)
    allowance=((arb(1)/500).sqrt()+(arb(1)/4000).sqrt())**2
    if not (k<arb(17289)/1000 and chord<arb("0.000873458881") and 4*chord<allowance):
        raise ValueError("The target endpoint reserves do not give the strict chord comparison")
    print("Sufficient endpoint reserves", "1/500", "1/4000")

    check_joint_ratio()
    loss = arb(0)
    for endpoint in (lo, hi):
        data = head.initial_row_data(endpoint, endpoint)
        certify_blocks(data, u, v, 10_000)
        for j in range(8):
            t = (u+j*(v-u)/8).union(u+(j+1)*(v-u)/8)
            loss = max(loss, row_loss_cap(data, t, 3000, Q(9,32)))
    joint_curvature = loss + enclose(JOINED_HEAD_BOUND)
    joint_chord = joint_curvature*(v-u)**2/8
    joint_allowance = ((arb(1)/500).sqrt()+(arb(1)/100_000).sqrt())**2
    if not (joint_curvature < arb(441)/50 and joint_chord < arb(223)/500_000
            and 4*joint_chord < joint_allowance):
        raise ValueError("The proved endpoint reserves did not cover the full chord")
    print("Joint curvature", joint_curvature, "quarter chord", joint_chord)
    print("Full join verified with endpoint reserves 1/500 and 1/100000.")

if __name__=="__main__":
    main()
