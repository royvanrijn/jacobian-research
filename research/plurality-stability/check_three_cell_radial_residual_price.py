"""Directed completion of the balanced radial Gram residual."""
from dataclasses import dataclass
from fractions import Fraction as Q

from flint import arb,ctx

from check_three_cell_radial_angular_price_band import END,SCALE
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_angular_probe_transition import probe_vector,verify_annular_gram
from check_three_cell_sharp_angular_diagonal import sharp_rows


@dataclass(frozen=True)
class RadialCompletion:
    scope: tuple
    directions: tuple
    denominator: int
    template: tuple
    tail: Q
    fixed_cost: arb
    coefficient_error: arb


def laguerre_values(t,degree):
    out=[arb(1),1-t]
    for j in range(1,degree):
        out.append(((2*j+1-t)*out[j]-j*out[j-1])/(j+1))
    return out

def radial_completion(rate,ref,direction,schedule,edges,price,tau,tail,g):
    """Verify a radial row and build the exact balanced test adjustment."""
    ctx.prec=350
    assert 0<ref<1 and 0<tau<1
    assert len(direction)>0 and all(type(v) is int for v in direction)
    assert edges[0]==1 and edges[-1]==0 and all(x>y for x,y in zip(edges,edges[1:]))
    assert schedule[0][0]==0 and all(0<tail<c<1 for _,c in schedule)
    assert all(a<b for (a,_),(b,_) in zip(schedule,schedule[1:]))
    vec=probe_vector(direction,len(direction),rate,ref)
    pivot=verify_annular_gram(rate,len(direction),vec,tau,schedule,tail,True)

    N=len(direction)
    assert len(g)==len(edges)-1 and len(g[-1])==3 and all(x==0 for x in g[-1])
    assert -enclose(edges[-2]).log() < enclose(END)
    assert all(len(node)==3 and all(type(x) is Q for x in node) for node in g)
    mass=tuple(a-b for a,b in zip(edges,edges[1:]))
    assert all(sum(a*b for a,b in zip(mass,column,strict=True))==0
               for column in zip(*g,strict=True))
    t=tuple(-enclose(e).log() for e in edges[:-1])
    # Primitive of e^-t L_j(t), using the ordinary Laguerre normalization.
    L=[laguerre_values(a,N) for a in t]
    E=[tuple(enclose(e)*(Ls[j-1]-Ls[j]) for j in range(1,N+1))
       for e,Ls in zip(edges[:-1],L,strict=True)]
    E.append((arb(0),)*N)
    moments=[[sum(enclose(w[i])*(E[b+1][j]-E[b][j]) for b,w in enumerate(g))
              for j in range(N)] for i in range(3)]
    modes=[Q(v,SCALE)*ref**j for j,v in enumerate(direction,1)]
    probe=[sum(enclose(a)*b for a,b in zip(modes,s,strict=True)) for s in moments]
    radial=[sum(enclose(rate**(2*j))*s[j-1]**2 for j in range(1,N+1))
            for s in moments]
    penalty=0
    sharp=sharp_rows(rate,True)
    # Integrate the positive multiplication part using outer bounds on
    # every intersection. Length-zero or ambiguous intersections only
    # produce an overestimate.
    for j in range(len(t)-1):
        sq=sum(u*u for u in g[j])
        if sq==0: continue
        physical=(t[j].lower(),t[j+1].upper())
        for lo,hi,c,near in sharp:
            ta=max(physical[0],enclose(lo).lower())
            tb=min(physical[1],enclose(hi).upper()) if hi is not None else physical[1]
            if not ta<tb: continue
            for k,(a0,d0) in enumerate(schedule):
                a=max(ta,enclose(a0).lower())
                b=min(tb,enclose(schedule[k+1][0]).upper()) if k+1<len(schedule) else tb
                if not a<b: continue
                m=a.gamma_upper(arb(3)/2)-b.gamma_upper(arb(3)/2) if near else (-a).exp()-(-b).exp()
                penalty+=m*c*enclose((d0-tail)*sq)
    penalty+=-sum(radial)+enclose(tau)*sum(x*x for x in probe)
    denominator=2**64
    errors=[]
    dirs=[]
    for i in range(3):
        vec=[]
        for j,c in enumerate(modes,1):
            # The linear price inside the support is eta*phi - 2 K_head g.
            q=enclose(rate**(2*j))*moments[i][j-1] - enclose(tau*c)*probe[i]
            w=enclose(Q(price["eta"][i],SCALE)*c) - 2*q
            coeff=int((w.mid()*denominator).floor().unique_fmpz())
            v=enclose(Q(coeff,denominator))
            vec.append(coeff)
            errors.append(w-v)
        dirs.append(tuple(vec))
    err=(arb(2)/3 * sum(abs(e).upper()**2 for e in errors)).sqrt().upper()
    scope = rate, ref, tuple(direction), tuple(schedule), tuple(edges), tuple(price["eta"])
    return RadialCompletion(scope,tuple(dirs),denominator,g,tail,penalty,err),pivot
