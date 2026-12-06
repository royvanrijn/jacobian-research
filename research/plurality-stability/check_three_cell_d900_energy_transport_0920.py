
"""Check the joint energy and transport comparison on a finite Hermite head."""
import json
import sys
from pathlib import Path
from fractions import Fraction as Q
from flint import acb, arb, ctx
from check_three_cell_d900_transport_winner_tube_0920 import degree_weights, exact_coeffs, norm_sq, profile, real
from check_three_cell_radial_purity_extension import simplex
from check_three_cell_d900_joint_moment_0920 import directions

N = 17
M = 256
CENTER = Q(23,25)
LOW,HIGH = CENTER-Q("1e-8"),CENTER+Q("1e-8")
TOL = real(Q("1e-6"))
WX,WY = real(Q(9,10)),real(Q(219,500))
WN = (WX**2+WY**2).sqrt()

def radial_energy(rows):
    edge = [Q(1),*(s for s,_,_ in rows)]
    m=[a-b for a,b in zip(edge[:-1],edge[1:],strict=True)]
    profiles = [widths for _,widths,_ in rows]
    exact_norm=sum(u*sum(x*x for x in p)for u,p in zip(m,profiles,strict=True))
    t=[-real(e).log()for e in edge[:-1]]
    older=[arb(1)for _ in t]
    previous=[1-s for s in t]
    vector=[[real(Q(1,3))]*3]
    for j in range(1,M//2+1):
        if j>1:
            newer=[((2*j-1-s)*l-(j-1)*k)/j for s,l,k in zip(t,previous,older,strict=True)]
            older,previous=previous,newer
        primitive=[real(u)*(a-b) for u,a,b in zip(edge[:-1],older,previous,strict=True)] + [arb(0)]
        delta=[b-a for a,b in zip(primitive[:-1],primitive[1:],strict=True)]
        vector.append([(-1)**j*sum(d*real(q[i])for d,q in zip(delta,profiles,strict=True))for i in range(3)])
    return real(exact_norm),vector

def weighted_radial(vec,r):
    ww=[sum(z*z for z in v)for v in vec]
    indexed=[(2*j,w)for j,w in enumerate(ww)]
    return ww, sum(r**m*w for m,w in indexed if m>N)

def raising_w(block):
    m=len(block)-1
    out=[[acb(0) for i in range(3)] for p in range(m+2)]
    for p,row in enumerate(block):
        a,b=[acb(0,m-2*p)*(arb(j)/2).sqrt() for j in (m-p+1,p+1)]
        for i,z in enumerate(row):
            out[p][i]+=a*acb(WX,WY)*z
            out[p+1][i]+=b*acb(WX,-WY)*z
    return out

def head_pairing(a,b):
    return sum((x.conjugate()*y).real for u,v in zip(a,b,strict=True)for x,y in zip(u,v,strict=True))

def sqnorm(block):
    return sum(norm_sq(z)for row in block for z in row)

def main(path):
    ctx.prec=512
    rows=profile(json.loads(path.read_text()))
    h=exact_coeffs(rows,N)
    wh=degree_weights(h)
    D,R=radial_energy(rows)
    ww,_=weighted_radial(R,real(CENTER))
    E=1-sum(wh)-D+sum(ww[:N//2+1])
    print("reference angular tail mass",float(E.mid()),flush=True)
    c=real(CENTER)
    rad_sum=sum(c**(2*m)*w for m,w in enumerate(ww)if 2*m>N)
    rad_tail=D-sum(ww)
    assert rad_tail>0
    base=sum(c**m*w for m,w in enumerate(wh))+rad_sum
    slack_lo=(base+E*c**(N+1)-simplex(c)).lower()
    slack_hi=(base+c**(M+1)*rad_tail+E*c**(N+2)-simplex(c)).upper()
    assert slack_lo>real("4.9e-7") and slack_hi<real("-.001")
    print("degree-18 excess lower bound",float(slack_lo),
          "degree-19 excess upper bound",float(slack_hi),flush=True)

    # Diameter of the witness region in the fixed polarization frame.
    r=real(LOW).union(real(HIGH))
    rad_sum=sum(r**(2*m)*w for m,w in enumerate(ww)if 2*m>N)
    base=sum(r**m*w for m,w in enumerate(wh))+rad_sum
    Rplus=sum(ww[(N+1)//2+1:])
    Eplus=1-sum(wh)-sum(ww[N//2+1:])+4*TOL
    diff=base + 4*TOL + r**(N+1)*Eplus-simplex(r)
    Fplus=(diff/(r**(N+1)*(1-r))).upper()
    assert 0<Fplus<real(".001411") and Fplus<Eplus
    print("tube energy slack upper bound",float(diff.upper()),
          "mass outside first omitted angular degree upper bound",float(Fplus),flush=True)

    cs=[(1-r)*r**m for m in range(M+2)]
    blo=[WN*m*arb(m+1).sqrt() for m in range(M+2)]
    cb=[a*b for a,b in zip(cs,blo,strict=True)]
    assert real(HIGH)**2*(M+2)*(M+3)<(M+1)**2
    Ah=[raising_w(x) for x in h]
    mp1=sum(cs[m]*head_pairing(h[m+1],Ah[m]) for m in range(1,N))
    mp1 +=cs[N]*sum(a*b.real for a,b in zip(R[(N+1)//2],Ah[N][(N+1)//2],strict=True))
    H=mp1-2*TOL*(max(z.upper()for z in cb[:N])+cb[N])
    An=[u if j!=(N+1)//2 else [acb(0)]*3 for j,u in enumerate(Ah[N])]
    boundary=cs[N]*(sqnorm(An).sqrt()+blo[N]*TOL)*Eplus.sqrt()
    A=cb[N+1].upper()
    B=max(z.upper()for z in cb[N+2:])
    angular=(Fplus*(A*A*Eplus+max(arb(0),(B*B-A*A).upper())*Fplus)).sqrt()
    D1=max((cs[m]*WN*(arb(m+1)/2).sqrt()).upper()for m in range(N+2,M+2))
    radial=D1*((Rplus+2*TOL+Fplus)*Fplus).sqrt()
    gap=H-boundary-angular-radial
    print("MP1 known lower bound",float(H.lower()),
          "boundary upper bound",float(boundary.upper()),
          "angular upper bound",float(angular.upper()),
          "radial upper bound",float(radial.upper()),
          "final margin lower bound",float(gap.lower()),flush=True)
    assert gap>real(".0117")

    pairs=[]
    for d in directions():
        vals=[sum((-1)**m*real(w)*R[m][i]for m,w in enumerate(d,1))for i in range(3)]
        pairs.append(vals)
    assert real(".08704") < pairs[0][0] < real(".08705")
    assert real(".13056") < -pairs[0][2] < real(".13057")
    print("physical probe vectors",
          [[float(x.mid()) for x in row] for row in pairs],flush=True)
if __name__=="__main__":
    main(Path(sys.argv[1])if len(sys.argv)>1 else Path(__file__).with_name("three_cell_d900_energy_transport_0920.json"))
