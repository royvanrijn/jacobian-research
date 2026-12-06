'''Directed adaptive radial row on the complete .920 pilot fibre box.'''
from pathlib import Path
import argparse
import json
import lzma
from fractions import Fraction as Q
from itertools import product
from flint import arb,arb_mat,ctx
from check_three_cell_d900_joint_moment_0920 import directions,affine
from check_three_cell_radial_angular_price_band import END,SCALE
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_radial_angular_prices import enclose,positive_pivots
from check_three_cell_radial_residual_price import RadialCompletion,laguerre_values
from check_three_cell_sharp_angular_diagonal import sharp_gram,sharp_rows

R=Q('.92')
CAP=Q(1559657,5000000000)
N=64
SOURCE=Path(__file__).resolve().with_name('three_cell_d900_adaptive_pilot_price_0920.json.xz')
HEAD=(Q('.21199234'),Q('.10773286'),Q('.10084553'),Q('.05239765'))
RADII=tuple(map(Q,('.0039','.0017','.005','.005')))
INTERCEPT=Q('.82985343')


def weighted_rows(rows,schedule,offset):
    out=[]
    for a,b,w,near in rows:
        for (c,v),(d,_) in zip(schedule,(*schedule[1:],(None,None)),strict=True):
            left=max(a,c)
            if b is None:right=d
            elif d is None:right=b
            else:right=min(b,d)
            if right is None or left<right:
                out.append((left,right,w*enclose(v-offset),near))
    assert out[0][0]==0 and out[-1][1] is None
    assert all(a[1]==b[0]for a,b in zip(out,out[1:]))
    return out


def radial_completion(data):
    ctx.prec=950
    edges=tuple(map(Q,data["survival_edges"]))
    schedule=tuple(tuple(map(Q,row)) for row in data["row_schedule"])
    price=data["price"]
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    assert schedule[0][0]==0 and all(CAP<c<1 for _,c in schedule)
    assert all(a<b for (a,_),(b,_) in zip(schedule,schedule[1:]))
    g=tuple(tuple(map(Q,row)) for row in data["radial_template"])
    assert len(g)==len(edges)-1 and g[-1]==(0,0,0)
    assert all(len(vector)==3 for vector in g)
    eta=tuple(tuple(row) for row in price["eta"])
    assert len(eta)==2 and all(len(row)==3 for row in eta)
    assert all(type(x) is int for row in eta for x in row)
    price["eta"]=eta
    theta=((Q(10),Q(0)),(Q(0),Q(10)))
    assert all(sum(a)==0 for a in g)
    assert all(sum((a-b)*row[i]for a,b,row in zip(edges[:-1],edges[1:],g,strict=True))==0 for i in range(3))
    coeff=directions()
    t=[-enclose(e).log()for e in edges[:-1]]
    assert t[-1]<enclose(END)
    L=[laguerre_values(a,N)for a in t]
    E=[tuple(enclose(e)*(Ls[j-1]-Ls[j])for j in range(1,N+1))for e,Ls in zip(edges[:-1],L,strict=True)]
    E.append((arb(0),)*N)
    moments=[[sum(enclose(w[i])*(E[b+1][j]-E[b][j])for b,w in enumerate(g))for j in range(N)]for i in range(3)]
    p=[[sum(enclose(q)*x for q,x in zip(col,b,strict=True))for col in coeff]for b in moments]
    rows=sharp_rows(R,True)
    _,tail=sharp_gram(rows,R,N)
    assert tail<enclose(CAP)
    rows=weighted_rows(rows,schedule,CAP)
    G,_=sharp_gram(rows,R,N)
    B=arb_mat([[enclose(col[j]/R**(j+1))for col in coeff]for j in range(N)])
    I=arb_mat([[int(i==j)for j in range(N)]for i in range(N)])
    pivot=positive_pivots(G.inv()-I+10*B*B.transpose())
    assert pivot>arb(".66")
    print("Continuum adaptive inverse-Gram pivot",pivot.lower().str(10),flush=True)
    smaller=positive_pivots(G.inv()-I+3*B*B.transpose())
    assert smaller>arb(".54")
    print("Transported inverse-Gram pivot at penalty 3",smaller.lower().str(10),flush=True)
    Tp=[[sum(enclose(v)*z for v,z in zip(row,b,strict=True)) for row in theta]for b in p]
    radial=sum(sum(enclose(R**(2*j))*b[j-1]**2 for j in range(1,N+1))for b in moments)
    fixed_cost=-radial+sum(sum(x*y for x,y in zip(a,b,strict=True))for a,b in zip(p,Tp,strict=True))
    for j in range(len(t)-1):
        sq=sum(u*u for u in g[j])
        if not sq:continue
        for lo,hi,d,near in rows:
            a=max(t[j].lower(),enclose(lo).lower())
            b=min(t[j+1].upper(),enclose(hi).upper()) if hi is not None else t[j+1].upper()
            if a>=b:continue
            mass=a.gamma_upper(arb(3)/2)-b.gamma_upper(arb(3)/2) if near else (-a).exp()-(-b).exp()
            fixed_cost+=mass*d*enclose(sq)
    den=2**64
    U,err=[],[]
    for i,b in enumerate(moments):
        A=[]
        for k in range(N):
            tprice=sum(enclose(Q(price['eta'][j][i],SCALE)*col[k])+2*enclose(col[k])*p0
                       for j,(col,p0) in enumerate(zip(coeff,Tp[i],strict=True)))
            a=tprice-2*enclose(R**(2*(k+1)))*b[k]
            z=int((a.mid()*den).floor().unique_fmpz())
            A.append(z);err.append(a-enclose(Q(z,den)))
        U.append(tuple(A))
    delta=(arb(2)/3*sum(abs(e).upper()**2 for e in err)).sqrt().upper()
    comp=RadialCompletion((R,Q(1),coeff,schedule,edges,tuple(price['eta'])),tuple(U),den,g,CAP,fixed_cost,delta)
    return price,theta,schedule,edges,comp,tuple(zip(*p,strict=True))



def pilot_head():
    '''Check the input's labelled probes and an exactly balanced realization.'''
    source=Path(__file__).with_name("three_cell_joint_polar_interpolation_pilot.json")
    data=json.loads(source.read_text(),parse_float=Q)
    edges=list(map(Q,data["survival_edges"]))
    masses=[a-b for a,b in zip(edges,edges[1:])]
    assert edges[0]==1 and edges[-1]==0 and all(m>0 for m in masses)
    raw=[list(map(Q,row)) for row in data["widths"]]
    assert len(raw)==len(masses) and all(min(row)>0 and len(row)==3 for row in raw)
    # Normalize each ring, then correct the three quotas in one interior ring.
    balanced=[[v/sum(row) for v in row] for row in raw]
    anchor=next(k for k,(m,row) in enumerate(zip(masses,balanced,strict=True))
                if m>Q(".005") and min(row)>Q(".05"))
    for i in range(3):
        mass=sum(m*row[i] for m,row in zip(masses,balanced,strict=True))
        balanced[anchor][i]+=(Q(1,3)-mass)/masses[anchor]
    assert all(min(row)>=0 and sum(row)==1 for row in balanced)
    assert all(sum(m*row[i] for m,row in zip(masses,balanced,strict=True))==Q(1,3)
               for i in range(3))
    ctx.prec=300
    coeff=directions()
    ends=[laguerre_values(-enclose(e).log(),N) for e in edges[:-1]]
    integrals=[[enclose(e)*(l[j]-l[j+1]) for j in range(N)]
               for e,l in zip(edges[:-1],ends,strict=True)]
    integrals.append([arb(0)]*N)
    weights=[[sum(enclose(v)*(b-a) for v,a,b in zip(row,lo,hi,strict=True))
              for lo,hi in zip(integrals,integrals[1:])] for row in coeff]
    for widths in (raw,balanced):
        head=[sign*sum(w*enclose(row[i]) for w,row in zip(weight,widths,strict=True))
              for weight in weights for sign,i in ((1,0),(-1,2))]
        assert all(abs(q-enclose(t))<arb(".000001") for t,q in zip(HEAD,head,strict=True))
    print("Both the input and the balanced pilot head lie within 10^-6 of the declared center",
          flush=True)


def transport_check(price,template_head,old_center):
    '''Replay the exact smaller-penalty transfer of the same primal template.'''
    eta=tuple(tuple(enclose(Q(v,SCALE)) for v in row) for row in price["eta"])

    def pressure(beta):
        old=enclose(INTERCEPT)+sum(a*b+10*b*b for row,vec in zip(eta,beta,strict=True)
                                 for a,b in zip(row,vec,strict=True))
        return old-7*sum((a-b)**2 for row,vec in zip(template_head,beta,strict=True)
                         for a,b in zip(row,vec,strict=True))

    box=tuple(tuple(map(Q,row)) for row in (
        (".208",".222"),(".106",".114"),(".093",".108"),(".045",".061"),
    ))
    def vectors(x1,y1,x2,y2):
        return ((x1,y1-x1,-y1),(x2,y2-x2,-y2))
    reserve=-max(pressure(vectors(*map(enclose,corner))).upper()
                 for corner in product(*box))
    assert reserve>arb(".00089848")
    print("Larger transported box deficit at .920",reserve.lower().str(10),flush=True)

    # The entire negative sublevel remains an explicit ball in the two
    # zero-sum label planes. Center the adjusted linear price in each plane.
    tilt=[tuple(a+14*b for a,b in zip(row,v,strict=True))
          for row,v in zip(eta,template_head,strict=True)]
    center=[tuple((sum(row)/3-v)/6 for v in row) for row in tilt]
    minimum=(enclose(INTERCEPT)-7*sum(v*v for row in template_head for v in row)
             -3*sum(v*v for row in center for v in row))
    square_radius=(-arb(".000300")-minimum)/3
    assert square_radius>arb(".03131")**2
    print("Transported .000300-reserve sublevel radius",square_radius.sqrt().lower().str(10),
          flush=True)

    # The outside-ball trial is measured from the exact published width-law
    # data; the shortened head in its lookup key is not used as input.
    from check_three_cell_d900_width_hulls_0920 import physical
    name="0.2220_0.1110_0.1140_0.0630"
    law=json.loads(Path(__file__).with_name("three_cell_d900_width_hulls_0920.json").read_text())
    rows=[(Q(a),Q(b),tuple(map(Q,v)),tuple(map(Q,w))) for a,b,v,w in law["anchors"][name]]
    assert rows[0][0]==0 and rows[-1][1]==1 and all(a<b for a,b,_,_ in rows)
    assert all(r[1]==s[0] for r,s in zip(rows,rows[1:]))
    assert all(min(vec)>=0 and sum(vec)==1 for _,_,v,w in rows for vec in (v,w))
    assert all(sum((b-a)*(v[i]+w[i])/2 for a,b,v,w in rows)==Q(1,3) for i in range(3))
    x,z,y,w=physical(rows)
    assert arb(".208")<x<arb(".229") and arb(".106")<x+z<arb(".125")
    beta=((x,z,-x-z),(y,w,-y-w))
    old_distance=sum((a-enclose(b))**2 for row,v in zip(beta,old_center,strict=True)
                     for a,b in zip(row,v,strict=True))
    assert old_distance>arb(".02177")**2
    assert pressure(beta)<-arb(".00142")
    print("Exact outside-ball scout deficit and old-centered distance",
          (-pressure(beta)).lower().str(10),old_distance.sqrt().lower().str(10),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=SOURCE)
    parser.add_argument("--gram-only",action="store_true")
    args=parser.parse_args()
    with lzma.open(args.input,"rt") as source:
        data=json.load(source)
    price,theta,schedule,edges,comp,template_head=radial_completion(data)
    if args.gram_only:
        return
    first_bounds=((Q(".208"),Q(".229")),(Q(".106"),Q(".125")))
    assert all(a+d<x<b-d for (a,b),x,d in zip(first_bounds,HEAD[:2],RADII[:2],strict=True))
    vertices=[]
    for x1,y1,x2,y2 in product(*[(x-d,x+d) for x,d in zip(HEAD,RADII,strict=True)]):
        vertices.append(((x1,y1-x1,-y1),(x2,y2-x2,-y2)))
    paid=affine(vertices,price,theta)
    levels=tuple(data["resolution"])
    assert levels==(252,480,198,186,18)
    _,upper=certify_price((R,R,edges,0,price,schedule,Q(1),True,True,(Q(1),directions()),levels),
                          radial_residual=comp)
    assert upper<INTERCEPT
    deficit=-INTERCEPT-paid
    assert deficit>Q(".00045")
    print("Whole fibre-box aligned deficit at .920",float(deficit),flush=True)
    center=[]
    for row in price["eta"]:
        average=Q(sum(row),3)
        center.append(tuple((average-v)/Q(20*SCALE) for v in row))
    # Completing the square on the zero-sum label plane.
    radius=Q(".016")
    ball_deficit=10*sum(v*v for row in center for v in row)-INTERCEPT-10*radius**2
    assert ball_deficit>Q(".00045")
    assert sum((u-v)**2 for row,ref in zip(
               ((HEAD[0],HEAD[1]-HEAD[0],-HEAD[1]),(HEAD[2],HEAD[3]-HEAD[2],-HEAD[3])),
               center,strict=True) for u,v in zip(row,ref,strict=True))<Q(".015")**2
    print("Complete head ball of radius .016, aligned deficit at .920",float(ball_deficit),flush=True)
    transport_check(price,template_head,center)
    from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
    surplus=verify_d900_piecewise_chord(Q(".000607"),Q(".000300"))
    assert surplus>Q(".000010777")
    print("Same-profile chord surplus on [.892,.920]",float(surplus),flush=True)
    pilot_head()


if __name__=="__main__":
    main()
