"""Directed two-probe residual price on an exact joint .920 moment region."""
import argparse
import json
from fractions import Fraction as Q
from pathlib import Path
from flint import arb,arb_mat,ctx
from check_three_cell_radial_angular_price_band import END,SCALE
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_radial_angular_prices import enclose,positive_pivots
from check_three_cell_radial_residual_price import RadialCompletion,laguerre_values
from check_three_cell_sharp_angular_diagonal import sharp_gram,sharp_rows

P=Path(__file__).resolve().parent
R=Q(".92")
N=64
DATA=P/"three_cell_d900_joint_moment_0920.json"

def directions():
    base=P
    J=json.loads((base/"three_cell_sharp_angular_diagonal.json").read_text())["point_rank_one"]
    d1=next(v["direction"]for v in J if Q(v["rate"])==Q(".90"))
    d2=json.loads((base/"three_cell_wide_radial_rank.json").read_text())[0]["probes"][1][1]
    d1+= [0]*(N-len(d1))
    return (tuple(Q(v,2**24)*Q(".90")**j for j,v in enumerate(d1,1)),
            tuple(Q(v,2**24)*R**j for j,v in enumerate(d2,1)))

def complete(rate,coeff,rows,price,theta,schedule,edges,g,cap):
    ctx.prec=780
    c=schedule[0][1]
    G,tail=sharp_gram(rows,rate,N)
    assert tail<enclose(cap)<enclose(c)
    B=arb_mat([[enclose(col[j]/rate**(j+1))for col in coeff]for j in range(N)])
    T=arb_mat([[enclose(q)for q in row]for row in theta])
    I=arb_mat([[int(i==j)for j in range(N)]for i in range(N)])
    positive_pivots(T)
    pivot=positive_pivots(enclose(c-cap)*G.inv()-I+B*T*B.transpose())
    print("continuum inverse-Gram pivot",float(pivot),flush=True)
    t=[-enclose(e).log()for e in edges[:-1]]
    assert t[-1]<enclose(END) and tuple(g[-1])==(0,0,0)
    L=[laguerre_values(a,N)for a in t]
    E=[tuple(enclose(e)*(Ls[j-1]-Ls[j])for j in range(1,N+1))
       for e,Ls in zip(edges[:-1],L,strict=True)]
    E.append((arb(0),)*N)
    moments=[[sum(enclose(w[i])*(E[b+1][j]-E[b][j])for b,w in enumerate(g))
              for j in range(N)]for i in range(3)]
    p=[[sum(enclose(q)*x for q,x in zip(col,b,strict=True))for col in coeff]
        for b in moments]
    Tp=[[sum(enclose(v)*z for v,z in zip(row,b,strict=True)) for row in theta]for b in p]
    radial=sum(sum(enclose(rate**(2*j))*b[j-1]**2 for j in range(1,N+1))
               for b in moments)
    fixed_cost=-radial+sum(sum(x*y for x,y in zip(a,b,strict=True))for a,b in zip(p,Tp,strict=True))
    for j in range(len(t)-1):
        sq=sum(u*u for u in g[j])
        for lo,hi,d,near in rows:
            a=max(t[j].lower(),enclose(lo).lower())
            b=min(t[j+1].upper(),enclose(hi).upper()) if hi is not None else t[j+1].upper()
            if a>=b:
                continue
            mass=a.gamma_upper(arb(3)/2)-b.gamma_upper(arb(3)/2) if near else (-a).exp()-(-b).exp()
            fixed_cost+=mass*d*enclose((c-cap)*sq)
    den=2**64
    U,err=[],[]
    for i,b in enumerate(moments):
        A=[]
        for k in range(N):
            tprice=sum(enclose(Q(price["eta"][j][i],SCALE)*col[k])
                       +2*enclose(col[k])*p0
                       for j,(col,p0) in enumerate(zip(coeff,Tp[i],strict=True)))
            a=tprice-2*enclose(rate**(2*(k+1)))*b[k]
            z=int((a.mid()*den).floor().unique_fmpz())
            A.append(z)
            err.append(a-enclose(Q(z,den)))
        U.append(tuple(A))
    delta=(arb(2)/3*sum(abs(e).upper()**2 for e in err)).sqrt().upper()
    return RadialCompletion((rate,Q(1),coeff,schedule,edges,tuple(price["eta"])),
                           tuple(U),den,g,cap,fixed_cost,delta)

def affine(vertices,price,theta):
    def lp(B):
        lin=sum(Q(a,SCALE)*b for u,v in zip(price["eta"],B,strict=True)
                for a,b in zip(u,v,strict=True))
        quad=sum(ta*sum(x*y for x,y in zip(B[i],B[j],strict=True))
                 for i,v in enumerate(theta)for j,ta in enumerate(v))
        return lin+quad
    return max(map(lp,vertices))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=DATA)
    args=parser.parse_args()
    data=json.loads(args.input.read_text())
    assert Q(data["rate"])==R and Q(data["c"])==Q(".8")
    price=data["price"]
    assert len(price["eta"])==2 and all(len(row)==3 for row in price["eta"])
    edges=tuple(map(Q,data["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    g=tuple(tuple(map(Q,u))for u in data["template"])
    assert len(g)==len(edges)-1 and all(len(q)==3 for q in g) and g[-1]==(0,0,0)
    masses=[a-b for a,b in zip(edges,edges[1:])]
    assert all(sum(x*y for x,y in zip(masses,col,strict=True))==0
               for col in zip(*g,strict=True))
    coeff=directions()
    schedule=((Q(0),Q(data["c"])),)
    ctx.prec=780
    theta=tuple(tuple(map(Q,u))for u in data["theta"])
    assert len(theta)==2 and len(theta[0])==len(theta[1])==2 and theta[0][1]==theta[1][0]
    comp=complete(R,coeff,sharp_rows(R,True),price,theta,schedule,edges,g,Q(data["tail"]))
    spec=tuple(data["resolution"])
    _,U=certify_price((R,R,edges,0,price,schedule,Q(1),True,True,
                            (Q(1),coeff),spec),radial_residual=comp)
    assert U<=Q(data["directed_intercept"])
    V1=tuple(tuple(map(Q,q))for q in data["first"])
    assert V1==tuple((Q(a),Q(b)-Q(a),-Q(b))for a,b in (
        (".27280625",".205665625"),(".28241875",".2123"),(".2761234375",".2123")))
    cx,cy,h=Q(".136922"),Q(".303606"),Q(".006")
    V2=tuple((a,b-a,-b)for a in (cx-h,cx+h)for b in (cy-h,cy+h))
    assert tuple(tuple(map(Q,q))for q in data["second"])==V2
    exact=Q(data["directed_intercept"])+affine([(a,b)for a in V1 for b in V2],price,theta)
    assert exact==Q(data["directed_upper"]) and exact<-Q(".00022"),exact
    print("r",R,"strict continuum two-probe joint region","prior worst triangle × exact halfwidth",h,
          "uniform upper",float(exact),flush=True)

if __name__=="__main__":
    main()
