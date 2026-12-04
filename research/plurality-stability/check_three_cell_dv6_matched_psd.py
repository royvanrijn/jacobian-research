"""Verify matching center DV6 support matrix from independent nodal shape factors."""
import argparse
import json
import lzma
from fractions import Fraction
from pathlib import Path
from functools import partial
from multiprocessing import Pool

from flint import arb,arb_mat,ctx

from three_cell_dv6_matched_psd_rows import RadiusErrors, rat, verify_row

HERE = Path(__file__).parent
ROWS = HERE / "three_cell_dv6_matched_psd_rows.json.xz"
PROJECTION = HERE / "three_cell_dv6_projected_net_inputs.json"


def factor(data,d):
    return arb_mat([[arb(v)/d for v in row] for row in data])


def verify_nodal_row(row,base,mesh):
    ctx.prec=100
    c=Fraction(row['s'])
    t=c*c
    data={**base,**row,'t':str(t)}
    eta,error,_,_,T=verify_row(data,mesh,diagonal=data['diagonal'])
    F0=factor(row['L0'],base['den'])
    F1=factor(row['L1'],base['den'])
    M0=(F0.transpose()*F0).inv()
    M1=(F1.transpose()*F1).inv()
    T0=arb_mat([[T[i,j] for j in range(1,T.ncols())] for i in range(T.nrows())])
    A0=T0*M0*T0.transpose()
    A1=T*M1*T.transpose()
    scale=2*rat(c)*rat(-t).exp()
    return c,A0*(eta*scale),A1*(eta*scale),error*scale,eta



def pack(a):
    lm,le=map(int,a.lower().man_exp())
    um,ue=map(int,a.upper().man_exp())
    return lm,le,um,ue


def pop(z):
    lm,le,um,ue=z
    return (arb(lm)*arb(2)**le).union(arb(um)*arb(2)**ue)


def verify_chunk(inp,base,mesh):
    ctx.prec=100
    N=base['J']+sum((j+1)//2 for j in range(1,base['N']+1))
    C0=arb_mat(N,N);C1=arb_mat(N,N);e=arb(0);et=arb(0)
    for row,weight in inp:
        _,U,V,E,eta=verify_nodal_row(row,base,mesh)
        w0=rat(weight)
        C0+=U*w0;C1+=V*w0;e+=E*w0
        et=max(et,eta)
    return [pack(q) for q in C0.entries()],[pack(q) for q in C1.entries()],pack(e),pack(et),len(inp)


def interval_ldl(mat):
    n=mat.nrows()
    L=arb_mat(n,n)
    diag=[]
    for j in range(n):
        d=mat[j,j]-sum(L[j,k]*L[j,k]*diag[k] for k in range(j))
        if not d>0:
            return False,j,d
        diag.append(d)
        for i in range(j+1,n):
            L[i,j]=(mat[i,j]-sum(L[i,k]*L[j,k]*diag[k] for k in range(j)))/d
    return True,n,min(d.lower() for d in diag)


def verify(*, rows=ROWS, projection=PROJECTION, mesh=144, workers=6,
           kappa="7/10", multiplier="251/250", norm="39/40", exact_rate=None,
           gamma_trivial=None,gamma_standard=None):
    """Return exact audited matrix-curve inputs for the selected rate anchor."""
    a=argparse.Namespace(rows=Path(rows),projection=Path(projection),
                         mesh=mesh,workers=workers,kappa=kappa,
                         multiplier=multiplier,norm=norm,exact_rate=exact_rate)
    if a.exact_rate is not None:
        assert a.exact_rate in ("197/250","797/1000","4/5","801/1000","807/1000",
                                "813/1000","817/1000","41/50")
    with lzma.open(a.rows, "rt", encoding="utf-8") as file:
        base = json.load(file)
    source_rate=base['r']
    assert source_rate in ("197/250","4/5","403/500","41/50")
    cutoff,diag,count = {"197/250":(7,144,656),"4/5":(7,144,697),
                         "403/500":(8,224,874),"41/50":(8,224,912)}[source_rate]
    assert (base['alpha'],base['J'],base['N'],base['diagonal'],base['den']) == ('3/10',14,12,diag,2**40)
    bank=base.pop('rows')
    assert len(bank)==count
    if a.exact_rate is not None:
        permitted = {
            "197/250": ("197/250","797/1000","4/5","801/1000"),
            "4/5": ("197/250","797/1000","4/5","801/1000"),
            "403/500": ("801/1000","807/1000"),
            "41/50": ("813/1000","817/1000","41/50"),
        }
        assert a.exact_rate in permitted[source_rate]
        base['r']=a.exact_rate
    print("verified exact rate",base['r'],"from factor bank at",source_rate,flush=True)
    assert all(type(v) is int for v in base['balance'])
    points=[Fraction(0)]+[Fraction(s['s']) for s in bank]
    assert points==sorted(set(points)) and Fraction(1) in points and points[-1] == cutoff
    N=base['J']+sum((j+1)//2 for j in range(1,base['N']+1))
    w=arb(0)
    radial=arb(0)
    ctx.prec=100
    R=RadiusErrors(base['r'],base['alpha'],base['J'],base['N'],base['diagonal'],
                     [arb(v)/base['den'] for v in base['balance']])
    for s,t in zip(points[:-1],points[1:],strict=True):
        h=rat(t-s)
        radial+=R.radius(s,t)*h*h*h/12/R.alpha**2
    tail=R.tail(points[-1], use_hd3=True)
    print("radius and exterior charges",radial,tail,flush=True)
    C0=arb_mat(N,N);C1=arb_mat(N,N);et=arb(0)
    for i,row in enumerate(bank):
        for key,d in [('L0',base['N']),('L1',base['N']+1)]:
            l=row[key]
            assert len(l)==d and all(len(q)==d and all(type(v) is int for v in q) for q in l)

    jobs=[(row,(points[min(i+1,len(points)-1)]-points[i-1])/2) for i,row in enumerate(bank,1)]
    chunks=[jobs[j:j+16] for j in range(0,len(jobs),16)]
    with Pool(a.workers) as pool:
        count=0
        for ip0,ip1,ipE,ipeta,le in pool.imap_unordered(partial(verify_chunk,base=base,mesh=a.mesh),chunks):
            count+=le
            C0+=arb_mat(N,N,[pop(z) for z in ip0])
            C1+=arb_mat(N,N,[pop(z) for z in ip1])
            w+=pop(ipE)
            et=max(et,pop(ipeta).upper())
            if count%64<16:
                print(count,"max row eta",et,flush=True)
    assert count==len(bank)
    print("all nodal rows",count,"maximum eta",et,flush=True)
    print("width and total charges",w,w+radial+tail,flush=True)
    p=json.loads(a.projection.read_text())
    assert (p['J'],p['N'],p['den']) == (14,12,2**40)
    assert len(p['trivial'])==len(p['standard'])==N
    assert all(type(v) is int for v in p['trivial']+p['standard'])
    ks,z=rat(a.kappa),rat(a.multiplier)
    lm=rat(a.norm)
    assert 0<ks<1 and 0<z and 0<lm
    schur = gamma_trivial is not None or gamma_standard is not None
    if schur:
        assert gamma_trivial is not None and gamma_standard is not None
        gammas = dict(trivial=rat(gamma_trivial),standard=rat(gamma_standard))
        assert all(gamma>=0 for gamma in gammas.values())
        print("verified matrix target uses diagonal level",ks,"and unscaled projection weights",
              gammas,flush=True)
    else:
        print("verified matrix target uses kappa, projection multiplier, spectral ratio:",
              ks,z,lm,flush=True)
    pivots={}
    for key,mat in [('trivial',C0),('standard',C1)]:
        Q=arb_mat(N,N)
        ps=[arb(v)/p['den'] for v in p[key]] if schur else [arb(v)*z/p['den'] for v in p[key]]
        for i in range(N):
            for j in range(N):
                if schur:
                    Q[i,j]=(ks if j==i else arb(0))+gammas[key]*ps[i]*ps[j]-mat[i,j]
                else:
                    Q[i,j]=lm*((ks if j==i else arb(0))+(1-ks)*ps[i]*ps[j])-mat[i,j]
                if i==j:
                    Q[i,j]-=(w+radial+tail)
        chk=interval_ldl(Q)
        print(key,"LDL",chk,flush=True)
        if not chk[0]:
            raise ArithmeticError("Matching PSD did not verify at requested spectral level")
        pivots[key]=chk[2]
    return dict(rate=base["r"],count=count,width=w.upper(),radial=radial.upper(),
                exterior=tail.upper(),interpolation=(w+radial).upper(),
                total=(w+radial+tail).upper(),min_pivots=pivots)



def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=Path, default=ROWS)
    parser.add_argument("--projection", type=Path, default=PROJECTION)
    parser.add_argument('--mesh',type=int,default=144)
    parser.add_argument('--workers',type=int,default=6)
    parser.add_argument('--kappa',default='7/10')
    parser.add_argument('--multiplier',default='251/250')
    parser.add_argument('--norm',default='39/40')
    parser.add_argument("--exact-rate", choices=("197/250","797/1000","4/5","801/1000","807/1000",
                                                 "813/1000","817/1000","41/50"),
                        help="Replay the stored shape factors at an exact rate.")
    parser.add_argument('--gamma-trivial')
    parser.add_argument('--gamma-standard')
    a=parser.parse_args()
    verify(**vars(a))

if __name__=="__main__":
    main()
