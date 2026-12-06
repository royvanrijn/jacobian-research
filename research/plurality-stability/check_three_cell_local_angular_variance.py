
"""Directed local angular variance from a compressed resolvent."""
from pathlib import Path
from fractions import Fraction as Q
import json
from flint import arb,arb_mat,ctx
from check_three_cell_signed_angular_gamma_split import amplitude,finite_gram,horner,gamma_column
from check_three_cell_radial_angular_prices import enclose,positive_pivots

SOURCE = Path(__file__).resolve().parent
ORDER = 186
PANELS = tuple(range(17, 63))

def local_gram(rate, m, columns, poly, ends, panels, law):
    """Enclose the Gram of the columns after removing each selected panel mean."""
    n=len(columns)
    a=1+arb(m)/2
    gammas=tuple((a+j).gamma() for j in range(n))
    roots=tuple(c.sqrt() for c in columns)
    factors=tuple(c/G for c,G in zip(roots,gammas,strict=True))
    moments=[arb(0) for _ in range(2*n-1)]
    projections=[]
    debit=arb(0)
    d=1-rate**2
    for k in panels:
        lo=-enclose(ends[k]).log()/enclose(d)
        hi=-enclose(ends[k+1]).log()/enclose(d)
        count=int(((hi-lo)*100).upper().ceil().unique_fmpz())+1
        step=(hi-lo)/count
        assert step<enclose(Q(1,100))
        first=old=gamma_column(lo,a,2*n)
        x=lo
        old_inv=1/horner(poly,x)
        for i in range(1,count+1):
            y=lo+i*step
            new=gamma_column(y,a,2*n)
            new_inv=1/horner(poly,y)
            integ=[o-u for o,u in zip(old,new,strict=True)]
            for j in range(2*n-1):
                right=(integ[j+1]-x*integ[j])/step
                moments[j]+=old_inv*(integ[j]-right)+new_inv*right
            x,old,old_inv=y,new,new_inv
        q=tuple((u-v)/G for u,v,G in zip(first[:n],old[:n],gammas,strict=True))
        mass=sum(c*g for c,g in zip(columns,q,strict=True))
        assert mass>0
        projections.append(tuple(c*g/mass.sqrt() for c,g in zip(roots,q,strict=True)))
        rows=tuple((Q(w),tuple(Q(x,law["denominator"]) for x in p))for w,p in law["law"][k])
        assert all(w>0 and len(p)==3 and min(p)>=0 and sum(p)==1 for w,p in rows)
        assert sum(w for w,_ in rows)==1
        z=tuple((enclose(w),tuple(enclose(m*x).sin_pi() for x in p)) for w,p in rows)
        var=sum(sum(w*a[i]**2 for w,a in z)-sum(w*a[i] for w,a in z)**2 for i in range(3))
        debit+=mass*var
    step=enclose(Q(1,100))
    error=enclose(rate**4)*step**2*(enclose(rate**2)*step).exp()/4
    raw=arb_mat([[factors[i]*factors[j]*moments[i+j] for i in range(n)] for j in range(n)])
    A=arb_mat(projections)
    Gproj=A.transpose()*A
    return (1+error)*raw-Gproj,debit

def verify_case(law, rate, m, coefficient, panels, target):
    G,constant,error,tail=finite_gram(rate,m,ORDER)
    I=arb_mat([[int(i==j) for i in range(G.nrows())] for j in range(G.nrows())])
    sigma=rate**2
    h=enclose(sigma)*I-((1+error)*G+tail*I-constant)
    piv=positive_pivots(h)
    print("Centered strict positive matrix",str(rate),m,"pivot",float(piv),flush=True)
    columns,denom=amplitude(rate,m,ORDER)
    ends=tuple(map(Q,law["edges"]))
    assert all(ends[j]>ends[j+1]>0 for j in panels)
    upper,debit=local_gram(rate,m,columns,denom,ends,panels,law)
    gain=(enclose(coefficient)*debit).lower()
    print("Local variance estimate",coefficient,"panels",len(panels),
          "trace",float(sum(upper[j,j] for j in range(upper.nrows())).upper()),
          "mixture debit",float(gain),flush=True)
    assert 0<coefficient<sigma
    pivot=positive_pivots(enclose(sigma/coefficient-1)*h-upper)
    assert gain>enclose(target)
    print("Verified local variance pencil",str(rate),m,str(coefficient),"pivot",float(pivot),flush=True)
    return gain

def main():
    ctx.prec=440
    laws=json.loads((SOURCE/"three_cell_d900_central_template_hull_0920.json").read_text())
    law=laws["panel_averaged_law"]
    ends=tuple(map(Q,law["edges"]))
    assert ends[0]==1 and ends[-1]==0 and all(a>b for a,b in zip(ends[:-1],ends[1:],strict=True))
    assert len(law["law"])==len(ends)-1
    for row in ((".92",1,".824",".045"),(".92",2,".828",".011"),
                (".95",1,".862",".047"),(".97",1,".895",".05")):
        rate,m,coefficient,target=row
        verify_case(law,Q(rate),m,Q(coefficient),PANELS,Q(target))

if __name__=="__main__":
    main()
