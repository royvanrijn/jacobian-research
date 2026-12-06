"""Prove all Fourier-prefix reserves for the regular, binary and dominant cross pairs."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import argparse
from flint import arb,ctx
from check_three_cell_radial_angular_prices import enclose

M=48
UNITS=((Q(0),Q(1)),)*4
TARGET={"RB":Q(1,40), "RD":Q(2,25), "BD":Q(1,40), "bD":Q(1,25)}

def shapes(v,reg):
    a,b=v
    if reg=="R":
        return ((1+a)/4, (1+(1-a)*b)/4, (1+(1-a)*(1-b))/4)
    if reg in ("B","b"):
        ceiling=Q(7,10) if reg=="B" else Q(13,20)
        a*=enclose(Q(2,25) if reg=="B" else Q(1,20))
        b=(1-a)/2+(enclose(ceiling)-(1-a)/2)*b
        return (a,b,1-a-b)
    a/=5
    return (1-a,a*b,a*(1-b))

def rotated(values,shift):
    return values[-shift:]+values[:-shift]

def interval(cell):
    a,b=cell
    return enclose((a+b)/2)+arb(0,enclose((b-a)/2).upper())

def precompute():
    pv, pd, ps=Q(0),Q(0),Q(0)
    out=[]
    pi=arb.pi()
    for m in range(1,M+1):
        sh=Q(4) if m%2 else Q(0)
        sb=Q(9,2) if m%3 else Q(0)
        pv+=3*(sh-sb)/m**2
        pd-=(2*sh-Q(3,2)*sb)/m**2
        ps+=sb/m**2
        out.append((pi*m,enclose(pv),enclose(pd),enclose(ps),enclose(Q(2,m*m))))
    return out,pi*pi

def squared(x):
    return x**2

def test(box,regime,shift,head,pi2):
    vals=tuple(map(interval,box))
    p=shapes(vals[:2],regime[0])
    q=rotated(shapes(vals[2:],regime[1]),shift)
    t=[x-y for x,y in zip(p,q,strict=True)]
    V=sum(squared(x-arb(1)/3) for x in p+q)
    Z=sum(squared(x) for x in t)
    # Use the exact full Fourier sum at concentration infinity for all large prefixes.
    end=(sum(x.abs_lower() for x in t)-Z)/2
    tail=(12*V+enclose(Q(27,4))*Z+enclose(Q(21,2)))/(pi2*M)
    if not end-tail > enclose(TARGET[regime]):
        return None
    d=arb(0)
    cap=enclose(TARGET[regime])*pi2
    for m,(phase,va,za,sc,coef) in enumerate(head,1):
        d+=coef*sum((phase*x).sin()*(phase*y).sin() for x,y in zip(p,q,strict=True))
        u=va*V+za*Z+sc-d
        if m==1:
            one=u
        if not (u>cap if m!=2 else 3*one+5*u>8*cap):
            return m
    return 0

def verify(job):
    ctx.prec=96
    regime,shift=job
    head,pi2=precompute()
    todo=[(UNITS,0)]
    visited=0
    limit=0
    priorities={"R":(Q(1,4),Q(1,4)), "B":(Q(2,25),Q(6,25)), "b":(Q(1,20),Q(7,40)), "D":(Q(1,5),Q(1,5))}
    factors=priorities[regime[0]]+priorities[regime[1]]
    while todo:
        box,dep=todo.pop()
        visited+=1
        limit=max(limit,dep)
        failure=test(box,regime,shift,head,pi2)
        if failure==0:
            continue
        if dep>=44:
            raise RuntimeError((job,box,failure))
        index=max(range(4),key=lambda j:(box[j][1]-box[j][0])*factors[j])
        lo,hi=box[index]
        cut=(lo+hi)/2
        todo.extend((box[:index]+(s,)+box[index+1:],dep+1) for s in ((lo,cut),(cut,hi)))
    print("verified",job,TARGET[regime],visited,limit,flush=True)

def verify_regular_binary_row():
    """Verify the uniform ordered reserve in (QX8) by Fourier prefixes."""
    ctx.prec = 128
    reserve = epsilon = Q(2, 25)
    first_weight, active_weight = Q(12, 25), Q(26, 25)
    baseline_weight = 2 * (1 - reserve) - active_weight
    pi = arb.pi()
    limit = 128
    prefix = arb(0)
    least = arb(1)
    for m in range(1, limit + 1):
        scaled = (
            enclose(baseline_weight * Q(9, 2)) * (m % 3 != 0)
            - 2 * enclose(first_weight - active_weight) * (m * pi / 4).sin()**2
            - 2 * (m * pi * enclose(epsilon)).sin()**2 / enclose(first_weight)
            - 4 * (m * pi / 2).sin()**2 / enclose(active_weight)
        )
        prefix += scaled / (m * pi)**2
        assert prefix > 0
        least = min(least, prefix.lower())
    full_sum = (
        baseline_weight * Q(2, 3)
        - (first_weight - active_weight) * Q(3, 16)
        - epsilon * (1 - epsilon) / first_weight
        - Q(1, 2) / active_weight
    )
    tail = enclose(baseline_weight * Q(9, 2) - 2 * (first_weight - active_weight)) / (pi*pi*limit)
    assert enclose(full_sum) > tail
    print("verified QX8 regular-binary row", reserve, "prefix minimum",
          least.str(12), "full sum", full_sum, "omitted positive tail",
          tail.upper().str(12), flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--only",type=int)
    parser.add_argument("--binary-row-only", action="store_true")
    args=parser.parse_args()
    if args.binary_row_only:
        verify_regular_binary_row()
        return
    if args.only is None:
        verify_regular_binary_row()
    jobs=(("RB",0),("RD",0),("BD",0),("BD",1),("BD",2),
          ("bD",0),("bD",1),("bD",2))
    if args.only is not None:
        jobs=(jobs[args.only],)
    if args.workers==1:
        for j in jobs:
            verify(j)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(verify,jobs))

if __name__=="__main__":
    main()
