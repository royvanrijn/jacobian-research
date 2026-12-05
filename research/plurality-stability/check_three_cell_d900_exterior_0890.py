'''Replay the D900 exterior on [.888,.890] using two new point price banks.'''
import argparse
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path
from functools import cache

from flint import ctx,arb
import check_three_cell_d900_full_0888 as old_full
import check_three_cell_d900_partial_0888_bridge as old_base
from check_three_cell_radial_angular_price_band import energy,subdivide
from check_three_cell_radial_angular_d875_seventh_outer import label
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_angular_price_secants import certify_price
from check_three_cell_radial_angular_probe_transition import probe_vector,verify_annular_gram,verify_quantile_caps
from check_three_cell_radial_residual_price import radial_completion
from check_three_cell_scaled_hermite_chord import verify_curvature,verify_quadratic_cap

LEFT=Q('.888')
TARGET=Q('.890')
LATER=Q('.892')
REF=Q('.9')
RAD=Q('.0259')
CAPS=tuple(map(Q,('769/2500','2123/10000')))
INPUT=Path(__file__).with_name('three_cell_d900_exterior_0890.json.xz')
EDGES=old_full.edges
DIRECTION=tuple(old_full.E['direction'])

def load(path):
    with lzma.open(path,'rt')as f:
        return json.load(f)

def evaluate(job):
    rate,record=job
    ctx.prec=384
    tau,tail=map(Q,(record['tau'],record['tail']))
    assert 0<tau<1
    schedule=tuple(tuple(map(Q,u)) for u in record['schedule'])
    assert schedule[0][0]==0 and all(0<tail<c<1 for _,c in schedule)
    assert all(a<b for (a,_),(b,_) in zip(schedule,schedule[1:]))
    if 'radial_test' in record:
        template=tuple(tuple(map(Q,row)) for row in record['radial_test'])
        adjustment,_=radial_completion(rate,REF,DIRECTION,schedule,EDGES,
                                        record['price'],tau,tail,template)
    else:
        adjustment=None
        vector=probe_vector(DIRECTION,len(DIRECTION),rate,REF)
        verify_annular_gram(rate,len(DIRECTION),vector,tau,schedule,tail,True)
    args=(rate,rate,EDGES,0,record['price'],schedule,Q(1),True,True,
         (REF,DIRECTION),tuple(record['resolution']))
    return certify_price(args,radial_residual=adjustment)[1]

def constants(ledger,base,full,workers):
    jobs=[(LEFT,z) for z in base['prices']]+[(LEFT,z) for z in full['raw']]
    keys={'base':len(base['prices']),'full':len(full['raw'])}
    for r,records in sorted(ledger['inputs'].items()):
        R=Q(r)
        assert R in (TARGET,LATER)
        jobs.extend((R,z) for z in records)
        keys[r]=len(records)
    out={}
    if workers==1:
        vals=[evaluate(job) for job in jobs]
    else:
        with ProcessPoolExecutor(workers) as pool:
            vals=list(pool.map(evaluate,jobs))
    start=0
    for key,n in keys.items():
        out[key]=vals[start:start+n]
        start+=n
    assert start==len(vals)
    return out

def banks(ledger,base,full,cost):
    ctx.prec=220
    left0=[(c,Q(z['tau']),tuple(sorted(Q(x,old_base.SCALE) for x in z['price']['eta'])))
           for z,c in zip(base['prices'],cost['base'],strict=True)]
    left1=old_full.make_price_bank(LEFT,full['raw'],cost['full'],full['recipes'])
    right={}
    for r,recipes in ledger['recipes'].items():
        rec=ledger['inputs'][r]
        right[r]=old_full.make_price_bank(Q(r),rec,cost[r],recipes)
    return {'base':left0,'full':left1},right

def validate(data,leftbank,rightbank,target=TARGET,log_charges=None):
    ctx.prec=220
    assert tuple(map(Q,(data['left'],data['target'],data['later'])))==(LEFT,target,LATER)
    assert Q(data['inner_radius'])==RAD
    rad2=RAD**2
    old_full.R2=rad2
    verify_quadratic_cap()
    verify_quantile_caps(DIRECTION,REF,*map(Q,[*old_full.E['thresholds'],*old_full.E['caps']]))
    @cache
    def debit(right):
        return (verify_curvature(LEFT,right,Q(2))*enclose((right*right-LEFT*LEFT)**2/2)).upper()

    local=set(data['inner'])
    outer={path:(left,right,method) for path,left,right,method,*_ in data['outer']}
    assert local.isdisjoint(outer)
    assert len(outer)==len(data['outer']) and len(local)==len(data['inner'])
    leaves=local|outer.keys()
    ancestors={path[:j] for path in leaves for j in range(1,len(path))}
    assert not ancestors&leaves
    seen=set()
    counts=Counter()
    margin=arb(1)

    @cache
    def check_root(a,b):
        return old_full.circle_roots(a,b)

    def geometry(T):
        outside=[(w,energy(w)) for w in T if energy(w)>=rad2]
        assert outside
        if len(outside)==len(T):
            return outside
        for a,b in zip(T,T[1:]+T[:1],strict=True):
            for x0,y0,x1,y1 in check_root(a,b):
                outside.extend(((x,y),rad2) for x in (x0,x1) for y in (y0,y1))
        return outside

    def upper(price,pts):
        c,t,eta=price
        assert t>0
        return max(c+t*e+sum(x*y for x,y in zip(eta,label(w),strict=True)) for w,e in pts)

    def visit(path,T):
        nonlocal margin
        if path in ancestors:
            for i,V in enumerate(subdivide(T)):
                visit(path+str(i),V)
            return
        assert path in leaves and path not in seen
        seen.add(path)
        if path in local:
            assert max(map(energy,T))<=rad2
            counts['inner']+=1
            return
        left,right,method=outer[path]
        pts=geometry(T)
        A=max(Q(0),-upper(leftbank[left[0]][left[1]],pts)) if left else Q(0)
        r,k=(str(LATER),right) if isinstance(right,int) else right
        q=Q(r)
        assert LEFT<target<=q and q in (TARGET,LATER)
        U=upper(rightbank[r][k],pts)
        e=debit(q)
        left_coeff=enclose(A/LEFT)
        right_coeff=-enclose(U/q)
        if method in ('full','direct'):
            assert q==(LATER if method=='full' else target)
            assert U<0
            slack=((left_coeff.sqrt()+right_coeff.sqrt())**2-e).lower()
            if slack<=0 and log_charges is not None and q==LATER:
                high=max(map(energy,T))
                for limit,charge in log_charges():
                    if high<=limit:
                        slack=((enclose(A/LEFT**4).sqrt()+enclose(-U/q**4).sqrt())**2-charge).lower()
                        if slack>0:
                            counts['log join']+=1
                        break
        else:
            assert method=='cut' and target<q==LATER
            t=enclose((target*target-LEFT*LEFT)/(q*q-LEFT*LEFT))
            val=left_coeff*(1-t)+right_coeff*t-e*t*(1-t)
            if U>=0 or (right_coeff-left_coeff-e+2*e*t).upper()<=0:
                slack=val.lower()
            elif (right_coeff-left_coeff-e).lower()>=0:
                slack=left_coeff.lower()
            else:
                slack=(left_coeff-(right_coeff-left_coeff-e)**2/(4*e)).lower()
        assert slack>0,(path,method,A,U,slack)
        margin=min(margin,slack)
        counts[method]+=1
    U,V=CAPS
    z=(Q(0),Q(0))
    visit('0',(z,(U,U/2),(U,V)))
    visit('1',(z,(U,V),(V/2,V)))
    assert seen==leaves
    print('strict D900 exterior',LEFT,target,'norm cutoff',RAD,
          'complete root-tree leaves',dict(counts),'minimum directed slack',margin,flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=5)
    parser.add_argument('--input',type=Path,default=INPUT)
    args=parser.parse_args()
    zz=load(args.input)
    base=load(old_base.INPUT)
    full=load(old_full.INPUT)
    cost=constants(zz,base,full,args.workers)
    validate(zz,*banks(zz,base,full,cost))

if __name__=='__main__':
    main()
