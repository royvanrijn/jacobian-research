"""Verify the frozen three-dimensional projection of the DV6 adverse moment body."""
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx


def rat(q):
    p = Fraction(q)
    return arb(p.numerator) / p.denominator


def arange(lo, hi):
    return rat(lo).union(rat(hi))


def exact_ceil(x):
    man, exp = map(int, x.upper().man_exp())
    return (man << exp) if exp >= 0 else -((-man) >> (-exp))


def laguerre(t, order):
    values = [arb(1), 1-t]
    for j in range(1, order):
        values.append(((2*j+1-t)*values[j] - j*values[j-1])/(j+1))
    return values


def run(x, rate, alpha, width_mesh, panels, diagonal, verbose=True):
    ctx.prec = 100
    r = arange(*rate)
    a = arange(*alpha)
    d = 1-r**2
    ex = 1/d
    J, N = x['J'], x['N']
    assert diagonal >= N
    den = x['den']
    if 'vec' in x:
        coeff = [[arb(v)/den for v in row] for row in x['vec']]
    else:
        azi = arb(x['phi'])*arb.pi()/180
        zen = arb(x['theta'])*arb.pi()/180
        std = [(1/arb(2).sqrt()) * azi.cos()+(1/arb(6).sqrt()) * azi.sin(),
               -(1/arb(2).sqrt()) * azi.cos()+(1/arb(6).sqrt()) * azi.sin(),
               -(2/arb(6).sqrt()) * azi.sin()]
        coeff = [[(arb(v)/den) * zen.cos()/arb(3).sqrt() +(arb(w)/den) * zen.sin()*g
                   for g in std] for v,w in zip(x['trivial'],x['standard'])]
    xi = [arb(v)/den for v in x['xi']]
    lam = arb(x['lambda_num'])/den
    assert lam >= 0
    slack = lam / a**2
    eps = r**(2*J+2)*(1+ex)
    cut = x['tail_cut']
    assert cut > 1 and panels > 0 and panels % cut == 0
    assert width_mesh > 0 and 0 < r < 1 and a > 0
    p0 = arb(1)/3
    rco = [[r**j * coeff[j-1][i]/a for j in range(1, J+1)] for i in range(3)]
    radial_delta = [[arb(k)/width_mesh-p0 for k in range(width_mesh+1)] for _ in range(3)]
    theta = arb.pi()
    powers = [[arb(0)]*((width_mesh+1)*3) for _ in range(diagonal)]
    wc_second = [[arb(0)]*3 for _ in range(diagonal)]
    aux_max = [[arb(0)]*3 for _ in range(diagonal)]
    zangs = {m: [(m*theta*arb(j)/width_mesh).sin()/(m*theta) for j in range(width_mesh+1)]
             for m in range(1,diagonal+1)}
    zbase = {m: (m*theta/3).sin()/(m*theta) for m in range(1,diagonal+1)}
    ang_tail = arb(0)
    idx = J
    for n in range(1, diagonal+1):
        gam = (1+arb(n)/2).gamma()
        mu0 = d**(-1-arb(n)/2)/gam
        gam_tail = (cut**2/d).gamma_upper(1+arb(n)/2)/gam
        for m in range((2 if n%2==0 else 1),n+1,2):
            beta = 2*d*r**n*gam**2/(math.factorial((n-m)//2)*math.factorial((n+m)//2))
            base = zbase[m]
            shape = zangs[m]
            for label in range(3):
                if n <= N:
                    a0 = coeff[idx][label]*beta.sqrt()/a
                    ang_tail += abs(a0)*2/(m*theta)*gam_tail
                    c0 = 2*mu0*(a0+2*slack*beta*base)
                    wc_second[n-1][label] += abs(c0)*m*theta
                    aux_max[n-1][label] += abs(c0)*2/(m*theta)
                    vals = [c0*(val-base) for val in shape]
                else:
                    c0 = 2*mu0*slack*beta
                    wc_second[n-1][label] += 2*c0
                    aux_max[n-1][label] += c0/(m*theta)**2
                    vals = [c0*(val**2-base**2) for val in shape]
                off = label*(width_mesh+1)
                for k, item in enumerate(vals):
                    powers[n-1][off+k] += item
            if n<=N:
                idx += 1
    assert idx == len(coeff)
    # Use the radial density in the integrand, with t=u^2.
    nodes=[arb(i*cut)/panels for i in range(panels+1)]
    angrows=arb_mat(len(nodes),diagonal)
    for i,u in enumerate(nodes):
        fac=(-u**2*ex).exp()
        for n in range(1,diagonal+1):
            angrows[i,n-1]=fac*u**(n+1)
    point_rows=angrows * arb_mat(powers)
    E1 = arb(0)
    E2 = arb(0)
    trap = arb(0)
    scale = 2**30
    ix=np.array([(i,j,width_mesh-i-j) for i in range(width_mesh+1)
                    for j in range(width_mesh+1-i)],dtype=np.int64)
    h=arb(cut)/panels
    for i,u in enumerate(nodes):
        t=u*u
        d0=2*u*(-t).exp()
        pwt=arb(1) if i>=panels//cut else u
        lp=laguerre(t,J)
        radial_w2=d0*slack*eps*pwt
        se=6*radial_w2
        upper=[]
        for label in range(3):
            se+=sum(angrows[i,n-1]*wc_second[n-1][label] for n in range(1,diagonal+1))
            shift = d0*(sum(rco[label][j-1]*lp[j] for j in range(1,J+1))-xi[label])
            arow=[]
            for j,z in enumerate(radial_delta[label]):
                val=point_rows[i,label*(width_mesh+1)+j]+shift*z+radial_w2*z*z
                if not val.is_finite():
                    raise ValueError(f"Nonfinite width value at radial node {i}, width {j}, label {label}.")
                ceil_value = exact_ceil(val*scale)
                assert abs(ceil_value)<2**58
                arow.append(ceil_value)
            upper.append(arow)
        rz=np.array(upper,dtype=np.int64)
        vmax=int(np.max(rz[0,ix[:,0]]+rz[1,ix[:,1]]+rz[2,ix[:,2]]))
        factor=arb(1)/2 if i in (0,panels) else arb(1)
        trap += factor * max(arb(vmax)/scale + se/(8*width_mesh**2),arb(0))
        E1 += factor*se/(8*width_mesh**2)
    # The radial function interpolates on each segment for any fixed widths.
    for i in range(panels):
        u=nodes[i].union(nodes[i+1]).nonnegative_part()
        t=u*u
        g=4*u*(-t/2).exp()
        radius_outer=arb(i*cut)/panels >= 1
        gbase=abs(g*(-3+2*t)).upper()
        gbound=abs(g*(3-4*t)).upper()
        gs=abs(g*2*t).upper()
        bound=arb(0)
        for label in range(3):
            bound+=(arb(2)/3)*(abs(xi[label])*gbase+
                  sum(abs(rco[label][j-1])*(gbase+gbound*j+gs*j*(j-1)/2)
                    for j in range(1,J+1)))
            for n in range(1,diagonal+1):
                g2=(-t*ex).exp()*u**(n-1)*(n*(n+1)-2*ex*(2*n+3)*t+4*ex**2*t**2)
                bound+=abs(g2)*aux_max[n-1][label]
        # w=min(u,1) times 2ue^-u^2, on each side of its kink.
        d2= (-t).exp()* (4*u*(2*t-3) if radius_outer else (4-20*t+8*t*t))
        bound+=abs(d2)*slack*eps*arb(2)/3
        E2+=bound * h**3/12
    ext=(-arb(cut**2)).exp()
    radtail=(arb(2)/3)*(sum(abs(xi[i]) for i in range(3))*ext +
             2*(-arb(cut**2)/2).exp()*sum(abs(c) for rr in rco for c in rr))
    tail=ang_tail+radtail+slack*eps*arb(2)/3*ext
    out=lam+trap*h+E2+tail
    if verbose:
        print('total',out,'upper',out.upper(),flush=True)
        print('lam',lam,'integral',trap*h,'width err',E1*h,'radius err',E2,'tail',tail,flush=True)
    return out



def check_net(args):
    record, rate, alpha, width_mesh, panels, diagonal = args
    alpha0=record['alpha']
    out = run(record,rate,(alpha0,alpha0),width_mesh,panels,diagonal,False)
    lam=arb(record['lambda_num'])/record['den']
    nonnegative=(out-lam).upper()
    assert nonnegative>=0
    ext=[(lam*rat(endpoint)/rat(alpha0)+nonnegative*rat(alpha0)/rat(endpoint)).upper()
          for endpoint in alpha]
    final=max(ext)
    cosbound = (11*arb.pi()/120).cos()
    if not final < cosbound:
        raise ValueError(f"Outside angular budget at {record['theta']}, {record['phi']}: {final}")
    return (record['theta'],record['phi'],*map(int,final.man_exp()))


if __name__ == '__main__':
    from multiprocessing import Pool
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path,
                        default=Path(__file__).with_name('three_cell_dv6_projected_net_inputs.json'),
                        nargs='?')
    parser.add_argument('--rate',nargs=2,default=('3199/4000','3201/4000'))
    parser.add_argument('--alpha',nargs=2,default=('27/100','33/100'))
    parser.add_argument('--mesh',type=int,default=144)
    parser.add_argument('--panels',type=int,default=1200)
    parser.add_argument('--degree',type=int,default=48)
    parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    record=json.loads(args.input.read_text())
    directions = record.pop('supports')
    assert all(type(i) is int for i in record['standard']+record['trivial'])
    assert len(record['standard']) == len(record['trivial']) == 56
    assert (record['J'],record['N'],record['tail_cut'],record['den'],record['alpha']) == (14,12,6,2**40,'3/10')
    assert all(type(s['lambda_num']) is int and s['lambda_num']>=0 and
               len(s['xi'])==3 and all(type(i) is int for i in s['xi'])
               for s in directions)
    target={(0,30),(180,30)}|{(s,t) for s in range(18,180,18) for t in (30,45,60,75,90)}
    provided={(d['theta'],d['phi']) for d in directions}
    assert target == provided and len(directions)==len(target)
    jobs=[({**record,**item},args.rate,args.alpha,args.mesh,args.panels,args.degree)
          for item in directions]
    ctx.prec=100
    strongest = None
    with Pool(args.workers) as pool:
        for theta,phi,man,acc in pool.imap_unordered(check_net,jobs):
            val=arb(man)*arb(2)**acc
            if strongest is None or val>strongest:
                strongest=val
            print(theta,phi,val,flush=True)
    cosine=(11*arb.pi()/120).cos()
    cap=strongest/cosine
    assert cap<1
    print("all",len(jobs),"directions; maximum",strongest,"cap",cap,flush=True)
