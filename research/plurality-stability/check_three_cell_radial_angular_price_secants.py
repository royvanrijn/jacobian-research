"""Directed radial-secant bounds for exact-rate angular moment prices."""

from functools import cache
from fractions import Fraction as Q
from math import comb, factorial
import numpy as np
from flint import arb, ctx

from check_three_cell_radial_angular_price_band import (
    END, SCALE, TABLE_SCALE, width_radius, width_table,
)
from check_three_cell_radial_angular_price_cell import (
    dyad, gamma_strip, poly_at_range, q,
)
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_sharp_angular_diagonal import sharp_rows



def dot_upper(coefficients, responses):
    bounds = [dyad(x) for x in coefficients]
    assert all(max(abs(a), abs(b)) < 2**63 for a,b in bounds)
    assert int(responses.min()) > -2**63
    response_caps = np.max(np.abs(responses), axis=(1,2))
    cap = sum(max(abs(a), abs(b))*int(r) for (a,b),r in zip(bounds,response_caps,strict=True))
    assert cap < 2**61
    ranges = np.asarray(bounds,dtype=np.int64)
    cl,cu = ranges[:,0,None],ranges[:,1,None]
    rl,ru = responses[:,0,:],responses[:,1,:]
    return np.sum(np.maximum(np.maximum(cl*rl,cl*ru),np.maximum(cu*rl,cu*ru)),axis=0)


@cache
def prepare(rate, upper, ref, directions, denominator, edges, schedule, N, polar, diag,
            include_endpoints=False):
    rlo, rhi = map(enclose,(rate,upper))
    dlo, dhi = 1-rhi*rhi, 1-rlo*rlo
    kl, kh = rlo*rlo/dhi, rhi*rhi/dlo
    r, d, k = rlo.union(rhi), dlo.union(dhi), kl.union(kh)
    point = rate == upper
    if point:
        r, d, k = rlo, dlo, kl
    ends=[arb(0)]+[-enclose(e).log() for e in edges[1:-1]]+[None]
    end=enclose(END)
    rv=enclose(ref)
    polynomials=[]
    for direction in directions:
        tmp=[enclose(Q(v,denominator))*rv**i for i,v in enumerate(direction,1)]
        phi=[sum(tmp[i-1]*arb((-1)**j*comb(i,j))/factorial(j)
                 for i in range(max(j,1),len(tmp)+1)) for j in range(len(tmp)+1)]
        polynomials.append(phi)
    second=[[arb(2*j*(2*j-1))*phi[j] for j in range(1,len(phi))]
            for phi in polynomials]
    tailmom=[end.gamma_upper(arb(i+1)) for i in range(2*len(phi)-1)]
    tail_phi=[(sum(a*b*tailmom[i+j] for i,a in enumerate(phi) for j,b in enumerate(phi))
               *(-end).exp()).sqrt() for phi in polynomials]
    sharp=sharp_rows(rate,fine=True)
    locs={Q(i*i,N*N) for i in range(4*N+1)}
    locs.update(lo for lo,_,_,_ in sharp if lo<END)
    locs.update(lo for lo,_ in schedule if lo<END)
    row_at={lo:i for i,(lo,_,_,_) in enumerate(sharp)}
    sch_at={lo:i for i,(lo,_) in enumerate(schedule)}
    panels=sorted([(enclose(t),None,row_at.get(t),sch_at.get(t)) for t in locs if t]+
                  [(a,i,None,None) for i,a in enumerate(ends[:-1])],
                  key=lambda p:float(p[0]))
    assert all(a[0]<b[0] for a,b in zip(panels,panels[1:]))
    quad=[]
    for n in range(1,polar+1):
        alpha=1+arb(n)/2
        gm=[gamma_strip(alpha,a,b,dlo,dhi) for a,b in zip(ends,ends[1:])]
        tail=(end/dhi).gamma_upper(alpha,1)
        w=d*(2*r)**n*alpha.gamma()**2/factorial(n)
        quad.append((gm,tail,w))
    pi=arb.pi()
    factors=[[q(n,m)/(m*pi)**2 for n in range(m,polar+1,2)] for m in range(1,diag+1)]
    scale=[(1+arb(n)/2).gamma()/factorial(n) for n in range(polar+3)]
    def density(n, x):
        return scale[n]*(2*x.sqrt())**n*(-x).exp() if n else (-x).exp()
    gpeak=[density(n,arb(n)/2) for n in range(polar+3)]
    def endpoint(t):
        s=t.sqrt()
        e=(-t).exp()
        if point:
            X=kl*t
            g=[(-X).exp(),2*X.sqrt()*(-X).exp()*(arb(3)/2).gamma()]
            for n in range(2,polar+3):
                g.append(g[n-2]*2*X/(n-1))
        else:
            tlo,thi=kl*t,kh*t
            g=[]
            for n in range(polar+3):
                level=arb(n)/2
                bound=density(n,tlo).union(density(n,thi))
                if not (tlo>level or thi<level):
                    bound=bound.union(gpeak[n])
                g.append(bound)
        diag0=[(m*pi)**2*sum(f*g[n] for n,f in zip(range(m,diag+1,2),factors[m-1]))
               for m in range(1,diag+1)]
        fitted=[]
        for phi in polynomials:
            value=arb(0)
            for c in reversed(phi):
                value=value*t+c
            fitted.append(value)
        return s,e,-s*e+pi.sqrt()*s.erf()/2,fitted,g,diag0
    data=[]
    prv=endpoint(panels[0][0])
    idx=-1
    rowidx=schidx=0
    for (a,ste,ri,ci),(b,_,_,_) in zip(panels,panels[1:]):
        if ste is not None:
            idx=ste
        if ri is not None:
            rowidx=ri
        if ci is not None:
            schidx=ci
        assert idx>=0
        nex=endpoint(b)
        s0,e0,j0,F0,G0,H0=prv
        s1,e1,j1,F1,G1,H1=nex
        dlt=s1-s0
        w=e0-e1
        right=(j1-j0-s0*w)/dlt
        left=w-right
        taper=sharp[rowidx][2]
        row0=taper*(s0 if sharp[rowidx][3] else 1)
        row1=taper*(s1 if sharp[rowidx][3] else 1)
        rowbound=enclose(schedule[schidx][1])
        # Every g_n lies in the unimodal bound copied from the original point checker.
        xs=(kl*a,kh*b)
        dens=[g0.union(g1) for g0,g1 in zip(G0,G1)]
        for n in range(1,polar+3):
            cutoff=arb(n)/2
            if not (xs[0]>cutoff or xs[1]<cutoff):
                dens[n]=dens[n].union(gpeak[n])
        gpp=[None]+[2*k*((n*dens[n-2] if n>1 else arb(0))
                        -(2*n+1)*dens[n]+(n+1)*dens[n+2]) for n in range(1,polar+1)]
        hpp=[sum(f*gpp[n] for n,f in zip(range(m,diag+1,2),factors[m-1]))
                    for m in range(1,diag+1)]
        F=[poly_at_range(phi,a,b) for phi in polynomials]
        Fpp=[poly_at_range(phi2,a,b) for phi2 in second]
        data.append((idx,left,right,w*dlt*dlt/8,row0*rowbound,row1*rowbound,
                     row0*(1-rowbound),F,Fpp,dens,gpp,hpp,
                     F0,F1,G0,G1,H0,H1,rowidx,schidx))
        if include_endpoints:
            data[-1]+=(s0,s1)
        prv=nex
    return data,quad,tail_phi,factors,pi

@cache
def width_curvatures(radius,count,diag,angle):
    if radius is None:
        widths=[Q(j,count) for j in range(count+1)]
    else:
        mid=count//2
        widths=[Q(1,3)+Q(j-mid,mid)*radius for j in range(count+1)]
    segments=[(widths[max(0,j-1)],widths[min(count,j+1)]) for j in range(count+1)]
    def cos_bounds(a,b):
        aa=enclose(a*2).cos_pi()
        bb=enclose(b*2).cos_pi()
        out=aa.union(bb)
        if -(-a//1)<=b:
            out=out.union(arb(1))
        if -(-(a-Q(1,2))//1)+Q(1,2)<=b:
            out=out.union(arb(-1))
        return out
    data=[[(TABLE_SCALE,TABLE_SCALE)]*(count+1)]
    data.extend([dyad(cos_bounds(m*a,m*b)) for a,b in segments] for m in range(1,diag+1))
    data.extend([dyad(cos_bounds(m*a/2-Q(1,4),m*b/2-Q(1,4))) for a,b in segments]
                for m in range(1,angle+1))
    return np.array(data,dtype=np.int64).transpose(0,2,1)

def angular_row_mass(rate, diagonal_order, m):
    """Integral of the positive polar head of the angular row, both signs."""
    r=enclose(rate)
    d=1-r*r
    pi=arb.pi()
    return sum(d*(2*r)**n*(1+arb(n)/2).gamma()**2*q(n,m)
               /(factorial(n)*(m*pi)**2) for n in range(m,diagonal_order+1,2))


def certify_price(args, radial_residual=None, angular_gap=None,
                  variance_weights=None, perimeter_cost=Q(0), angular_rank=None,
                  angular_panel_shift=None):
    """Bound a point price with optional retained weighted angular variances.

    angular_gap, when given, is (fraction, mean_prices). For its harmonics
    the caller adds the quadratic and linear prices of the normalized means
    against angular_row_mass, using the same diagonal order.

    angular_rank, when given, prices the standardized finite-row mean
    and additional Laguerre moment for each of the first two harmonics.

    variance_weights are nonnegative, piecewise constant radial debits.
    The supplied residual template includes the corresponding change in
    radial curvature and constant. The debit vanishes on the last panel.
    angular_panel_shift is an optional first-harmonic linear coefficient
    on each radial step, multiplied by its finite angular row. Its fixed
    offset and the validity of the extra affine pressure are supplied by
    the caller. It vanishes on the final radial step.
    """
    rate, upper, edges, idx, price, schedule, row_scale, sharp, fine, probe, params = args
    ref, direction = probe
    assert perimeter_cost>=0
    if angular_rank is not None:
        assert angular_gap is None and rate==upper
        assert -enclose(edges[-2]).log() < enclose(END)
    if variance_weights is None:
        assert perimeter_cost==0
    else:
        assert radial_residual is not None
        assert len(variance_weights)==len(edges)-1 and variance_weights[-1]==0
        assert all(w>=0 for w in variance_weights)
    assert 0 < rate <= upper < 1 and sharp and fine and row_scale == 1
    assert edges[0] == 1 and edges[-1] == 0
    assert all(a > b for a,b in zip(edges,edges[1:]))
    assert schedule[0][0] == 0 and all(0 < c < 1 for _,c in schedule)
    assert all(a < b for (a,_),(b,_) in zip(schedule,schedule[1:]))

    width,N,polar,diag,angle=params
    assert width > 0 and width % 6 == 0 and N > 0
    assert 0 < angle == len(price["probes"]) <= diag <= polar
    assert len(price["balance"]) == 3
    assert all(len(table) == len(edges)-1 and all(len(row) == 3 for row in table)
               for table in price["probes"])
    multiple = radial_residual is not None or isinstance(price["eta"][0], (list, tuple))
    if radial_residual is not None:
        assert rate==upper and sharp and fine and row_scale==1
        assert radial_residual.scope == (
            rate, ref, tuple(direction), tuple(schedule), tuple(edges), tuple(price["eta"]),
        )
        assert all(c>radial_residual.tail for _,c in schedule)
        directions,denominator=radial_residual.directions,radial_residual.denominator
        integration_probe_rate=Q(1)
    else:
        integration_probe_rate=ref
    if multiple and radial_residual is None:
        # Combine the dyadic probe prices label by label before evaluating.
        assert len(price["eta"]) == len(direction)
        assert all(len(row) == 3 for row in price["eta"])
        assert len({len(terms) for terms in direction}) == 1
        directions = tuple(
            tuple(sum(price["eta"][j][i]*terms[k] for j,terms in enumerate(direction))
                  for k in range(len(direction[0]))) for i in range(3)
        )
        denominator = SCALE**2
    elif not multiple:
        assert len(price["eta"]) == 3
        directions, denominator = (tuple(direction),), SCALE
    ctx.prec = 350 if radial_residual is not None else (300 if multiple else 260)
    eta = None if multiple else [arb(x)/SCALE for x in price["eta"]]
    xi = [arb(x)/SCALE for x in price["balance"]]
    psi = [[[arb(x)/SCALE for x in row] for row in table] for table in price["probes"]]
    panels,quad,tail_phi,factors,pi=prepare(rate,upper,integration_probe_rate,directions,denominator,
                                                edges,schedule,N,polar,diag,angular_rank is not None)
    radial_tail = sum(tail_phi) if multiple else tail_phi[0]*sum(abs(a) for a in eta)
    total=(radial_tail+(-enclose(END)).exp()*sum(map(abs,xi)))*arb(2)/3
    if variance_weights is not None:
        total+=enclose(perimeter_cost)
    if angular_panel_shift is not None:
        panel_shifts, fixed_shift = angular_panel_shift
        assert rate==upper and len(panel_shifts)==len(edges)-1
        assert all(len(vector)==3 for vector in panel_shifts)
        assert all(x==0 for x in panel_shifts[-1])
        assert all(all(x==0 for x in row) or -enclose(edges[k+1]).log() < enclose(END)
                   for k,row in enumerate(panel_shifts))
        total+=fixed_shift

    if radial_residual is not None:
        total+=radial_residual.fixed_cost+radial_residual.coefficient_error
        template=[tuple(map(enclose,r)) for r in radial_residual.template]

    def radial_prices(values,row=None):
        response = values if multiple else [values[0]*a for a in eta]
        priced=[r+b for r,b in zip(response,xi,strict=True)]
        if radial_residual is None:
            return priced
        factor=2*row*enclose(1-radial_residual.tail/schedule[ci][1])
        return [p+factor*g for p,g in zip(priced,template[ste],strict=True)]

    if angular_rank is not None:
        from three_cell_radial_angular_rank_probe import make_rank_probe
        phase_prices,rank_prices=angular_rank
        assert len(phase_prices)==len(rank_prices)==2<=angle
        assert all(len(row)==3 and all(type(v) is int for v in row)
                   for row in (*phase_prices,*rank_prices))
    elif angular_gap is None:
        alpha_default,phase_prices=arb(0),()
    else:
        alpha_q,phase_prices=angular_gap
        assert rate==upper and 0<alpha_q<=1-rate*rate
        assert -enclose(edges[-2]).log() < enclose(END)
        assert all(len(row)==3 and all(type(v) is int for v in row) for row in phase_prices)
        assert 0<len(phase_prices)<=angle
        alpha_default=enclose(alpha_q)
    scale_mode=[arb(1) for _ in range(diag)]
    moments=[]
    phase_terms=[]
    rank_probes=[]
    for m,table in enumerate(psi,1):
        terms=[]
        use_gap=m<=len(phase_prices)
        if use_gap:
            row_mass=angular_row_mass(rate,diag,m)
            assert row_mass>0
            if angular_rank is None:
                alpha=alpha_default
                probe_m=None
            else:
                probe_m=make_rank_probe(rate,diag,m,row_mass,edges)
                rank_probes.append(probe_m)
                alpha=enclose(probe_m.alpha)
            scale_mode[m-1]=1-alpha
            centers=[arb(0) for _ in range(3)]
            energy=arb(0)
            tail_row=arb(0)
        for n,f in zip(range(m,polar+1,2),factors[m-1],strict=True):
            masses,tail,aa=quad[n-1]
            mean=[sum(a*b for a,b in zip(masses,column)) for column in zip(*table)]
            var=sum(sum(a*(b-mu.mid())**2 for a,b in zip(masses,column))
                    for column,mu in zip(zip(*table),mean))
            total+=aa*f*var+4*aa*tail*f*sum(abs(c-u) for c,u in zip(table[-1],mean))
            terms.append((n,mean,-2*f))
            if use_gap and n<=diag:
                centers=[v+aa*f*mu for v,mu in zip(centers,mean,strict=True)]
                energy+=aa*f*sum(sum(a*b*b for a,b in zip(masses,column,strict=True))
                                  for column in zip(*table,strict=True))
                tail_row+=aa*f*tail
        if use_gap:
            # Subtract the weighted variance of the signed template.
            total-=alpha*(energy-sum(u*u for u in centers)/row_mass)
            slopes=[arb(p)/SCALE for p in phase_prices[m-1]]
            if probe_m is not None:
                slopes=[q/row_mass.sqrt() for q in slopes]
            shifts=[u/row_mass for u in centers]
            tail_slopes=[2*alpha*(u-v)-a for u,v,a in zip(table[-1],shifts,slopes,strict=True)]
            total+=2*tail_row*sum(abs(a) for a in tail_slopes)

            # The full residual is PSD. Pay the dropped high polar degrees
            # in its tangent using A_tail <= D_tail and |h_m| <= 2.
            mass_tail=enclose(2*(1+rate)*rate**(polar+1))/(m*pi)**2
            maxima=[max(abs(v).upper() for v in col) for col in zip(*table,strict=True)]
            total+=mass_tail*sum(u*u+4*u for u in maxima)
            rank_response=None
            if probe_m is not None:
                template_m=[
                    sum(x*y for x,y in zip(probe_m.masses,col,strict=True))
                    -probe_m.center_coefficient*center
                    for col,center in zip(zip(*table,strict=True),centers,strict=True)
                ]
                total+=sum(a*a for a in template_m)
                rank_response=[2*p+arb(q)/SCALE for p,q in
                               zip(template_m,rank_prices[m-1],strict=True)]
                total+=2*sum(map(abs,rank_response))*(
                    probe_m.tail+abs(probe_m.center_coefficient)*tail_row)
            phase_terms.append((alpha,shifts,slopes,probe_m,rank_response))
        moments.append(terms)
    memo=None
    for ste,w0,w1,rw,c0,c1,guard,F,Fpp,g,gpp,hpp,F0,F1,g0,g1,h0,h1,ri,ci,*coords in panels:
        if variance_weights is not None:
            debit=enclose(variance_weights[ste])
            c0=c0-debit
            c1=c1-debit
        p0=p1=p_range=p_second=()
        if rank_probes:
            u0,u1=coords
            u=u0.union(u1)
            p0=tuple(probe.evaluate(u0) for probe in rank_probes)
            p1=tuple(probe.evaluate(u1) for probe in rank_probes)
            p_range=tuple(probe.evaluate(u) for probe in rank_probes)
            p_second=tuple(probe.evaluate(u,second=True) for probe in rank_probes)

        def ang(g, expand=False, probe_inputs=()):
            out=[]
            for m,terms in enumerate(moments):
                row=[sum(f*(psi[m][ste][i]-u[i])*g[n] for n,u,f in terms)
                     for i in range(3)]
                if m<len(phase_terms):
                    alpha,shifts,slopes,probe_m,rank_response=phase_terms[m]
                    row_weight=sum(f*g[n] for n,f in zip(range(m+1,diag+1,2),factors[m]))
                    base=(arb(m+1)/3).sin_pi() if expand else arb(0)
                    row=[a+row_weight*(2*alpha*(u-v+base)-price)
                         for a,u,v,price in zip(row,psi[m][ste],shifts,slopes,strict=True)]
                    if probe_m is not None:
                        density=probe_inputs[m]-probe_m.center_coefficient*row_weight
                        row=[x-density*y for x,y in zip(row,rank_response,strict=True)]
                if angular_panel_shift is not None and m==0:
                    bin_density=sum(f*g[n] for n,f in zip(range(1,diag+1,2),factors[0]))
                    row=[a+bin_density*shift for a,shift in zip(row,panel_shifts[ste],strict=True)]
                out.append(row)
            return out
        # Before expanding the square the extra diagonal debit is nonpositive.
        # The unexpanded linear coefficient therefore gives a valid width guard.
        AA=ang(g,probe_inputs=p_range)
        radius=width_radius(guard,radial_prices(F,c0.union(c1)),AA)
        U=enclose(min(3*radius,Q(4,3)) if radius else Q(4,3))
        V=enclose(min(radius,Q(2,3)) if radius else Q(2,3))
        # Fixed feasible width p on the panel: the row term is affine in sqrt(t).
        # Therefore L below bounds |d²F/du²|, using the same width radius.
        L=U*(max(abs(v).upper() for v in Fpp) if multiple else abs(Fpp[0])*max(abs(e).upper() for e in eta))
        diagonal_curvature = (
            [v*a for v,a in zip(hpp,scale_mode,strict=True)] if phase_terms else hpp
        )
        L+=sum(abs(h)*min(arb(3),(m*pi*U).upper())
               for m,h in enumerate(diagonal_curvature,1))
        L+=sum(sum(abs(x) for x in h)*min(arb(2),(m*pi*V).upper())
               for m,h in enumerate(ang(gpp,expand=True,probe_inputs=p_second),1))
        widths,grid,mesh=width_table(radius,width,diag,angle)
        def support(C,D,F,G,P):
            co=ang(G,expand=True,probe_inputs=P)
            if phase_terms:
                D=[v*mult for v,mult in zip(D,scale_mode,strict=True)]
            rr=[[-price,C,*D] for price in radial_prices(F,C)]
            for m,L in enumerate(co,1):
                for i,p in enumerate(L):
                    rr[i].append(p)
            H=[dot_upper(a,widths) for a in rr]
            curvatures=width_curvatures(radius,width,diag,angle)
            curvature_coeffs=[[-2*C,*[-2*x for x in D],
                               *[(m*pi)**2*v[i] for m,v in enumerate(co,1)]] for i in range(3)]
            dual_scale=2**24
            mesh_scale=int(((mesh*mesh/8)*dual_scale).upper().ceil().unique_fmpz())
            B=[]
            assert 0 < mesh_scale < dual_scale
            for row in curvature_coeffs:
                maxbend=np.maximum(dot_upper(row,curvatures),0)
                # The quotient product is bounded by maxbend and the
                # remainder product is bounded by dual_scale squared.
                quotient,remainder=np.divmod(maxbend,dual_scale)
                B.append(quotient*mesh_scale+
                         (remainder*mesh_scale+(dual_scale-1))//dual_scale)
            assert all(max(abs(int(x.min())),abs(int(x.max())))+int(y.max()) < 2**61
                       for x,y in zip(H,B))
            maximum=arb(int(np.max(sum((a+b)[v] for a,b,v in zip(H,B,grid)))))/TABLE_SCALE**2
            return maximum
        key0=(ste,radius,ri,ci)
        key1=(ste,radius,ri,ci)
        if memo is not None and memo[0]==key0:
            s0=memo[1]
        else:
            s0=support(c0,h0,F0,g0,p0)
        s1=support(c1,h1,F1,g1,p1)
        memo=(key1,s1)
        total+=(w0*s0+w1*s1+rw*L).upper()
    num,ex=total.upper().man_exp()
    return idx, Q(int(num))*Q(2)**int(ex)
