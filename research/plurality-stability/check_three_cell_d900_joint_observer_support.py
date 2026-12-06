"""Directed support of the .920 axial head with shared residual probes."""

from fractions import Fraction as Q
from math import factorial
from flint import arb
import numpy as np

from check_three_cell_d900_joint_moment_0920 import N, R, directions
from check_three_cell_d900_positive_upper_right_0920 import verified_radial_row
from check_three_cell_radial_angular_price_band import END, TABLE_SCALE
from check_three_cell_radial_angular_price_cell import dyad, q as polar_coefficient
from check_three_cell_radial_angular_price_secants import prepare, dot_upper
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_signed_angular_gamma_split import amplitude
from three_cell_radial_angular_rank_probe import make_rank_probe, verified_rank_entry

DIAGONAL=186
DEN=2**64
LAM=(Q(".804"),Q(".799"))


def width_dyad(value):
    scaled=value*TABLE_SCALE
    center=int(float(scaled.mid()))
    a,b=center-2,center+2
    assert arb(a)<scaled and scaled<arb(b)
    return a,b


def squared(x):
    return x*x


def steps(packet,edges):
    own=tuple(map(Q,packet["edges"]))
    rows=tuple(tuple(tuple(map(Q,u)) for u in block) for block in packet["directions"])
    assert len(rows)==3 and all(len(block)==len(own)-1 for block in rows)
    assert all(len(u)==3 for block in rows for u in block)
    assert all(sum(u)==0 for u in rows[0])
    assert all(sum((a-b)*u[i] for a,b,u in zip(own[:-1],own[1:],rows[0],strict=True))==0
               for i in range(3))
    ix=[]
    j=0
    for top,bottom in zip(edges[:-1],edges[1:],strict=True):
        while top<=own[j+1]:
            j+=1
        assert own[j]>=top and bottom>=own[j+1]
        ix.append(j)
    return tuple(tuple(rows[m][j] for j in ix) for m in range(3))


def radial_laguerre_polynomials(edges, radial, theta):
    abscissa=[-enclose(e).log() for e in edges[:-1]]
    ends=[]
    for e,t in zip(edges[:-1],abscissa,strict=True):
        seq=laguerre_values(t,N)
        ends.append(tuple(enclose(e)*(seq[j-1]-seq[j]) for j in range(1,N+1)))
    ends.append((arb(0),)*N)
    moments=[tuple(sum(enclose(u)*(b[j]-a[j]) for a,b,u in zip(ends[:-1],ends[1:],col,strict=True))
                   for j in range(N)) for col in zip(*radial,strict=True)]
    probes=directions()
    coeffs=[]
    error=[]
    for row in moments[:2]:
        head=[sum(enclose(a)*b for a,b in zip(probe,row,strict=True)) for probe in probes]
        shift=[sum(enclose(a)*b for a,b in zip(tr,head,strict=True)) for tr in theta]
        coeff=[-enclose(R**(2*(j+1)))*val+
               sum(enclose(col[j])*q for col,q in zip(probes,shift,strict=True))
               for j,val in enumerate(row)]
        new=[int((val.mid()*DEN).floor().unique_fmpz()) for val in coeff]
        error.append([val-enclose(Q(num,DEN)) for val,num in zip(coeff,new,strict=True)])
        coeffs.append(new)
    coeffs.append([-a-b for a,b in zip(*coeffs,strict=True)])
    error.append([-a-b for a,b in zip(*error,strict=True)])
    rounded=(arb(2)/3*sum(v.abs_upper()**2 for row in error for v in row)).sqrt().upper()
    return tuple(tuple(x) for x in coeffs),rounded


def angular_coefficients(row,gm,fm,df,rm,rank,lam):
    """Express R_m u on every panel using gamma densities and a rank polynomial."""
    al=enclose(rank.alpha)
    mu=tuple(tuple(sum(a*enclose(b) for a,b in zip(weights,col,strict=True))
                   for col in zip(*row,strict=True)) for weights in gm)
    mean=tuple(sum(a*b for a,b in zip(x[:len(df)],df,strict=True))/rm for x in zip(*mu,strict=True))
    probe_weights=[a-rank.center_coefficient*
                   sum(f*weights[j] for f,weights in zip(df,gm))
                   for j,a in enumerate(rank.masses)]
    coeff=tuple(enclose(lam)*sum(a*enclose(b) for a,b in zip(probe_weights,col,strict=True))
                for col in zip(*row,strict=True))
    rows=[]
    for u in row:
        here=tuple(tuple(
            f*(enclose(x)-q+
               (al*(bar-enclose(x))-rank.center_coefficient*p if n<len(df) else 0))
            for x,q,bar,p in zip(u,prior,mean,coeff,strict=True))
            for n,(f,prior) in enumerate(zip(fm,mu,strict=True)))
        rows.append(here)
    return tuple(rows),coeff

def spectral_density(record,mode,factors,column_mass,gamma_orders):
    """Coefficients of a centered finite gamma-row feature in the polar densities."""
    assert Q(record["rate"])==R and record["order"]==DIAGONAL
    m=record["harmonic"]
    assert m in (1,2) and gamma_orders[0]==m
    std=[x.sqrt() for x in amplitude(R,m,DIAGONAL)[0]]
    vector=tuple(enclose(Q(a,record["direction_den"])) for a in record["direction"][mode])
    assert len(vector)==len(std)
    shift=sum(a*b for a,b in zip(vector,std,strict=True))/column_mass
    result=[]
    for j,(f,n) in enumerate(zip(factors,gamma_orders,strict=True)):
        coef=f*(vector[j]/std[j]-shift) if n<=DIAGONAL else arb(0)
        result.append(coef)
    return tuple(result)


class ObserverSupport:
    """Continuum support on the same balanced width profile for all features."""

    def __init__(self,width_order,radial_order,polar,packets,price,*,
                 spectral=(),shape_harmonic=0,higher_probe=None):
        assert not shape_harmonic or 8<=shape_harmonic<=polar
        assert higher_probe is None or shape_harmonic
        self.shape_harmonic=shape_harmonic
        self.higher_harmonic=8 if higher_probe is not None else 2
        if higher_probe is not None:
            assert len(higher_probe)==self.higher_harmonic-2
        assert polar>=DIAGONAL
        self.pi=arb.pi()
        self.mesh=width_order
        self.widths=self.width_table(width_order,self.higher_harmonic,bool(shape_harmonic))
        self.shape_panel=[]
        if shape_harmonic:
            self.shape_widths=self.shape_width_table(width_order,shape_harmonic)
        self.grid=np.asarray([(i,j,width_order-i-j)for i in range(width_order+1)
                              for j in range(width_order+1-i)]).T
        edges=tuple(sorted({Q(x) for p in packets for x in p["edges"]}|{Q(0),Q(1)},reverse=True))
        assert -enclose(edges[-2]).log()<enclose(END)
        self.count=len(packets)+len(spectral)
        theta=tuple(tuple(map(Q,row)) for row in price["theta"])
        c,e=(Q(price[k]) for k in ("c","tail"))
        sharp=verified_radial_row(c,e,theta)
        rows=[steps(p,edges) for p in packets]
        radial=[radial_laguerre_polynomials(edges,u[0],theta) for u in rows]
        polys=tuple(tuple(x*DEN for x in p) for p in directions())
        polys+=tuple(tuple(col) for pol,_ in radial for col in pol)
        panels,quad,poly_tail,factors,_=prepare(R,R,Q(1),polys,DEN,edges,
                               ((Q(0),Q(1)),),radial_order,polar,2,True)
        if shape_harmonic:
            all_factors=list(factors)+[tuple(polar_coefficient(k,m)/(m*self.pi)**2
                                          for k in range(m,polar+1,2))
                           for m in range(3,shape_harmonic+1)]
            all_degrees=[tuple(range(m,polar+1,2))for m in range(1,shape_harmonic+1)]
            # Keep every selected harmonic on all the retained polar degrees.
            # The omitted tail of the diagonal is positive before subtracting the reference.
            retained_tail=sum(a*quad[k-1][1]*quad[k-1][2]
                              for row,ns in zip(all_factors,all_degrees,strict=True)
                              for a,k in zip(row,ns,strict=True))
            harmonic_tail=sum(polar_coefficient(k,m)/(m*self.pi)**2*quad[k-1][2]
                              for m in range(shape_harmonic+1,polar+1)
                              for k in range(m,polar+1,2))
            degree_tail=enclose((1+R)*R**(polar+1))/3
            assert all(not origin for _,high,_,origin in sharp if high is None or high>END)
            radial_tail=enclose(c)*max(d.upper()for _,high,d,_ in sharp if high is None or high>END)
            self.shape_tail=(3*(retained_tail+harmonic_tail+degree_tail)
                             +2*radial_tail*(-enclose(END)).exp()/3).upper()
            # The two signed diagonal terms are sin^2(m*pi*p)-2b sin(m*pi*p)+b^2.
            # Their absolute second derivative is at most 4(m*pi)^2.
            angular_bend=sum(2*(m*self.pi)**2*sum(a*quad[k-1][2]for a,k in zip(row,ns,strict=True))
                             for m,(row,ns) in enumerate(zip(all_factors,all_degrees,strict=True),1))
            radial_row_mass=arb(0)
            for low,high,d,near in sharp:
                u=enclose(low)
                v=enclose(high) if high is not None else None
                if near:
                    a=arb(3)/2
                    radial_row_mass+=d*(u.gamma_upper(a)-(v.gamma_upper(a)if v is not None else arb(0)))
                else:
                    radial_row_mass+=d*((-u).exp()-((-v).exp() if v is not None else arb(0)))
            self.shape_bend=(2*enclose(c)*radial_row_mass+angular_bend).upper()
        self.poly_tail=poly_tail
        self.tail_e=(-arb(int(END))).exp()
        self.gamma=[]
        self.angular_mass=[]
        self.angular_tail=[]
        self.rank=[]
        self.rank_norm=[]
        angular=[]
        self.alpha=enclose(c-e)
        for m in (1,2):
            nm=tuple(range(m,polar+1,2))
            f=factors[m-1]
            gm=tuple(quad[k-1][0] for k in nm)
            alpha=tuple(q*quad[k-1][2] for q,k in zip(f,nm,strict=True))
            mf=tuple(a for a,n in zip(alpha,nm,strict=True) if n<=DIAGONAL)
            mass=sum(mf)
            rank=make_rank_probe(R,DIAGONAL,m,mass,edges)
            self.gamma.append(nm)
            self.angular_mass.append(mass)
            self.angular_tail.append(sum(a*quad[k-1][1] for a,k in zip(mf,nm)).upper())
            self.rank.append(rank)
            entry,_,_=verified_rank_entry(R,m)
            factor2=enclose(Q("1.001")*Q(entry["increment"])/Q(entry["finite"]))*2/(m*self.pi)**2
            l2=sum(Q(a,2**24)**2*R**(m+2*j)for j,a in enumerate(entry["direction"]))
            self.rank_norm.append((factor2*enclose(l2)).sqrt().upper())
            angular.append([angular_coefficients(u[m],gm,f,mf,mass,rank,LAM[m-1]) for u in rows])
        if shape_harmonic:
            self.shape_bend+=sum(4*(m*self.pi)**2*enclose(rank.alpha)*mass
                                for m,(rank,mass) in enumerate(zip(self.rank,self.angular_mass,strict=True),1))
            self.higher_norm=arb(0)
            self.higher_l1=[arb(0)]*self.higher_harmonic
            higher=[]
            for m,U in enumerate(higher_probe or (),3):
                assert len(U)==len(edges)-1 and all(len(row)==3 for row in U)
                ns=all_degrees[m-1]
                weighted=all_factors[m-1]
                inner=[]
                for n,f in zip(ns,weighted,strict=True):
                    mu,_,a=quad[n-1]
                    average=tuple(sum(w*enclose(x) for w,x in zip(mu,col,strict=True))
                                  for col in zip(*U,strict=True))
                    norm=sum(w*squared(enclose(u)-v) for w,vec in zip(mu,U,strict=True)
                             for u,v in zip(vec,average,strict=True))
                    self.higher_norm+=f*a*norm
                    maximum=sum(max((enclose(row[j])-v).abs_upper() for row in U)
                                for j,v in enumerate(average))
                    self.higher_l1[m-1]+=f*a*maximum
                    inner.append((n,f,average))
                higher.append((m,U,inner))
            self.higher_tail=sum(
                f*quad[n-1][2]*quad[n-1][1]*
                sum(max((enclose(row[j])-v).abs_upper()for row in U) for j,v in enumerate(average))
                for _,U,inner in higher for n,f,average in inner)
        features=[]
        for record,mode,label in spectral:
            assert mode in (0,1) and 0<=label<3
            k=record["harmonic"]-1
            coeff=spectral_density(record,mode,factors[k],self.angular_mass[k],self.gamma[k])
            features.append((k,label,coeff))
        self.panel=[]
        for data in panels:
            ste,w0,w1,rw,_,_,_,_,p2,_,g2,_,F0,F1,g0,g1,_,_,ri,_,x0,x1=data
            _,_,d,near=sharp[ri]
            x=x0.union(x1)
            rawrank=[tuple(r.evaluate(a) for r in self.rank) for a in (x0,x1)]
            rr2=[r.evaluate(x,second=True).abs_upper() for r in self.rank]
            ds=[self.alpha*d*(a if near else 1) for a in (x0,x1)]
            mode0=[sum(f*g0[k] for f,k in zip(row,nm) if k<=DIAGONAL)
                   for row,nm in zip(factors,self.gamma)]
            mode1=[sum(f*g1[k] for f,k in zip(row,nm) if k<=DIAGONAL)
                   for row,nm in zip(factors,self.gamma)]
            mode2=[sum(f*g2[k] for f,k in zip(row,nm) if k<=DIAGONAL).abs_upper()
                   for row,nm in zip(factors,self.gamma)]
            nodes=[]
            for F,g,X,D,M in zip((F0,F1),(g0,g1),rawrank,ds,(mode0,mode1),strict=True):
                observers=[]
                for j,u in enumerate(rows):
                    radial_response=tuple(F[2+3*j+i]+D*enclose(u[0][ste][i]) for i in range(3))
                    responses=[radial_response]
                    for m in range(2):
                        table,rankc=angular[m][j]
                        responses.append(tuple(
                            sum(row[i]*g[n] for n,row in zip(self.gamma[m],table[ste],strict=True))
                            +rankc[i]*X[m] for i in range(3)))
                    observers.append(tuple(responses))
                for k,label,coef in features:
                    a=sum(c*g[n] for c,n in zip(coef,self.gamma[k],strict=True))
                    observers.append(tuple(tuple(a if (m==k+1 and i==label) else arb(0)
                                                 for i in range(3)) for m in range(3)))
                nodes.append((F[:2],X,M,tuple(observers)))
            observer_curvature=[]
            for j in range(len(rows)):
                value=sum(z.abs_upper() for z in p2[2+3*j:5+3*j])
                for m in range(2):
                    table,rankc=angular[m][j]
                    value+=2*sum(sum(a.abs_upper() for a in row)*g2[n].abs_upper()
                                 for n,row in zip(self.gamma[m],table[ste],strict=True))
                    value+=2*rr2[m]*sum(b.abs_upper() for b in rankc)
                observer_curvature.append(value)
            for k,_,coef in features:
                observer_curvature.append(2*sum(c.abs_upper()*g2[n].abs_upper()
                                               for c,n in zip(coef,self.gamma[k],strict=True)))
            self.panel.append((w0,w1,rw,tuple(nodes),tuple(z.abs_upper()for z in p2[:2]),
                               mode2,rr2,tuple(observer_curvature)))
            if shape_harmonic:
                shape_nodes=[]
                high_nodes=[]
                for x,g,mode in ((x0,g0,mode0),(x1,g1,mode1)):
                    shape_nodes.append((enclose(c)*d*(x if near else 1),
                        *(sum(f*g[n]for f,n in zip(row,ns,strict=True))
                          for row,ns in zip(all_factors,all_degrees,strict=True)),
                        *(-enclose(u.alpha)*v for u,v in zip(self.rank,mode,strict=True))))
                    high_nodes.append(tuple(tuple(sum(
                        f*g[n]*(enclose(U[ste][i])-v[i]) for n,f,v in inner)
                        for i in range(3)) for m,U,inner in higher))
                curvature=(3*sum(sum(f*g2[n].abs_upper() for f,n in zip(row,ns,strict=True))
                                 for row,ns in zip(all_factors,all_degrees,strict=True))
                           +12*sum(enclose(rank.alpha)*v for rank,v in zip(self.rank,mode2,strict=True)))
                high_curvature=sum(sum(f*g2[n].abs_upper()*(enclose(U[ste][i])-v[i]).abs_upper()
                                       for n,f,v in inner for i in range(3))
                                   for _,U,inner in higher)
                self.shape_panel.append((tuple(shape_nodes), curvature.upper(),
                                         tuple(high_nodes),high_curvature.upper()))
        self.observer_tail=[]
        self.observer_sin_l1=[]
        for j,u in enumerate(rows):
            for m in (1,2):
                block,rankc=angular[m-1][j]
                nm=self.gamma[m-1]
                norms=[sum(max(x[k][i].abs_upper() for x in block)*
                           quad[n-1][2] for k,n in enumerate(nm))+
                       v.abs_upper()*self.rank_norm[m-1]
                       for i,v in enumerate(rankc)]
                self.observer_sin_l1.append(sum(norms))
            poly_err=sum(poly_tail[2+3*j:5+3*j])*arb(2)/3
            # The physical row is constant for t >= END, including outside
            # the finite integration grid.
            assert all(not origin for _,high,_,origin in sharp if high is None or high>END)
            row_tail=max(d.upper() for _,high,d,_ in sharp if high is None or high>END)
            mass_tail=self.alpha*row_tail*self.tail_e
            step_err=mass_tail*sum(abs(enclose(x)) for x in u[0][-1])
            err=poly_err+step_err+radial[j][1]
            for m in (1,2):
                block,rankc=angular[m-1][j]
                err+=2*sum(max(x[k][i].abs_upper() for x in block)*
                           quad[n-1][2]*quad[n-1][1] for k,n in enumerate(self.gamma[m-1]) for i in range(3))
                err+=2*self.rank[m-1].tail*sum(q.abs_upper() for q in rankc)
                coefficient=enclose(2*(1+R)*R**(polar+1))/(m*self.pi)**2
                err+=4*coefficient*enclose(sum(max(abs(col[i]) for col in u[m]) for i in range(3)))
            self.observer_tail.append(err.upper())
        for k,_,coef in features:
            size=[c.abs_upper()*quad[n-1][2] for c,n in zip(coef,self.gamma[k],strict=True)]
            self.observer_sin_l1.extend(sum(size) if k==m else arb(0) for m in range(2))
            self.observer_tail.append((2*sum(s*quad[n-1][1] for s,n in
                                             zip(size,self.gamma[k],strict=True))).upper())

    @staticmethod
    def width_table(n,h=2,safe=False):
        wp=tuple(enclose(Q(k,n)) for k in range(n+1))
        basis=[wp]
        for m in range(1,h+1):
            center=enclose(Q(m,3)).sin_pi() if m<=2 else arb(0)
            basis.append(tuple((m*x).sin_pi()-center for x in wp))
        round_width=width_dyad if safe else dyad
        return np.array([[round_width(a)for a in row]for row in basis],dtype=np.int64).transpose(0,2,1)

    @staticmethod
    def shape_width_table(n,h):
        wp=tuple(enclose(Q(k,n))for k in range(n+1))
        basis=[tuple(squared(v-enclose(Q(1,3))) for v in wp)]
        base=[enclose(Q(m,3)).sin_pi() for m in range(1,h+1)]
        basis.extend(tuple(squared((m*x).sin_pi())-squared(b) for x in wp)
                     for m,b in enumerate(base,1))
        basis.extend(tuple(squared((m*x).sin_pi()-base[m-1]) for x in wp)for m in (1,2))
        result=np.array([[width_dyad(a)for a in row]for row in basis],dtype=np.int64).transpose(0,2,1)
        return result

    def upper(self,v,xi,diagnostics=None,*,shape=Q(0),higher=Q(0)):
        sv,hv=enclose(shape),enclose(higher)
        assert not higher or self.higher_harmonic>2
        assert shape>=0 and (not shape or self.shape_harmonic)
        assert len(v)==16+self.count
        a,b,c,d=map(enclose,v[:4])
        linear=((a,c),(arb(0),arb(0)),(-b,-d))
        xi=tuple(map(enclose,xi))
        weights=tuple(map(enclose,v[16:]))
        ranks=[tuple(map(enclose,v[10+3*m:13+3*m])) for m in range(2)]
        amps=[tuple(enclose(a)/mass.sqrt()-rank.center_coefficient*b for a,b in
                    zip(v[4+3*m:7+3*m],ranks[m],strict=True))
              for m,(mass,rank) in enumerate(zip(self.angular_mass,self.rank,strict=True))]
        rc=tuple(sum(a.abs_upper() for a in col) for col in zip(*linear,strict=True))
        aw=tuple(sum(a.abs_upper() for a in row) for row in amps)
        bw=tuple(sum(a.abs_upper() for a in row) for row in ranks)
        support_sum=sum(xi)/3
        radial_error=arb(0)
        panel_sine_l1=[arb(0),arb(0)]
        shape_panels=self.shape_panel if self.shape_harmonic else [( ((),()),arb(0),((),()),arb(0))]*len(self.panel)
        for main,(shape_nodes,shape_curv,high_nodes,high_curv) in zip(self.panel,shape_panels,strict=True):
            w0,w1,rw,nodes,p2,M2,r2,L2=main
            top=[]
            sine_l1_nodes=[]
            for (F,X,M,observers),D,V in zip(nodes,shape_nodes,high_nodes,strict=True):
                coeff=[[a*F[0]+b*F[1]-x for (a,b),x in zip(linear,xi,strict=True)]]
                coeff.extend([list(a*w+b*z for a,b in zip(row,col,strict=True))
                              for row,col,w,z in zip(amps,ranks,M,X,strict=True)])
                for q,response in zip(weights,observers,strict=True):
                    for mode,block in enumerate(response):
                        for i,c in enumerate(block):
                            coeff[mode][i]+=q*c
                sine_l1_nodes.append(tuple(sum(x.abs_upper() for x in row) for row in coeff[1:]))
                values=np.zeros(self.mesh+1,dtype=np.int64)
                if shape:
                    values=dot_upper(tuple(sv*d for d in D),self.shape_widths)
                if higher:
                    coeff.extend([[hv*v for v in row]for row in V])
                else:
                    coeff.extend([[arb(0)]*3 for _ in range(self.higher_harmonic-2)])
                terms=[dot_upper(tuple(col),self.widths)+values for col in zip(*coeff,strict=True)]
                assert sum(max(abs(int(row.min())),abs(int(row.max()))) for row in terms)<2**62
                support=int(np.max(sum(row[idx] for row,idx in zip(terms,self.grid,strict=True))))
                top.append(arb(support)/TABLE_SCALE**2)
            bend=sum(a*b for a,b in zip(rc,p2,strict=True))
            bend+=2*sum(a*y+b*z for a,b,y,z in zip(aw,bw,M2,r2,strict=True))
            bend+=sum(q.abs_upper()*extra for q,extra in zip(weights,L2,strict=True))
            bend+=sv*shape_curv+hv.abs_upper()*high_curv
            support_sum+=(w0*top[0]+w1*top[1]).upper()
            radial_error+=(rw*bend).upper()
            for m,(alpha,beta) in enumerate(zip(*sine_l1_nodes,strict=True)):
                panel_sine_l1[m]+=(w0*alpha+w1*beta+rw*bend/2).upper()
        tail_error=sum(a*b for a,b in zip(rc,self.poly_tail[:2],strict=True))
        tail_error+=2*sum(a*y+b*z.tail for a,b,y,z in zip(aw,bw,self.angular_tail,self.rank,strict=True))
        tail_error+=self.tail_e*sum(x.abs_upper() for x in xi)
        tail_error+=sum(q.abs_upper()*z for q,z in zip(weights,self.observer_tail,strict=True))
        global_sine_l1=[
            a*mass+b*rank+sum(q.abs_upper()*self.observer_sin_l1[2*j+m]
                              for j,q in enumerate(weights))
            for m,(a,b,mass,rank) in enumerate(zip(aw,bw,self.angular_mass,self.rank_norm,strict=True))]
        width_error=sum(((m+1)*self.pi)**2*min(g.upper(),p.upper())
                        for m,(g,p) in enumerate(zip(global_sine_l1,panel_sine_l1,strict=True)))
        # The three grid vertices of an elementary width triangle have
        # pairwise squared distance 2/mesh^2. Their barycentric coordinate
        # variances add to at most 2/(3*mesh^2). The common shape curvature
        # thus costs shape_bend/(3*mesh^2), rather than shape_bend/(8*mesh^2).
        if self.shape_harmonic:
            width_error+=((arb(8)/3)*sv*self.shape_bend+
                          hv.abs_upper()*sum(((m+1)*self.pi)**2*a for m,a in enumerate(self.higher_l1)))
            tail_error+=sv*self.shape_tail+hv.abs_upper()*self.higher_tail
        width_error/=8*self.mesh**2
        if diagnostics is not None:
            diagnostics.update(node_support=support_sum.upper(),radial_error=radial_error.upper(),
                               tail_error=tail_error.upper(),width_error=width_error.upper())
        return (support_sum+radial_error+tail_error+width_error).upper()
