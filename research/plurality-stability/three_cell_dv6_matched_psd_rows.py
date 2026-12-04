"""Nodal width and radial interpolation for the matched DV6 support matrix."""

from fractions import Fraction
from functools import lru_cache
from math import factorial

from flint import arb, arb_mat, arb_poly, ctx


def rat(value):
    frac = Fraction(value)
    return arb(frac.numerator)/frac.denominator


def interval(box, default):
    return rat(default) if box is None else rat(box[0]).union(rat(box[1]))


def laguerre(t, order):
    values = [arb(1), 1-t]
    for j in range(1, order):
        values.append(((2*j+1-t)*values[j]-j*values[j-1])/(j+1))
    return values


def squares(values):
    return sum(a*a for a in values)


@lru_cache(maxsize=3)
def width_data(mesh, order, harmonics):
    """Use one representative per S3 orbit, omitting only the exact zero."""
    triples = [(i,j,mesh-i-j) for i in range(mesh+1) for j in range(min(i,mesh-i)+1)
               if mesh-i-j <= j and not i == j == mesh-i-j]
    basis = ([1/arb(3).sqrt()]*3,
             [1/arb(2).sqrt(), -1/arb(2).sqrt(), arb(0)],
             [1/arb(6).sqrt(), 1/arb(6).sqrt(), -2/arb(6).sqrt()])
    z = [arb(i)/mesh-arb(1)/3 for i in range(mesh+1)]
    freq = [m*arb.pi() for m in range(1, order+1)]
    b = [(arb(m)/3).sin_pi()/freq[m-1] for m in range(1,order+1)]
    delta = [[(arb(m*i)/mesh).sin_pi()/freq[m-1]-b[m-1]
              for i in range(mesh+1)] for m in range(1,order+1)]
    dsum = [[sum(delta[m][i] for i in p) for m in range(order)] for p in triples]
    dsq = [[squares(delta[m][i] for i in p) for m in range(order)] for p in triples]
    norms = [squares(z[i] for i in p) for p in triples]
    # The label-common radial coordinate is identically zero.
    common = [[dsum[i][m]/arb(3).sqrt() for i in range(len(triples))]
              for m in range(harmonics)]
    standard = []
    for mode in basis[1:]:
        data = [z]+delta[:harmonics]
        standard.append(arb_mat([[sum(mode[k]*vals[p[k]] for k in range(3)) for p in triples]
                                for vals in data]))
    return b, arb_mat(dsum), arb_mat(dsq), norms, arb_mat(common), standard


def verify_row(record, width_mesh, t_band=None,r_band=None,a_band=None, diagonal=48):
    ctx.prec = 100
    r = interval(r_band,record['r'])
    t = interval(t_band,record['t'])
    a = interval(a_band,record['alpha'])
    d = 1-r*r
    k = r*r/d
    J, N = record['J'], record['N']
    assert diagonal >= N
    assert a > 0 and t >= 0 and r > 0 and d > 0
    assert len(record['balance']) == J+sum((j+1)//2 for j in range(1,N+1))
    b, dsum, dsq, norms, common, standard = width_data(width_mesh,diagonal,N)

    L0 = arb_mat([[arb(x)/record['den'] for x in row] for row in record['L0']])
    L1 = arb_mat([[arb(x)/record['den'] for x in row] for row in record['L1']])
    assert L0.det().abs_lower() > 0 and L1.det().abs_lower() > 0
    A, B1, B2 = L0*common, L1*standard[0], L1*standard[1]

    # T maps the z and angular increments into their polar feature slots.
    radial = laguerre(t.mid(),J)
    # Avoid compositional blowup in the Laguerre recurrence on radial intervals.
    # L_j'=-sum_{k<j} L_k and |L_k(x)|<=exp(x/2) for x>=0.
    laguerre_error = t.rad()*(t.upper()/2).exp()
    radial = [value+arb(0,(j*laguerre_error).upper()) for j,value in enumerate(radial)]
    price = [arb(x)/record['den'] for x in record['balance']]
    transform = []
    for j in range(1,J+1):
        transform.append([r**j*radial[j]-price[j-1]]+[arb(0)]*N)
    diag = [arb(0)]*diagonal
    variance = [arb(0)]*diagonal
    square_curvature = arb(0)
    for n in range(1,diagonal+1):
        gam = (1+arb(n)/2).gamma()
        mu = (t/d)**(arb(n)/2)*(-k*t).exp()/(d*gam)
        for m in range(1 if n%2 else 2,n+1,2):
            beta = 2*d*r**n*gam**2/(factorial((n-m)//2)*factorial((n+m)//2))
            coeff = beta*mu
            diag[m-1] += coeff
            if n<=N:
                variance[m-1] += coeff
                g = beta.sqrt()*mu
                transform.append([-price[len(transform)]]+
                                 [g if j == m else arb(0) for j in range(1,N+1)])
                square_curvature += (g*m*arb.pi())**2
    T = arb_mat(transform)
    common_features = arb_mat([[row[j] for j in range(1,N+1)] for row in transform])*common
    standard_features = [T*row for row in standard]
    epi = r**(2*J+2)*(1+1/d)*min(t.sqrt().upper(),arb(1))
    csum = dsum*arb_mat([[-2*q*v] for q,v in zip(diag,b,strict=True)])
    csq = dsq*arb_mat([[s-q] for s,q in zip(variance,diag,strict=True)])

    # Q and H depend on width only at the exact nodes. Use separate directed
    # lower and upper values even when the rate or radial parameter is a band.
    all_nodes = len(norms)
    h2 = [squares(M[i,j] for M in (A,B1,B2) for i in range(M.nrows())).upper()
          for j in range(all_nodes)]
    q2 = [squares(M[i,j] for M in (common_features,*standard_features) for i in range(M.nrows())).upper()
          for j in range(all_nodes)]
    worst = arb(0)
    min_cost = None
    for j,c in enumerate(norms):
        cost = (csum[j,0]+csq[j,0]-epi*c).lower()
        if not cost > 0:
            raise ArithmeticError(f"Node {j} has nonpositive truncated cost")
        if not q2[j] > 0:
            continue
        x = (cost/(a.upper()*q2[j].sqrt())).lower()
        excess = max(arb(0),x-1)
        clipped = max(arb(0),(1-excess*excess).upper())
        bound = (clipped*h2[j]/cost).upper()
        worst = max(worst,bound)
        min_cost = cost if min_cost is None else min(min_cost,cost)
    # Interpolate 2*theta.G/a - C/a^2, which is not the clipped ratio.
    # Each coordinate Hessian of -C has lower bound -2*sum(diag).
    error = (arb(3)/(8*width_mesh**2) *
             (2*square_curvature.sqrt()/a.lower() + 2*sum(diag)/a.lower()**2)).upper()
    return worst,error,all_nodes,min_cost,T


class RadiusErrors:
    def __init__(self,r,a,J,N,diag,shift):
        self.r=rat(r)
        self.alpha=rat(a)
        self.J=J
        self.N=N
        self.diag=diag
        self.d=1-self.r**2
        self.iv=1/self.d
        self.pi=arb.pi()
        self.eps=self.r**(2*J+2)*(1+self.iv)
        self.shift=shift
        self.beta_s=[]
        self.gamma_w=[]
        self.head_cols=[]
        self.diag_second=[]
        self.remnant_bound=[]
        self.shift_n2=sum(x*x for x in shift)
        for n in range(1,diag+1):
            gam=(1+arb(n)/2).gamma()
            b_list=[]
            self.gamma_w.append(2/(gam*self.d**(1+arb(n)/2)))
            head_s, diag_h, main_b=arb(0),arb(0),arb(0)
            for m in range(2 if n%2==0 else 1,n+1,2):
                beta=2*self.d*self.r**n*gam**2/(factorial((n-m)//2)*factorial((n+m)//2))
                b_list.append(beta)
                angular_baseline=abs((m*self.pi/3).sin())/(m*self.pi)
                if n<=N:
                    # Sum_i |Δ_m| ≤6/(pi*m), and sum_i Δ_m^2≤12/(pi*m)^2.
                    diag_h+=beta*12*angular_baseline/(self.pi*m)
                    head_s+=beta*12/(self.pi*m)**2
                    main_b+=beta*(self.pi*m)**2
                else:
                    diag_h+=beta*3/(self.pi*m)**2
            self.beta_s.append(b_list)
            self.head_cols.append(head_s)
            self.diag_second.append(diag_h)
            self.remnant_bound.append(main_b)

    def radius(self,left,right):
        # s=sqrt(t); both endpoints rational and the interval avoids the kink of w.
        x=rat(left).union(rat(right)).nonnegative_part()
        t=x*x
        g=4*x*(-t/2).exp()
        base=abs(g*(-3+2*t)).upper()
        d1=abs(g*(3-4*t)).upper()
        d2=abs(g*2*t).upper()
        rad_bounds=[self.r**j*(base+d1*j+d2*j*(j-1)/2) for j in range(1,self.J+1)]
        radial_n=(sum(b*b for b in rad_bounds)*arb(2)/3).sqrt()
        shift_n=base*(self.shift_n2*arb(2)/3).sqrt()
        di=arb(0); an=arb(0)
        for n in range(1,self.diag+1):
            gg=self.gamma_w[n-1]*(-t*self.iv).exp()*x**(n-1)
            gg*=n*(n+1)-2*self.iv*(2*n+3)*t+4*self.iv**2*t*t
            gg=abs(gg).upper()
            di+=self.diag_second[n-1]*gg
            an+=self.head_cols[n-1]*gg*gg
        w2= (-t).exp()* (4*x*(2*t-3) if rat(left)>=1 else (4-20*t+8*t*t))
        di+=abs(w2)*self.eps*arb(2)/3
        return (2*self.alpha*(radial_n+shift_n+an.sqrt())+di).upper()

    def width(self,s,M):
        t=s*s
        acc0=arb(0)
        acc1=arb(0)
        u= [sum(beta for beta in b) for b in self.beta_s]
        wd=min(s,arb(1))
        for n in range(1,self.diag+1):
            a=s**n*(-self.r**2*t/self.d).exp()*self.gamma_w[n-1]/2
            acc0+=u[n-1]*a
            acc1+=self.remnant_bound[n-1]*a*a
        # For each scalar width, bound D_p^2 of (2a theta.F-C).
        # For the head C uses -2 a_m(b)Δ a_m. For later diag it uses
        # a_m(b)^2-a_m(p)^2. In either case absolute second derivative <=2.
        bound=2*self.alpha*acc1.sqrt()+2*(acc0+self.eps*wd)
        return (3*bound/(8*M*M)).upper()

    def tail(self,S,use_hd3=False):
        # For s>=8 and r=4/5, DV4 bounds g_x<=1/4|z|², hence
        # C>= (3/4-eps)|z|² after dropping all angular variances.
        threshold = 6 if use_hd3 else 100
        assert rat(S)**2 * self.r**2 / self.d >= threshold
        xmargin = arb(641)/1000 if use_hd3 else arb(3)/4
        assert xmargin-self.eps>0
        # |sum_i Δ^2|<=|z|² from the 1-Lipschitz arc coefficients.
        # (F-Bz)^2≤2|F|²+2|B|²|z|².
        t=arb_poly([0,1]);L=[arb_poly([1]),1-t]
        for j in range(1,self.J):
            L.append(((2*j+1-t)*L[j]-j*L[j-1])*(arb(1)/(j+1)))
        x=rat(S)**2
        norm=sum(self.r**(2*j)*
            sum(coef*x.gamma_upper(k+1) for k,coef in enumerate((L[j]*L[j]).coeffs()))
              for j in range(1,self.J+1))
        for n in range(1,self.N+1):
            gam=(1+arb(n)/2).gamma()
            c=1+2*self.r**2/self.d
            u=self.d**(-2-n)/(gam*gam) * c**(-n-1)
            norm+=sum(self.beta_s[n-1])*u*(c*x).gamma_upper(n+1)
        return (2*(norm+self.shift_n2*(-x).exp())/(xmargin-self.eps)).upper()
