"""Check signed terminal absorption on the supplied rational stage-184 profile bounds."""

from fractions import Fraction as Q
import json
import lzma
from math import factorial

from flint import arb, arb_poly, arb_mat, ctx

from check_three_cell_signed_spectral_sine_support import field_gram, square_enclosure
from check_three_cell_restricted_profile_rho75 import finite_enclosure
from three_cell_sine_full_resolvent import full_resolvent
from check_three_cell_profile_sine import a_row, exact
import check_three_cell_flat_row_spectral as flat
import check_three_cell_late_signed_sine_gains as late


RATE = Q(98,125)
RESERVE = Q(1,100000)
THETA = Q(141,200)
TARGET = Q(1,25)
STAGE_GAIN = Q(139,50)
PANEL_COUNT = 12000
GRID = 64


def shape_proof():
    theta = exact(THETA)
    sa, ca = (1+theta)/2, (1-theta)/2
    ell_s, ell_c = arb.pi()/2, arb.pi()*arb(3).sqrt()/2
    tiny = (3*sa+ca)*arb.pi()**2/4
    third = arb.pi()**3*theta/(12*arb(2).sqrt())
    fourth = arb.pi()**4*(3*sa*sa+ca*ca).sqrt()/48

    def local(r):
        return tiny-third*r-fourth*r*r

    floor = exact(Q(57,10))
    curvature = (arb.pi()**2*(3*sa*sa+ca*ca).sqrt()-2*floor).upper()
    if not (curvature>0 and local(arb(1)/4)>floor):
        raise ValueError("Missing sharp shape bounds")
    grid = GRID
    grid_error = curvature/(3*grid**2)
    s_star = arb(3).sqrt()/2
    profiles = [arb(i)/grid for i in range(grid+1)]
    sin = [((arb.pi()*p).sin()) for p in profiles]
    cos = [((arb.pi()*p).cos()) for p in profiles]
    raw = [square_enclosure(p-arb(1)/3) for p in profiles]
    def data(i, j):
        k=grid-i-j
        n=raw[i]+raw[j]+raw[k]
        excess=arb(3).sqrt()*sa*(3*s_star-sin[i]-sin[j]-sin[k])+ca*(arb(3)/2-cos[i]-cos[j]-cos[k])-floor*n
        return n,excess
    vertices={(i,j):data(i,j) for i in range(grid+1) for j in range(grid+1-i)}
    for i in range(grid):
        for j in range(grid-i):
            triangles=[((i,j),(i+1,j),(i,j+1))]
            if i+j<grid-1:
                triangles.append(((i+1,j),(i,j+1),(i+1,j+1)))
            for tr in triangles:
                if all(vertices[v][0]<=arb(1)/16 for v in tr):
                    continue
                if not all(vertices[v][1]>grid_error for v in tr):
                    raise ValueError("Unverified pointwise sine and cosine curvature")
    d1 = exact(STAGE_GAIN)
    coeff_raw = (d1+11*theta/4+2*(1-theta)).upper()
    coeff_mean = (d1+5*theta/4+2*(1-theta))
    c = coeff_mean-sa*ell_s**2-ca*ell_c**2
    if not c>0:
        raise ValueError("Nonpositive mean curvature")
    v, w = -sa*ell_s, ca*ell_c
    h11, h22, h12 = sa+v*v/c, ca+w*w/c, v*w/c
    maximum = (h11+h22+((h11-h22)**2+4*h12*h12).sqrt())/2
    if not (maximum*arb.pi()**4/8 < 33):
        raise ValueError("Unverified combined sine and cosine remainder")
    return floor, local, coeff_raw

def replay_low(stage):
    rate=exact(RATE)
    w, beta, G, threshold, S = field_gram(stage)
    bank, spec = stage["bank"], stage["spectrum"]
    row, pol = (arb_poly(list(map(a_row,bank[k]))) for k in ("row","coefficients"))
    # Recover an upper bracket on the accumulated first coefficient from the live first mode.
    angular=flat.base.cc10.proof.spent.sharp_moments(len(w))
    d1=exact(STAGE_GAIN)
    _,_,_,_,_,candidate_weights,_=flat.flat_parts(rate,RATE,RATE,angular,len(w),STAGE_GAIN,Q(0))
    if not w[1]<candidate_weights[1]:
        raise ValueError("The live first gain upper bound failed")
    rawmod, *_ = full_resolvent(rate,stage,exact(Q(14,5)),reserve=exact(RESERVE),panels=1400)
    if not rawmod<exact(Q(38,25)):
        raise ValueError("The full-metric raw coefficient exceeded its upper bound")
    delta=arb(9)/10
    separate_upper=finite_enclosure(G)[-1]
    if not separate_upper<threshold-delta:
        raise ValueError("Complementary form lacks the required spectral gap")
    x=S.solve(beta)
    growth=((beta.transpose()*beta)[0,0]-threshold+(beta.transpose()*G*x)[0,0]).upper()
    if not growth < exact(Q(749,10000)):
        raise ValueError(f"The full completed-square term exceeded its upper bound: {growth}")
    ratio=(1-(beta.transpose()*x)[0,0])/a_row(bank["norm"]).sqrt()
    Npoly=ratio*pol+arb_poly([w[j].sqrt()*x[j,0] for j in range(len(w))])
    ww=a_row(spec["ww"])
    center=ratio*a_row(bank["center"])+sum(
        w[j].sqrt()*x[j,0]*a_row(z)/ww for j,z in enumerate(spec["uu"])
    )
    floor, local, coeff_raw=shape_proof()
    A=exact(TARGET)
    w_raw=exact(Q(38,25))*A*A
    if not floor>coeff_raw+33*w_raw:
        raise ValueError("Pointwise squared penalty can have the wrong sign")
    # Keep only z  y  y 6.  The omitted lower-bound contribution is nonnegative.
    step=arb(6)/PANEL_COUNT
    rr=rate**2
    charge=arb(0)
    for i in range(PANEL_COUNT):
        cell=(i*step).union((i+1)*step).nonnegative_part()
        y2=square_enclosure(cell)
        poly=row(cell)
        if not poly>0:
            raise ValueError("The row must be pointwise positive")
        n=Npoly(cell)*(-rr*y2).exp()-center
        g2density=(8*square_enclosure(n)*((2*rr-1)*y2).exp()/poly).nonnegative_part()
        W=cell*poly*(-rr*y2).exp()/4
        max_defect=(arb(2)/3).sqrt().upper()
        if W>0:
            max_defect=min(max_defect,(2*A*abs(n)/W).upper())
        a=min(max_defect,(arb(2)/3).sqrt().upper())
        w_min=max(floor,local(a).lower())
        scalar=(rate/(2*arb.pi())*8/(arb.pi().sqrt()*poly)*(w_min-coeff_raw-33*w_raw)).nonnegative_part()
        # The map scalar"  y  y  delta scalar/(delta+scalar) is increasing.
        l=scalar.lower()
        charge+=(g2density.lower()*delta*l/(delta+l)).lower()*step
    if not growth<charge:
        raise ValueError(f"No low-amplitude terminal gap: {growth}, {charge}")
    print("Completed modal upper",growth,"rigorous charged lower",charge.lower(),
          "strict gap",(charge-growth).lower(),"all amplitudes 0 < A <=",TARGET,flush=True)

def shape_constant():
    ts = arb.pi()/2
    tc = arb(3).sqrt()*ts
    th = exact(THETA)
    sa, ca = (1+th)/2, (1-th)/2
    v, w = -sa*ts, ca*tc
    c = exact(STAGE_GAIN)+5*th/4+2*(1-th)-sa*ts*ts-ca*tc*tc
    axis = arb_poly([0,1])
    j0 = arb_poly([arb((-1)**i)/factorial(2*i+2) for i in range(13)])
    j1 = arb_poly([arb((-1)**i)/factorial(2*i+3) for i in range(13)])
    cutoff = 2*arb.pi()/3
    error = arb(1)/2**55
    if not (cutoff**26/factorial(28) < error and cutoff**27/factorial(29) < error):
        raise ValueError("Unverified cosine and sine tail")
    width = arb.pi()/12000
    t0 = -arb.pi()/3
    maximum = arb(0)
    for i in range(12000):
        t = (t0+i*width).union(t0+(i+1)*width)
        t2 = square_enclosure(t)
        A = j0(t2)+(-error).union(error)
        B = t*j1(t2)+(-error).union(error)
        bs = arb.pi()**2*(arb(3).sqrt()*A+B)/2
        bc = arb.pi()**2*(A-arb(3).sqrt()*B)/2
        val = ((sa*square_enclosure(bs)+ca*square_enclosure(bc)
                +square_enclosure(v*bs+w*bc)/c)/2).upper()
        maximum = max(maximum,val)
    if not maximum<exact(Q(271,10)):
        raise ValueError(f"Unverified curvature square: {maximum}")
    return maximum

def metric(stage):
    w,beta,G,tau,S = field_gram(stage)
    bank,spec = stage["bank"],stage["spectrum"]
    x = S.solve(beta)
    dd = a_row(bank["norm"]).sqrt()
    nphi = (1/dd)*arb_poly(list(map(a_row,bank["coefficients"])))
    cphi = a_row(bank["center"])/dd
    fraction = 1-(beta.transpose()*x)[0,0]
    ng = fraction*nphi+arb_poly([w[j].sqrt()*x[j,0] for j in range(len(w))])
    cg = fraction*cphi+sum(w[j].sqrt()*x[j,0]*a_row(z)/a_row(spec["ww"])
                          for j,z in enumerate(spec["uu"]))
    growth = (beta.transpose()*beta)[0,0]-tau+(beta.transpose()*G*x)[0,0]
    square_norm = 1+(x.transpose()*G*x)[0,0]
    return (ng,cg),(nphi,cphi),growth,square_norm

def v_at(angle):
    return [a*angle.cos()+b*angle.sin()
            for a,b in zip([2/arb(6).sqrt(),-1/arb(6).sqrt(),-1/arb(6).sqrt()],
                           [arb(0),1/arb(2).sqrt(),-1/arb(2).sqrt()])]

def envelope(stage, amplitude_bounds, angle_bounds, raw_bounds, prices, panels, grid, *,
             fixed_direction=None, concavity_point=None):
    delta = arb(9)/10
    A = exact(amplitude_bounds[0]).union(exact(amplitude_bounds[1]))
    angle = exact(angle_bounds[0]).union(exact(angle_bounds[1]))*arb.pi()/3
    r = exact(RATE)
    d = 1-r*r
    lam = r/(2*arb.pi())
    theta = exact(THETA)
    first = exact(STAGE_GAIN)
    sa,ca = (1+theta)/2,(1-theta)/2
    ls,lc = arb.pi()/2,arb.pi()*arb(3).sqrt()/2
    pp = first+11*theta/4+2*(1-theta)
    qm = first+5*theta/4+2*(1-theta)-sa*ls*ls-ca*lc*lc
    yl,yu = map(exact,raw_bounds)
    xi,eta,res,ph,pl,m = map(exact,prices)
    if not (res>=0 and ph>=0 and pl>=0):
        raise ValueError("Invalid nonnegative price")
    C = exact(Q(271,10))
    rad = arb(8)
    y = arb_poly([0,1])
    ex1 = 2*y
    row = arb_poly(list(map(a_row,stage["bank"]["row"])))
    (pg,cg),(pf,cf),U,V = metric(stage)
    density = [
        [((4/arb.pi().sqrt())*y*y,arb(1))],
        [(y*y*row*(arb(1)/2),arb(1))],
        [(ex1*pg,arb(1)),(-ex1*cg,d)],
        [(ex1*pf,arb(1)),(-ex1*cf,d)],
        [(ex1,d)],
    ]
    error_polynomial = [[(poly.derivative().derivative()-4*decay*y*poly.derivative()
                           +(4*decay*decay*y*y-2*decay)*poly,decay)
                          for poly,decay in terms] for terms in density]

    direction = v_at(angle)
    price_direction = direction if fixed_direction is None else v_at(fixed_direction)
    direction_overlap = sum(a*b for a,b in zip(price_direction,direction))
    cov = lam*(pp+C*(yl+yu))-ph+pl
    columns = [[] for _ in density]
    p0 = arb(1)/3
    zvalues = [arb(i)/grid-p0 for i in range(grid+1)]
    sines = [(arb.pi()*arb(i)/grid).sin() for i in range(grid+1)]
    cosines = [(arb.pi()*arb(i)/grid).cos() for i in range(grid+1)]
    bs = [arb(3).sqrt()/2+ls*z-s for z,s in zip(zvalues,sines)]
    bc = [arb(1)/2-lc*z-c for z,c in zip(zvalues,cosines)]
    for i in range(grid+1):
        for j in range(grid-i+1):
            ids = (i,j,grid-i-j)
            z = [zvalues[k] for k in ids]
            radius = sum(map(square_enclosure,z))
            projection = sum(direction[k]*z[k] for k in range(3))
            price_projection = sum(price_direction[k]*z[k] for k in range(3))
            K = arb(3).sqrt()*sa*sum(bs[k] for k in ids)+ca*sum(bc[k] for k in ids)
            zeta = sum(price_direction[k]*(-sa*ls*bs[l]+ca*lc*bc[l]) for k,l in enumerate(ids))
            columns[0].append(cov*radius-lam*K-2*lam*m*(qm*price_projection-zeta))
            columns[1].append(-(delta+res)*radius)
            columns[2].append(2*delta*A*projection)
            columns[3].append(-eta*price_projection)
            columns[4].append(-xi*price_projection)

    step = rad/panels
    def values(t, terms):
        t2=square_enclosure(t)
        return sum(poly(t)*(-decay*t2).exp() for poly,decay in terms)

    samples = arb_mat(panels+1, 5, [values(i*step, terms) for i in range(panels+1)
                                   for terms in density])
    matrix = samples * arb_mat(5,len(columns[0]),sum(columns, []))
    vmax = [max(matrix[i,j].upper() for j in range(matrix.ncols()))
            for i in range(matrix.nrows())]
    quadrature = (sum(vmax[1:-1])+(vmax[0]+vmax[-1])/2)*step
    magnitudes = [max(abs(v).upper() for v in column) for column in columns]
    lips = [sum(abs(values((i*step).union((i+1)*step).nonnegative_part(), terms)).upper()
                for i in range(panels)) for terms in error_polynomial]
    qerror = step**3*sum(a*b for a,b in zip(lips,magnitudes))/8
    # Positive curvature subtracts no support in a minimum Hessian bound.
    h0 = max(arb(0),(-2*cov).upper())+lam*arb.pi()**2*(3*sa*sa+ca*ca).sqrt()
    h0 += 2*lam*abs(m)*arb.pi()**2*(arb(2)/3).sqrt()*((sa*ls)**2+(ca*lc)**2).sqrt()
    def half_gauss(p, decay, low, high=None):
        def moment(i,x):
            j=arb(i+1)/2
            return (decay*x*x).gamma_upper(j)/(2*decay**j)
        return sum(p[i]*(moment(i,low)-(moment(i,high) if high is not None else arb(0)))
                   for i in range(len(p)))

    norm_mass = half_gauss((arb(1)/2)*y*y*row,arb(1),arb(0),rad)
    interpolation = (h0+2*(delta+res)*norm_mass)/(3*grid**2)
    tail = arb(0)
    defect=(arb(2)/3).sqrt().upper()
    bmax=(arb.pi()**2*defect*defect/(2*arb(2).sqrt())).upper()
    Kmax=(arb.pi()**2/2*(arb(3).sqrt()*sa+ca)*defect*defect).upper()
    zetamax=((sa*ls)**2+(ca*lc)**2).sqrt()*bmax
    tail_magnitudes = [
        abs(cov)*defect**2+lam*Kmax+2*lam*abs(m)*(qm*defect+zetamax),
        arb(0),2*delta*A.upper()*defect,abs(eta)*defect,abs(xi)*defect,
    ]
    for i, family in enumerate(density):
        if i==1:
            continue
        tail += tail_magnitudes[i]*sum(half_gauss(arb_poly([abs(x).upper() for x in poly]),decay,rad)
                                   for poly,decay in family)
    A2=square_enclosure(A)
    dynamical = U-delta*V+res*(1+exact(stage["squared_ratio_upper"]))
    if concavity_point is not None and dynamical<0:
        A2=2*concavity_point*A*direction_overlap-square_enclosure(concavity_point)
    elif concavity_point is not None and not dynamical>=0:
        raise ValueError("The chosen support price straddles the curvature sign")
    constant = dynamical*A2
    constant += eta*A*direction_overlap-lam*C*yl*yu+ph*yu-pl*yl+lam*qm*square_enclosure(m)
    cap = (constant+quadrature+qerror+interpolation+tail).upper()
    return cap,qerror.upper(),interpolation.upper(),tail.upper()

if __name__=="__main__":
    ctx.prec = 128
    tape = json.loads(lzma.decompress(late.RECEIPT.read_bytes()))
    if tape["source_sha256"] != late.proof_pins():
        raise ValueError("The fixed-stage receipt or its source pins changed")
    scope = ["98/125", 184, "1/100000", "171/50", "13/250", "393/100", "scalar", 276]
    records = [row for row in tape["records"] if row["scope"] == scope]
    if len(records) != 1:
        raise ValueError("Missing or repeated stage-184 scope")
    stage = records[0]["stage"]
    replay_low(stage)
    print("C upper",shape_constant(),flush=True)
    amplitude=Q(stage["amplitude_bound"])
    raw=Q.from_float(stage["mu_raw_profile_upper"])
    trials=[
        (6,(".03856499","-.18632765",".24849540",".17646285","0","-.08215495")),
        (7,(".02431538","-.36564828",".86771148","0","0","-.08634309")),
        (8,(".02073458","-.57102228","1.46727966","0",".07732906","-.08907414")),
    ]
    al, au = exact(amplitude-Q(1,2000)),exact(amplitude)
    tl,tu = exact(Q(99,200)),exact(Q(101,200))
    center = (tl+tu)/2
    center_rad = center*arb.pi()/3
    anchor = (al+au)/2
    padded = au/(((tu-tl)*arb.pi()/6).cos())
    points=[(al,tl),(al,tu),(au,tl),(au,tu),(padded,center)]
    panels, grid = 800, 110
    for pos, prices in trials:
        bounds=[pos*raw/10,(pos+1)*raw/10]
        maxcap=arb(-1)
        for a, angle in points:
            cap,qerr,terr,tail=envelope(stage,(a,a),(angle,angle),bounds,
                                      list(map(Q,prices)),panels,grid,fixed_direction=center_rad,
                                      concavity_point=anchor)
            maxcap=max(maxcap,cap)
        print("convex raw-bin",pos,panels,grid,"upper",maxcap,flush=True)
        if not maxcap<0:
            raise ValueError("The signed modal box lacks a strict margin")
