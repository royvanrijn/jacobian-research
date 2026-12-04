
#!/usr/bin/env python3
"""Directed nested cone transport, compact angular ordering, and pure tails."""
from math import isqrt
from fractions import Fraction
import numpy as np
from flint import arb, ctx

S=10**6
P=10**8
GRID=96
EXT=4
RADIUS=24*S
BASE=3*S
ctx.prec=128
IND=np.arange(-EXT*GRID,EXT*GRID,dtype=np.int64)
Z=np.arange(-EXT*GRID,EXT*GRID+1,dtype=np.int64)

def cdf(x):
    return (1+(x/arb(2).sqrt()).erf())/2

def phi(x):
    return (-x*x/2).exp()/(2*arb.pi()).sqrt()

def ceildiv(x,d):
    return -((-x)//d)

def floor_root(x):
    """Integer square root. Verify the floating proposals exactly."""
    y=np.maximum(x,0).astype(np.int64)
    root=np.sqrt(y).astype(np.int64)
    assert np.all(root*root<=y) and np.all(y<(root+1)**2)
    return root

def radian_parameters(stage,j):
    if stage==0:
        c=isqrt(3*S*S//4)
        return S//2,S//2,c,c+1,j,j
    den=S*S+j*j
    a=2*S*j
    c=S*S-j*j
    b=3*(4*c-3*a)
    vals=[(S*a,den),(S*c,den),(S*b,5*den)]
    return tuple(bound for num,div in vals for bound in (num//div,ceildiv(num,div)))

def observation(radius, params):
    al,ah,cl,ch,bl,bh=params
    assert radius>bh
    kl=isqrt(radius*radius-bh*bh)
    kh=isqrt(radius*radius-bl*bl)+1
    return ((cl*kl-ah*bh)//S,ceildiv(ch*kh-al*bl,S),
            (al*kl+cl*bl)//S,ceildiv(ah*kh+ch*bh,S))

def bracket(stage,Rl,Rh,tl,th):
    p,q=radian_parameters(stage,tl),radian_parameters(stage,th)
    xl,_,_,_=observation(Rl,q)
    _,xhi,_,_=observation(Rh,p)
    _,_,yl,_=observation(Rl,p)
    _,_,_,yhi=observation(Rh,q)
    assert xl>0 and yl>0 and xhi>=xl and yhi>=yl
    return xl,xhi,yl,yhi

def noise_limits(rl,rh):
    return (isqrt(S*S-rh*rh), isqrt(S*S-rl*rl)+1)

def validate(stage, box, weights, prefix):
    Rl,Rh,rl,rh,tl,th=box
    xl,xh,yl,yh=bracket(stage,Rl,Rh,tl,th)
    sl,sh=noise_limits(rl,rh)
    sxlo=np.minimum(sl*IND,sh*IND)//GRID + rl*xl//S
    sxhi=ceildiv(np.maximum(sl*(IND+1),sh*(IND+1)),GRID)+ceildiv(rh*xh,S)
    ymeanlo=rl*yl//S
    ymeanhi=ceildiv(rh*yh,S)

    def cut(rad,depth):
        bound = np.minimum(floor_root((rad*S)**2-sxhi**2), (866025*sxlo-depth*S)//500000)
        return np.where((sxlo>=0)&(sxhi<=rad*S),bound,-1)

    core=cut(3,60000)
    # The cones are nested outside radius three. Use the smaller cone
    # for the source mask while allowing the full observation-angle box.
    al,_,_,ch,bl,_=radian_parameters(stage,tl)
    ext=np.minimum((al*sxlo+S*bl)//ch,floor_root(RADIUS**2-sxhi**2))
    ext=np.where((sxlo>=0)&(sxhi<=RADIUS),ext,-1)
    ext_lo=np.where(sxlo>=BASE,0,floor_root(BASE**2-sxlo**2)+1)

    def mass_in_y(lo,hi):
        left=lo-ymeanlo
        right=hi-ymeanhi
        jl=ceildiv(GRID*left,np.where(left>=0,sl,sh))
        jr=GRID*right//np.where(right>=0,sh,sl)
        jl=np.clip(jl,-EXT*GRID,EXT*GRID)+EXT*GRID
        jr=np.clip(jr,-EXT*GRID,EXT*GRID)+EXT*GRID
        return np.maximum(prefix[jr]-prefix[jl],0)

    coremass=np.where(core>=0,mass_in_y(-core,core),0)
    extmass=np.where(ext>=ext_lo,mass_in_y(ext_lo,ext)+mass_in_y(-ext,-ext_lo),0)
    assert np.all(coremass+extmass<=P)
    return int(np.sum(weights*(coremass+extmass),dtype=np.int64))

def data():
    assert 4*866025**2<3*S*S<4*866026**2
    c=[cdf(arb(int(z))/GRID) for z in Z]
    w=np.array([int((P*(y-x)).floor().unique_fmpz()) for x,y in zip(c,c[1:])],dtype=np.int64)
    prefix=np.r_[0,np.cumsum(w,dtype=np.int64)]
    assert np.min(w)>=0 and prefix[-1]<=P
    return w,prefix

def rate_geometry():
    D=arb(1)/20000
    a,b=arb(".90"),arb(".95")
    sa,sb=(1-a*a).sqrt(),(1-b*b).sqrt()
    beta=26*D
    eta=arb.pi()/20
    chi=arb.pi()/12
    inner_lo,inner_hi=sb/50,sa/50
    assert inner_lo>arb(".0062")
    assert arb(".003")/arb(".02")<eta.sin()
    assert arb(".06")<eta.sin()
    assert inner_hi<arb(".01")
    assert eta<chi and 2*chi+arb.pi()/6+arc_sin(60*D/3)<2*arb.pi()/3-chi
    assert chi+arc_sin(60*D/3)<arb.pi()/6
    assert inner_lo*eta.cos()>60*D

    def mass_err(Rsq):
        return D*(Rsq/2).exp()/(sb*sb)

    def lower(t):
        return (cdf(2*a*t/sa)-arb(".5"))/2

    assert lower(arb(".003"))>beta+mass_err(arb(1))
    assert lower(arb(".06"))>beta+mass_err(arb(9))
    compact_angle=eta.cos()*(a/sa)*phi(b*arb(".06")/sb)
    compact_angle-=eta.sin()*b*b*arb(".06")/(arb.pi()*sb*sb)
    compact_angle-=2*mass_err(arb(9))*(-arb(".5")).exp()/sb
    assert compact_angle>arb(".55")
    origin_derivative=3*a/(2*(2*arb.pi()).sqrt()*sa)
    chord_radius=arb(".02")
    derivative_error=2*mass_err(chord_radius**2)*(chord_radius+(-arb(".5")).exp()/sb)
    chord_margin=origin_derivative*(arb.pi()/3+chi).cos()-b*b/(sb*sb)*chord_radius-derivative_error
    assert chord_margin>arb(".12")
    real_chi=arb.pi()/3-(arb(4060)/5741).asin()
    assert real_chi.sin()>arb(".258")
    compact_depth=(3*a/(100*(2*arb.pi()).sqrt())-b*b*chord_radius/(50*sb))*real_chi.sin()
    assert compact_depth>beta+mass_err(chord_radius**2)
    assert origin_derivative*real_chi.cos()-b*b/(sb*sb)*chord_radius-derivative_error>1
    jmin=(a/sa)*3/(4*arb.pi().sqrt())
    jradius=arb(".01")
    signed_error=2*mass_err(jradius**2)*(jradius+(-arb(".5")).exp()/sb)
    scale_err=(2*b*b/(sb*sb)*jradius+arb(2).sqrt()*signed_error)/jmin
    shift=arb(2).sqrt()*(beta+mass_err(arb(0)))/jmin
    radial_err=scale_err+shift/jradius
    assert 120*D<inner_lo
    assert scale_err<arb(".22") and shift<arb(".003")
    assert radial_err+scale_err*(1+radial_err)/(1-scale_err)<1

    # Uniform spectator halfspace with a smaller first radius.
    from check_three_cell_spectator_halfspace import ball_retention
    ball_retention()
    ctx.prec=128
    seed=arb("2.4"); finish=arb(8)/3; ball=arb("1.05")
    assert (a*finish-seed).contains(0)
    unit_margin=60*a/sa*phi(60*b*D/sb+1/arb(3).sqrt())*(2*cdf(arb(1))-1)
    assert unit_margin > arb(52)/3+arb(".5").exp()/(2*sb*sb)
    floor=arb(1)/3-2*beta/3
    assert 1-cdf(a/(2*sa))+mass_err(arb("3.5")**2)/2 < floor
    def seed_gap(Rmin,hmin):
        return 2*cdf(a*hmin/sa)+cdf(a*arb(3).sqrt()*Rmin/(2*sa))-2
    assert seed_gap(seed-ball,seed/2-ball)>beta+mass_err(arb(9))
    deep=((9-ball*ball).sqrt()-arb(3).sqrt()*ball)/2
    assert seed_gap(arb(3),deep)>beta+mass_err((finish+ball)**2)
    assert 3/arb("3.5")<arb(3).sqrt()/2
    assert 2*arb(".5025")-1>beta
    slab=1-cdf((3*a-60*D)/sa)+1-cdf((3*(1-b)-b*arb(".01"))/sb)
    assert slab<floor
    # At radius three every cone in the homotopy is within angle atan(4/3).
    seed_depth=3*(arb(3).sqrt()/2*arb(".6")-arb(".4"))
    assert seed_depth>arb(".06")
    # Cone membership gives positive longitudinal projection.
    assert arb(".5")*3>arb("1.18")
    # Pure balls cover the first cone outside radius three.
    assert (arb(9)-arb("1.05")**2).sqrt()>arb("2.4")
    assert (arb(4060)**2+arb(4059)**2)==arb(5741)**2
    assert 4060>4059
    minimal_b=3*(arb(".8")*4059-arb(".6")*4060)/5741
    assert minimal_b>arb(".42")
    ratio=arb(".16")
    assert ratio**2<arb(1)/39
    one_side=cdf(ratio*arb(".42"))
    other=1-cdf(a*arb(".5")*24/sa)
    radial_out=(-((ratio*24)**2)/2).exp()
    radial_in=(-((a*24-3)/sa)**2/2).exp()
    assert one_side-other-radial_out-radial_in>arb(".52")
    # For 6 <= |x| <= 24, drop all sources below 3 or above 24.
    # Their ray tails are bounded at observation radius 6 and 24.
    other_middle=1-cdf(a*arb(".5")*6/sa)
    radial_in_middle=(-((a*6-3)/sa)**2/2).exp()
    assert one_side-other_middle-radial_out-radial_in_middle>arb(".52")

    assert 2*arb(".505")-1>beta

def arc_sin(x):
    return x.asin()

def clipped_ranges(lo,hi,step):
    return [(v,min(v+step,hi)) for v in range(lo,hi,step)]

def score_example():
    r0 = arb(22) / 5
    ds = arb(1) / 20000
    rlo, rhi = arb(9) / 10, arb(19) / 20
    dmax = 1 - rlo*rlo
    tail = (-r0*r0/2).exp()
    assert ds < tail < ds/(2*dmax)
    slow = (r0-3*rhi)/dmax.sqrt()
    shigh = r0/(1-rhi*rhi).sqrt()
    assert slow > arb(7)/2 and shigh+1/slow < 15
    derivative = dmax/ds*15*(-r0*r0/2-(rlo*r0-3)**2/(2*dmax)).exp()
    assert derivative < (-arb(1)/2).exp()


def run():
    rate_geometry()
    score_example()
    weights,prefix=data()
    # Check a slightly larger dyadic-friendly parameter rectangle in
    # both stages. The exact junction parameters lie inside the cover.
    c=(arb(3).sqrt()/2)
    bend=3*(arb(".8")*c-arb(".3"))
    bend_hi=int((S*bend).ceil().unique_fmpz())
    z_start_lo=int((S*(2-arb(3).sqrt())).floor().unique_fmpz())
    z_end_hi=ceildiv(29*S,70)
    stages=((1050000,bend_hi,40000),(z_start_lo,z_end_hi,10000))
    cutoff=505*P**2//1000
    count,least=0,(P**2,None)
    failures=[]
    for stage,(pl,ph,ps) in enumerate(stages):
        stack=[(rl,rh,ql,qh,tl,th)
               for tl,th in clipped_ranges(pl,ph,ps)
               for rl,rh in clipped_ranges(3*S,6*S,100000)
               for ql,qh in clipped_ranges(900000,950000,5000)]
        while stack:
            box=stack.pop()
            v=validate(stage,box,weights,prefix)
            count+=1
            if v>cutoff:
                if v<least[0]:
                    least=(v,(stage,box))
                continue
            Rl,Rh,rl,rh,tl,th=box
            weights_axes=[Rh-Rl,40*(rh-rl),(5 if stage==0 else 20)*(th-tl)]
            axis=int(np.argmax(weights_axes))*2
            start,end=box[axis:axis+2]
            if end-start<=1 or weights_axes[axis//2]<1000:
                failures.append((v,stage,box))
                if len(failures)>=8:
                    break
                continue
            mid=(end+start)//2
            stack.append(box[:axis]+(start,mid)+box[axis+2:])
            stack.append(box[:axis]+(mid,end)+box[axis+2:])
        print("stage",stage,"nodes",count,"least certified mass",least,"failures",failures,flush=True)
        assert not failures

if __name__=="__main__":
    run()
