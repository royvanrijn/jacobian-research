"""Directed constants for cyclic source comparison and centroid cancellation."""
from flint import arb, ctx

ctx.prec = 100
a = arb(9)/10
da = 1-a*a
sa = da.sqrt()
D = arb(3)/200000
pi = arb.pi()
H = arb(7)/20
overlap = arb(1)/5


def phi(x):
    return (-x*x/2).exp()/(2*pi).sqrt()


def Phi(x):
    return (x/arb(2).sqrt()).erf()/2+arb(1)/2


def tail(x):
    return (x/arb(2).sqrt()).erfc()/2


def verify_row(b, s, h, pressure, junction_depth, low_depth, compression,
               core_ratio, loss_min, reverse_floor, rotation_ceiling):
    db = 1-b*b
    sb = db.sqrt()
    gap_ratio = (Phi(2*a*h/sa)-arb(1)/2)/(2*h)
    assert pressure+(2*h*h/3).exp()/db < junction_depth*gap_ratio
    assert pressure+((1+h*h)/2).exp()/db < low_depth*gap_ratio
    junction_radius = arb(2)*junction_depth/arb(3).sqrt()
    rho = junction_radius*D

    k = Phi(a*s/sa)*(2*Phi(a*H/sa)-1)/H
    cross_cut = 2*h/arb(3).sqrt()
    eps = 2*b*(h+b*H)*h*phi(arb(0))/(db*sb)
    eps += (b/sb)*(2/pi).sqrt()*tail((a*s-cross_cut)/sa)
    assert k > eps
    relative = compression*k/(k-eps)
    gap = (1-overlap*overlap).sqrt()-relative
    assert gap > loss_min

    # Signed derivative of the adjusted pair score in the whole binary strip.
    phi_zero = phi(arb(0))
    graph_slope = phi(b*H/sb) - phi_zero*tail(a*s/sa)
    graph_slope -= phi_zero-phi((H+b*h)/sb)
    graph_slope -= (b*H+h)*h*phi_zero/db
    graph_slope -= phi_zero*tail((a*s-2*H/arb(3).sqrt())/sa)
    assert graph_slope > arb(35)/1000

    # A small mean reverse tail replaces the synchronized forward support.
    slope_upper = 2*b*phi_zero/sb
    reverse_charge = phi_zero*(slope_upper+eps)/(100*phi(h)*(k-eps))
    assert 1-reverse_charge > (1-overlap*overlap).sqrt()
    print("normalized threshold derivative lower", graph_slope.str(12, radius=False))
    print("reverse-tail charge", reverse_charge.str(12, radius=False))

    # Uniform kernel bound on the ball of junction source points.
    assert (s+b*rho)**(-1)+s-(s-b*rho)/da < 0
    M = (s*s/2-(s-b*rho)**2/(2*da)).exp()/db
    orbital = 2*arb(3).sqrt()*junction_radius*b*(s+b*rho)*M/db
    junction_mass = junction_depth**2/(2*pi*arb(3).sqrt())
    aggregate = orbital*junction_mass

    # L^1-to-L^2 transfer from a source with tangential coordinate in [-2,2].
    mixed = ((4*b*b/(1+b*b)).exp()/(1-b**4).sqrt()
             *tail((s-4*b/(1+b*b))/(da/(1+a*a)).sqrt())).sqrt()
    C = phi(arb(0))/(k-eps)
    q_junction = C*aggregate*tail(s).sqrt()/gap
    q_core = C*2*(H*H/2).exp()*mixed/(3*sb*gap)
    q_per_D = q_junction*D*D+q_core*core_ratio

    # All forward core mass, plus the tail estimate in the tangential norm.
    mass = core_ratio+3*tail(s).sqrt()*q_per_D
    moment = 2*core_ratio+3*(s*phi(s)+tail(s)).sqrt()*q_per_D

    # The reverse part at negative tangent is confined to three tiny triangles.
    negative_mass = 3*junction_mass*D/2
    negative_moment = 3*junction_depth**3*D*D/(36*pi)
    positive_mass = 1-mass-negative_mass
    assert positive_mass > 0
    # Globally only the density bound for 0 <= u <= 1 is needed.
    cap = 3*low_depth/(2*pi)
    assert cap > 1
    positive_moment = positive_mass**2/(2*cap)
    assert positive_moment > reverse_floor
    assert moment+negative_moment < rotation_ceiling
    assert rotation_ceiling < reverse_floor
    for name,value in (("contractive comparison",relative),("synchrony margin",gap),
                       ("junction forcing coefficient",aggregate),
                       ("core forcing coefficient to q",q_core),
                       ("forward mass over D",mass),
                       ("forward moment plus negative reverse over D",moment+negative_moment),
                       ("positive reverse moment over D",positive_moment)):
        print(name, value.str(12, radius=False))


def verify_pressure_normalized_row(b, s, pressure, junction_depth, low_depth, compression,
               global_core_ratio, cap_margin, rotation_margins):
    db = 1-b*b
    sb = db.sqrt()
    h = arb(1)/200
    cross_cut = 2/arb(3).sqrt()
    assert arb(1)/arb(3).sqrt()+arb(4)/3 < 2
    gap_ratio = (Phi(2*a*h/sa)-arb(1)/2)/(2*h)
    assert (pressure+(arb(8)/3).exp()/db)*D < h*gap_ratio
    assert pressure+(2*h*h/3).exp()/db < junction_depth*gap_ratio
    assert pressure+((1+h*h)/2).exp()/db < low_depth*gap_ratio

    k = Phi(a*s/sa)*(2*Phi(a*H/sa)-1)/H
    coercive = k/phi(arb(0))*(1-compression)
    direct = 2*(H*H/2).exp()/sb
    assert a*a*s>b*cross_cut
    cross = 2/(3*db)*((s*s+H*H)/2-(s-b*cross_cut)**2/(2*da)).exp()

    mixed = ((4*b*b/(1+b*b)).exp()/(1-b**4).sqrt()
             *tail((s-4*b/(1+b*b))/(da/(1+a*a)).sqrt())).sqrt()
    tail_mass = tail(s)
    tail_m2 = s*phi(s)+tail_mass
    ratio = arb(5)
    net = coercive-direct*mixed*ratio*tail_mass.sqrt()
    assert net>cap_margin
    energy_ratio = 3*cross/net

    assert a*a*s>2*b
    pointwise = (s*s/2-(s-2*b)**2/(2*da)).exp()/sb
    energy_global = (3*cross+direct*pointwise*global_core_ratio)/coercive

    negative_mass = 3*junction_depth**2*D/(4*pi*arb(3).sqrt())
    negative_moment = 3*junction_depth**3*D*D/(36*pi)
    cap = 3*low_depth/(2*pi)
    assert cap>1

    for source,energy,core in (("relative",energy_ratio,ratio*tail_mass*energy_ratio),
                               ("absolute",energy_global,global_core_ratio)):
        forward_mass = core+tail_mass*energy
        forward_moment = 2*core+(tail_m2*tail_mass).sqrt()*energy
        positive_mass = 1-forward_mass-negative_mass
        assert positive_mass>0
        reverse_moment = positive_mass**2/(2*cap)
        gap = reverse_moment-forward_moment-negative_moment
        assert gap>rotation_margins[source]
        print(source,"corridor coercivity",coercive.str(12,radius=False),
              "reverse source factor",cross.str(12,radius=False),
              "core absorption margin",net.str(12,radius=False))
        print(source,"forward mass over D",forward_mass.str(12,radius=False),
              "forward moment bound over D",forward_moment.str(12,radius=False),
              "centroid contradiction gap over D",gap.str(12,radius=False))


def verify_unbounded_reverse_depth():
    b = arb(19)/20
    db = 1-b*b
    sb = db.sqrt()
    s = arb(5)
    core_tangent = arb(3)
    cross_cut = arb(57)/20
    pressure = arb(26)
    h = arb(1)/200
    phi_zero = phi(arb(0))

    # First shrink the own depth at any source with tangent at most one.
    def upper_gap(radius_squared):
        return (pressure+(radius_squared/2).exp()/db)*D

    def depth_gap(depth):
        return (Phi(2*a*depth/sa)-arb(1)/2)/2

    assert upper_gap(4*cross_cut**2/3) < depth_gap(arb(1)/10)
    assert upper_gap(arb(1)/75) < depth_gap(h)
    assert upper_gap(1+(1+2*cross_cut)**2/3) < Phi(a/sa)-arb(1)/2
    assert upper_gap(arb(2)) < depth_gap(h)
    junction_depth, low_depth = arb(45), arb(53)
    gap_ratio = depth_gap(h)/h
    assert pressure+(2*h*h/3).exp()/db < junction_depth*gap_ratio
    assert pressure+((1+h*h)/2).exp()/db < low_depth*gap_ratio

    k = Phi(a*s/sa)*(2*Phi(a*H/sa)-1)/H
    coercive = k/phi_zero*(1-arb(930)/1000)
    direct = 2*(H*H/2).exp()/sb
    assert a*a*s>b*cross_cut and a*a*s>b*core_tangent
    cross = 2/(3*db)*((s*s+H*H)/2-(s-b*cross_cut)**2/(2*da)).exp()
    pointwise = (s*s/2-(s-b*core_tangent)**2/(2*da)).exp()/sb
    mixed = ((core_tangent**2*b*b/(1+b*b)).exp()/(1-b**4).sqrt()
             *tail((s-2*b*core_tangent/(1+b*b))/(da/(1+a*a)).sqrt())).sqrt()
    tail_mass = tail(s)
    tail_m2 = s*phi(s)+tail_mass
    common_charge = pressure+3*cross
    absolute_core = arb(1)/160
    absolute_energy = (common_charge+direct*pointwise*absolute_core)/coercive
    relative_cap = arb(150)
    net = coercive-direct*mixed*relative_cap*tail_mass.sqrt()
    assert net>0
    relative_energy = common_charge/net
    relative_core = relative_cap*tail_mass*relative_energy
    negative_mass = 3*junction_depth**2*D/(4*pi*arb(3).sqrt())
    negative_moment = 3*junction_depth**3*D*D/(36*pi)
    cap = 3*low_depth/(2*pi)
    assert cap>1

    for source,energy,core,margin in (
        ("absolute",absolute_energy,absolute_core,arb(4)/10000),
        ("relative",relative_energy,relative_core,arb(3)/1000),
    ):
        positive_mass = 1-core-tail_mass*energy-negative_mass
        assert positive_mass>0
        forward_moment = core_tangent*core+(tail_m2*tail_mass).sqrt()*energy
        gap = positive_mass**2/(2*cap)-forward_moment-negative_moment
        assert gap>margin
        print("Unbounded reverse",source,"centroid moment gap over D",gap.str(12, radius=False))


def main():
    verify_row(arb(91)/100,arb(3),arb(1)/200,16,27,32,
               arb(951)/1000,arb(1)/100,arb(18)/1000,
               arb(317)/10000,arb(291)/10000)
    verify_row(arb(19)/20,arb(5),arb(21)/10000,26,45,53,
               arb(930)/1000,arb(1)/125,arb(35)/1000,
               arb(18)/1000,arb(161)/10000)
    verify_pressure_normalized_row(arb(91)/100,arb(3),16,27,32,
               arb(951)/1000,arb(1)/100,arb(9)/100,
               {"relative":arb(22)/1000,"absolute":arb(3)/1000})
    verify_pressure_normalized_row(arb(19)/20,arb(5),26,45,53,
               arb(930)/1000,arb(1)/125,arb(26)/100,
               {"relative":arb(19)/1000,"absolute":arb(3)/1000})
    verify_unbounded_reverse_depth()


if __name__ == "__main__":
    main()
