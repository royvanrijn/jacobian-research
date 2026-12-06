"""Directed angular primitives for ST11–ST14 and centered radial replays."""
from dataclasses import dataclass
from fractions import Fraction

from flint import arb, ctx

ctx.prec = 120

PI = arb.pi()
PI2 = 2 * PI
HALF = arb(1) / 2


def norm(q):
    """Enclose a rational exactly."""
    return arb(q.numerator) / q.denominator


def hull(radius):
    r = radius.upper()
    return (-r).union(r)


def bell_bounds(a):
    return (arb(1), PI2*a, PI2**2*(a+a*a),
            PI2**3*(a+3*a*a+a**3), PI2**4*(a+7*a*a+6*a**3+a**4))


def gauss_primitives(a, left, right, order=32, derivative=False, shift=arb(0)):
    """Enclose integrals of exp(a(cos(2πs)-shift)) and s times the same.

    The optional derivative terms include one extra cos(2πs) factor.
    They can also differentiate a radial reserve about a center.
    Each two-node Gauss interval has error ≤ Δ^5 sup|f⁽⁴⁾|/4320.
    """
    assert left >= 0 and right <= HALF and right >= left
    if left == right:
        return (arb(0), arb(0), arb(0), arb(0)) if derivative else (arb(0), arb(0))
    dev = (right - left) / order
    gauss_offset = dev / (2 * arb(3).sqrt())
    j0, j1, j2, j3 = (arb(0),) * 4
    e0, e1, e2, e3 = (arb(0),) * 4
    D = bell_bounds(a)
    for i in range(order):
        start = left + i*dev
        x = start + dev/2
        n0, n1 = x-gauss_offset, x+gauss_offset
        c0, c1 = (PI2*n0).cos(), (PI2*n1).cos()
        f0, f1 = (a*(c0-shift)).exp(), (a*(c1-shift)).exp()
        j0 += f0+f1
        j1 += n0*f0+n1*f1
        u = start+dev
        b = (a*((PI2*start).cos()-shift)).exp() * dev**5 / 4320
        e0 += b*D[4]
        e1 += b*(u*D[4]+4*D[3])
        if derivative:
            j2 += c0*f0+c1*f1
            j3 += n0*c0*f0+n1*c1*f1
            E = tuple(sum(coef*PI2**j*D[k-j] for j,coef in enumerate(row))
                      for k,row in ((3,(1,3,3,1)),(4,(1,4,6,4,1))))
            e2 += b*E[1]
            e3 += b*(u*E[1]+4*E[0])
    out = (dev*j0/2+hull(e0), dev*j1/2+hull(e1))
    if derivative:
        return out + (dev*j2/2+hull(e2), dev*j3/2+hull(e3))
    return out


@dataclass
class DirectedShape:
    concentration: arb
    gap: Fraction
    phase_limit: Fraction
    cutoff_share: Fraction

    def __post_init__(self):
        # Width-dependent numbers are fixed rational turns.
        self.ell = norm(self.gap)
        self.h = norm(self.phase_limit)
        self.eta = norm(self.cutoff_share*(self.phase_limit-self.gap))
        self.start = norm(self.gap+self.cutoff_share*(self.phase_limit-self.gap))
        assert self.concentration >= 0 and self.start < self.h
        if self.concentration.is_zero():
            self.factor=arb(1)
            self.scaled_W=arb(1)
            self.scaled_C=arb(0)
            return
        Y = (PI2*self.start).cos()
        self.shift = Y
        a = self.concentration
        ep0, _ = gauss_primitives(a,self.start,self.h,64,shift=Y)
        last = (-a*(1+Y)).exp()
        numerator = self.eta*(1-last)+ep0-(self.h-self.start)*last
        denominator = self.h-self.start+self.eta*(1+Y)
        denominator += ((PI2*self.h).sin()-(PI2*self.start).sin())/PI2
        self.scaled_W=numerator/denominator
        self.scaled_C=1-last-self.scaled_W*(1+Y)
        self.factor=(a*Y).exp()/a

    def normalized_prefix(self, angles):
        """Return P(a,z)/a with rigorous guards at specified angular endpoints."""
        a = self.concentration
        if a.is_zero():
            yield from (arb(0) for _ in angles)
            return
        zprev = self.start
        previous_angle = self.gap+self.cutoff_share*(self.phase_limit-self.gap)
        X = arb(0)
        Y = arb(0)
        for q in angles:
            if q <= self.cutoff_share*(self.phase_limit-self.gap):
                yield arb(0)
                continue
            angle = min(self.phase_limit,self.gap+q)
            z = norm(angle)
            if angle > previous_angle:
                I0,I1=gauss_primitives(a,zprev,z,1,shift=self.shift)
                X += I0
                Y += I1
                zprev = z
                previous_angle = angle
            else:
                assert angle == previous_angle
            J0=((PI2*z).sin()-(PI2*self.start).sin())/PI2
            J1=(z*(PI2*z).sin()-self.start*(PI2*self.start).sin())/PI2
            J1+=((PI2*z).cos()-(PI2*self.start).cos())/PI2**2
            pressure=(z-self.start)*self.eta*self.shift+(z+self.ell)*J0-2*J1
            raw=(z-self.start)*self.eta+(z+self.ell)*X-2*Y-self.scaled_W*pressure
            yield raw*self.factor

    @property
    def normalized_first(self):
        return self.scaled_W*self.factor

    @property
    def normalized_anchor(self):
        return self.scaled_C*self.factor
