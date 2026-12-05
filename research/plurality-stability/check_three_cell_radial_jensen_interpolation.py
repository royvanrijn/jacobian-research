"""Directed mesh error and a width-moment neighborhood at correlation .95."""
from fractions import Fraction as Q
from math import ceil
from flint import arb, arb_mat, ctx

from check_three_cell_aligned_pair_midpoint import cosine_weights
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_shifted_midpoint import TRIAL, fixture, difference_comparison

RATE = Q(19, 20)
CUTOFF = Q(7, 2)
STEP = Q(1, 250)
ENERGY_ERROR = Q(11, 100000)
PRICE_ERROR = Q(129, 5000)
CUBE = Q(1, 150)
PRICE = (Q(".0341"), Q("-.0172"), Q("-.0169"))
SCORE_HEAD = 330
SCORE_MESH = 400
RATE_RADIUS = Q(1, 250000)


def verify_kernel_bounds(r, cutoff, step):
    """Truncation and the weighted bilinear interpolation constants."""
    d = 1-r**2
    kappa = r*r/d
    q = 2*r/d
    green = step**2*(2*cutoff*step).exp()/6
    pi = arb.pi()
    phi_one = 1/(2*pi).sqrt() * (-arb(1)/2).exp()
    error = 2*(-cutoff**2).exp()+16*kappa*phi_one*green+2*(2*kappa+q)**2*green**2
    assert error < enclose(ENERGY_ERROR)

    central = 1+r*(-r).acos()/d.sqrt()
    first = 4*pi*arb(6).sqrt()*kappa/d.sqrt()
    mixed = 4*pi*(32*kappa**2+16*kappa*q+2*q*q)/d.sqrt()
    angular_maximum = central+2*green*first+green**2*mixed
    assert angular_maximum < enclose(Q(97, 10))
    print("Bilinear kernel L1 error <", float(error.upper()), flush=True)
    print("Bilinear zero-angle mass <", float(angular_maximum.upper()), flush=True)
    return angular_maximum


def directed_score_coefficients(widths, edges, scale):
    panels = len(widths)
    survival = []
    for edge in edges:
        if edge:
            x = -enclose(edge).log()/scale
            survival.append([(-x).exp(), *gamma_survival(x,SCORE_HEAD)])
        else:
            survival.append([arb(0)]*(SCORE_HEAD+1))
    masses = arb_mat(SCORE_HEAD+1, panels, [
        survival[k][n]-survival[k+1][n]
        for n in range(SCORE_HEAD+1) for k in range(panels)
    ])
    widths = [list(map(enclose,row)) for row in widths]
    pi = arb.pi()
    sines = arb_mat([
        [v if m == 0 else (m*v).sin_pi()/(m*pi)
         for m in range(SCORE_HEAD+1) for v in row]
        for row in widths
    ])
    means = masses*sines
    angular = [cosine_weights(n) for n in range(SCORE_HEAD+1)]
    result = []
    for row in widths:
        cosines = [[(m*v).cos_pi() for v in row] for m in range(SCORE_HEAD+1)]
        coefficients = []
        for n in range(SCORE_HEAD+1):
            values = [arb(0)]*3
            for m, raw in angular[n]:
                weight = 2*enclose(raw)
                for i in range(3):
                    values[i] += weight*means[n,3*m+i]*cosines[m][i]
            coefficients.append(
                (values[0]-values[2], values[1]-values[2], values[0]-values[1])
            )
        result.append(coefficients)
    return result


def verify_price_bound(r, widths, edges):
    """Integral of the range of the three exact scores, after volume prices."""
    d = 1-r*r
    kappa = r*r/d
    score = directed_score_coefficients(widths, edges, d)
    cutoff = enclose(CUTOFF)
    breaks = [(-enclose(v).log()).sqrt() for v in edges[:-1]]+[cutoff]
    prices = list(map(enclose, (PRICE[0]-PRICE[2], PRICE[1]-PRICE[2], PRICE[0]-PRICE[1])))
    total = arb(0)
    for k, (a,b) in enumerate(zip(breaks,breaks[1:])):
        assert b > a
        count = max(1, ceil(float((b-a).upper())*SCORE_MESH))
        for j in range(count):
            lo = a+(b-a)*j/count
            hi = a+(b-a)*(j+1)/count
            x = lo.union(hi)
            t = x**2
            decay = (-kappa*t).exp()
            powers = [decay,(kappa*arb.pi()).sqrt()*x*decay]
            for n in range(2,SCORE_HEAD+1):
                powers.append(powers[n-2]*2*kappa*t/(n-1))
            out = [-price for price in prices]
            for factor,row in zip(powers,score[k],strict=True):
                for i in range(3):
                    out[i] += factor*row[i]
            total += max(abs(value).upper() for value in out)*((-lo**2).exp()-(-hi**2).exp())

    tail = 4*d*r**(SCORE_HEAD+1)*((SCORE_HEAD+2)/(1-r)+r/(1-r)**2)
    total += tail+(2+max(abs(v).upper() for v in prices))*(-cutoff**2).exp()
    assert total < enclose(PRICE_ERROR)
    print("Integrated exact score range <", float(total.upper()), flush=True)


def main():
    ctx.prec = 192
    exact_rate, edges, widths = fixture(TRIAL)
    assert exact_rate == RATE and len(widths) == 48
    r = enclose(RATE)
    kernel_maximum = verify_kernel_bounds(r,enclose(CUTOFF),enclose(STEP))
    verify_price_bound(r,widths,edges)

    gain, _, tail = difference_comparison(r,edges,widths)
    reference = enclose(Q(1343,10**6))
    assert gain+tail < -reference

    eps = enclose(ENERGY_ERROR)
    width = enclose(CUBE)
    tail_price = enclose(max(PRICE)-min(PRICE))*(-enclose(CUTOFF)**2).exp()
    expense = 2*eps+width*(enclose(PRICE_ERROR)+4*eps)+2*width**2*kernel_maximum+tail_price
    # The difference of the two stability derivatives is at most 2/[3(1-u)].
    transport = enclose(Q(2,3)*RATE_RADIUS/(1-RATE-RATE_RADIUS))
    final_margin = reference-expense-transport
    assert final_margin > enclose(Q(1,40000))
    print("Full symmetric rate band deficit >", float(final_margin.lower()), flush=True)


if __name__ == "__main__":
    main()
