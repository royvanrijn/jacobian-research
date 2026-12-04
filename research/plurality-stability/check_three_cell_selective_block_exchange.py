"""Directed head lower bound for swapping two independent Gaussian rings."""
import argparse

from flint import arb, ctx


def normal_polynomials(x, degree, roots):
    values = [arb(1)]
    if degree > 0:
        values.append(x)
    for n in range(1, degree):
        values.append((x * values[-1] - roots[n] * values[-2]) / roots[n + 1])
    return values


def panel_moments(count, degree, extent, radial_edges):
    """Enclose all projected conditional Hermite integrals on each panel."""
    basis = [(a, b) for a in range(degree + 1) for b in range(0, degree + 1 - a, 2)]
    roots = [arb(n).sqrt() for n in range(degree + 1)]
    sqrt_two = roots[2]
    inv_norm = 1 / (2 * arb.pi()).sqrt()
    width = arb(2 * extent) / count
    moments = [[[] for _ in basis] for _ in range(3)]
    for panel in range(count):
        left = -extent + panel * width
        x = left.union(left + width)
        x_squared = x ** 2 if not x.contains(0) else arb(0).union(x.abs_upper() ** 2)
        projected = normal_polynomials(x, degree, roots)
        density = inv_norm * (-x_squared / 2).exp()
        primitives = []
        for radial_edge in radial_edges:
            v_squared = (2 * radial_edge - x_squared).nonnegative_part()
            v = v_squared.sqrt()
            phi_v = inv_norm * (-v_squared / 2).exp()
            hermites_v = normal_polynomials(v, degree - 1, roots)
            primitives.append(
                [(v / sqrt_two).erf()]
                + [-2 * phi_v * hermites_v[b - 1] / roots[b] for b in range(2, degree + 1, 2)]
            )
        for j, (a, b) in enumerate(basis):
            inner, outer = (values[b // 2] for values in primitives)
            scale = density * projected[a] * width
            for i, value in enumerate((inner, outer - inner, arb(b == 0) - outer)):
                moments[i][j].append(scale * value)
    return basis, moments


def signed_panel_totals(moments):
    values = []
    for line in moments:
        suffixes = []
        right = arb(0)
        for value in reversed(line):
            suffixes.append(right)
            right += value
        left = arb(0)
        signed = []
        for value, right in zip(line, reversed(suffixes)):
            signed.append(left - right)
            left += value
        values.append(signed)
    return values


def exchange_energy(count, degree, extent, rho, radial_edges):
    basis, moments = panel_moments(count, degree, extent, radial_edges)
    absolute = [[[v.abs_upper() for v in m] for m in label] for label in moments]
    prefixes = [signed_panel_totals(label) for label in moments]
    tail_mass = (arb(extent) / arb(2).sqrt()).erfc()
    # Discarded pairs have at least one projected coordinate outside the grid.
    # Cauchy-Schwarz uses the exact unit L^2 norms of the Hermite probes.
    tail = 2 * tail_mass.sqrt()
    zero = arb(0)
    # Each nonzero coefficient is antisymmetric in its multi-indices.
    result = arb(0)
    for p, alpha in enumerate(basis):
        for q in range(p):
            beta = basis[q]
            order = sum(alpha) + sum(beta)
            if order > degree or order % 2 == 0:
                continue
            coefficients = [arb(0) for _ in range(3)]
            for low, high in ((0, 1), (0, 2), (1, 2)):
                direct = sum((x * y for x, y in zip(moments[high][p], prefixes[low][q])), zero)
                reverse = sum((x * y for x, y in zip(moments[high][q], prefixes[low][p])), zero)
                error = 2 * tail
                error += sum((x * y for x, y in zip(absolute[high][p], absolute[low][q])), zero)
                error += sum((x * y for x, y in zip(absolute[high][q], absolute[low][p])), zero)
                assert error.is_finite()
                bracket = direct - reverse + arb(0, error.abs_upper())
                coefficients[high] += bracket
                coefficients[low] -= bracket
            result += 2 * rho ** order * sum((term ** 2 for term in coefficients), zero)
    return result


def radial_head(rho, edges, cutoff):
    """Stability above 1/3 through Hermite degree 2*cutoff."""
    rings = [[arb(1), 1 - edge] for edge in edges]
    result = arb(0)
    for n in range(1, cutoff + 1):
        primitive = []
        for edge, values in zip(edges, rings):
            primitive.append((-edge).exp() * (values[-2] - values[-1]))
            values.append(((2 * n + 1 - edge) * values[-1] - n * values[-2]) / (n + 1))
        first, outer = primitive
        result += rho ** (2 * n) * (first ** 2 + (outer - first) ** 2 + outer ** 2)
    return result


def conditional_radial_cdf(source_radius, cutoff_radius, rho):
    """Enclose the radial conditional CDF using a Poisson mixture."""
    variance = 1 - rho ** 2
    rate = rho ** 2 * source_radius / variance
    cutoff = cutoff_radius / variance
    poisson_term = (-rate).exp()
    gamma_term = (-cutoff).exp()
    gamma_sum = gamma_term
    result = arb(0)
    for k in range(31):
        result += poisson_term * (1 - gamma_sum)
        poisson_term *= rate / (k + 1)
        gamma_term *= cutoff / (k + 1)
        gamma_sum += gamma_term
    assert rate < 32
    tail = poisson_term / (1 - rate / 32)
    return result + arb(0).union(tail)


def check_winner_prices(rho, edges):
    inner, outer = edges
    price_inner = 2 * conditional_radial_cdf(inner, inner, rho)
    price_inner -= conditional_radial_cdf(inner, outer, rho)
    price_outer = 1 - 2 * conditional_radial_cdf(outer, outer, rho)
    price_outer += conditional_radial_cdf(outer, inner, rho)
    assert arb(68) / 1000 < price_inner < arb(69) / 1000
    assert arb(18) / 1000 < price_outer < arb(19) / 1000
    print("Stationary prices", price_inner, price_outer, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels", type=int, default=65536)
    args = parser.parse_args()
    ctx.prec = 100
    rho = arb(3) / 4
    edges = [arb(3).log() - arb(2).log(), arb(3).log()]
    check_winner_prices(rho, edges)
    cutoff = 24
    radial_upper = radial_head(rho, edges, cutoff) + 2 * rho ** (2 * cutoff + 2) / 3
    exchange_head = exchange_energy(args.panels, 7, 8, rho, edges)
    gain = exchange_head / 4 - radial_upper / 2
    print("centred source stability upper", radial_upper.upper(), flush=True)
    print("exchange head lower", exchange_head.lower(), flush=True)
    print("stability gain lower", gain.lower(), flush=True)
    assert gain > arb(59) / 100000
    assert gain - 4 * (arb(-25) / 2).exp() > arb(57) / 100000


if __name__ == "__main__":
    main()
