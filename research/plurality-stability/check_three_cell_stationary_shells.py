from flint import arb, ctx

ctx.prec = 200
INNER = (arb(3) / 2).log()
OUTER = arb(3).log()


def cdf(r, observation, threshold):
    d = 1 - r * r
    lam = r * r * observation / d
    z = threshold / d
    poisson_weight = (-lam).exp()
    gamma_term = (-z).exp()
    gamma_sum = gamma_term
    result = arb(0)
    for k in range(129):
        result += poisson_weight * (1 - gamma_sum)
        poisson_weight *= lam / (k + 1)
        gamma_term *= z / (k + 1)
        gamma_sum += gamma_term
    assert 0 <= lam and lam < 130
    tail_upper = (poisson_weight / (1 - lam / 130)).upper()
    return result.union(result + tail_upper)


def scores(r, radius_squared_half):
    c1 = cdf(r, radius_squared_half, INNER)
    c2 = cdf(r, radius_squared_half, OUTER)
    return c1, c2 - c1, 1 - c2


def check(r):
    s0 = scores(r, arb(0))
    s1 = scores(r, INNER)
    s2 = scores(r, OUTER)
    price12 = s1[0] - s1[1]
    price23 = s2[1] - s2[2]
    first_at_zero = s0[0] - s0[1] - price12
    second_at_zero = s0[1] - s0[2] - price23
    second_at_inner = s1[1] - s1[2] - price23
    first_at_outer = s2[0] - s2[1] - price12
    assert abs(price12) < arb(1) / 50
    assert arb(3) / 50 < price23 < arb(7) / 100
    assert first_at_zero > arb(96) / 100
    assert second_at_zero < -arb(47) / 1000
    assert second_at_inner > arb(38) / 100
    assert first_at_outer < -arb(47) / 100
    print(
        float(r), float(price12), float(price23), float(first_at_zero),
        float(second_at_zero), float(second_at_inner), float(first_at_outer),
    )


if __name__ == "__main__":
    check(arb(19) / 20)
    check(arb(97) / 100)
