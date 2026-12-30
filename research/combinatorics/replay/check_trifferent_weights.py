"""Exact weight-distribution certificates for PROJECTIVE_TRIFFERENT.md."""
from fractions import Fraction as F
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")


def K(n, j, w):
    return sum((-1)**a * 2**(j-a) * comb(w, a) * comb(n-w, j-a)
               for a in range(j+1))


# Multipliers of K_j(w)/K_j(0), scaled by 10^12.
# Each pair gives unshifted and character-weighted sums respectively.
PRICES = {
    7: ({1: -37127387398, 2: -66638900458}, {2: 15231748676}),
    9: ({1: -3671939413, 2: -12589506559, 9: 3730224166},
        {0: 77713003, 9: 29841793325}),
    11: ({1: -1038877015, 2: -5490678830},
         {1: 1190769045, 2: 308145505, 11: 45126775753}),
    13: ({1: -367022173, 2: -1659285182, 5: 4206322760},
         {2: 193329358, 3: 832300214, 12: 64797746416, 13: 76196239913}),
    15: ({1: -202902061, 2: -1276562569, 5: 12706098089, 14: 1144505478},
         {2: 29155742, 4: 32118646, 14: 85364319853, 15: 74419852955}),
    17: ({1: -39309286, 2: -275732174, 8: 5397105158, 15: 85762497},
         {5: 1836104442, 15: 94928099992, 16: 139079070804, 17: 60175567951}),
    19: ({1: -22216782, 2: -116422247, 8: 5442349282, 16: 2551650669, 17: 5179186276},
         {4: 232271711, 5: 463409205, 16: 35855355430, 17: 135298867922,
          18: 140766749809, 19: 45788009935}),
    21: ({1: -5187211, 2: -34898316, 8: 703472321, 11: 953846373, 17: 235611338},
         {2: 4527544, 5: 466417128, 6: 939213238, 7: 2277646107, 8: 1763117893,
          18: 95856921779, 19: 168590388033, 20: 117851541023, 21: 35621640758}),
    23: ({1: -2500552, 2: -13708713, 11: 5314861761, 12: 2257397410, 20: 1574019605},
         {2: 2544178, 3: 8838141, 6: 85333236, 7: 1741102832, 8: 3617022015,
          9: 2202885129, 19: 30693423543, 20: 135181695501, 21: 169160010018,
          22: 95800462113, 23: 27422420588}),
}


def deletion(t):
    n = 2*t+1
    u, v = PRICES[n]
    assert all(0 <= j <= n and (j in (1, 2) or x >= 0) for j, x in u.items())
    assert all(0 <= j <= n and x >= 0 for j, x in v.items())

    def cost(row, w):
        return sum(F(x*K(n, j, w), 10**12*K(n, j, 0)) for j, x in row.items())

    def residual(w, e):
        return e*F(-2, 7)**w - cost(u, w) - e*cost(v, w)

    low = [min(residual(w, 1), residual(w, F(-1, 2))) for w in range(3, n+1)]
    other = min(low[1:])
    lower = residual(0, 1) + (3**t-1)*other + 2*t*min(0, low[0]-other)
    assert lower > 0 and lower**2 > F(45, 49)**n
    print("deletion", n, "ratio squared in millionths >=", (lower**2 * F(49, 45)**n) * 10**6 // 1)


# Multipliers of K_j(w) scaled by 10^10, excluding K_0.
SMALL = {
    (7, 14): [-135997478960, 31831831832, -7247247247, 1103325548, 0, 0,
              70440811, 0, 0, 2965929, 0, 0, 0, 0],
    (7, 15): [-90050898498, 21012019907, -4028371773, 552250721, 0, 0,
              0, 8041092, 0, 0, 0, 0, 0, 2927909, 1305780],
    (7, 16): [-73163659386, 17311174422, -3540149836, 472301361, 0, 0, 0, 0,
              0, 0, 0, 0, 0, 0, 7386304, 0],
    (8, 16): [-238895290352, 56201646091, -12115912209, 2008459076, 0, 0,
              99298887, 6172840, 0, 0, 0, 0, 0, 771605, 37851509, 159569806],
}


def triangles(k, n, cap, target):
    row = SMALL[k, n]
    assert len(row) == n and row[2] <= 0 and min(row[3:]) >= 0
    d, bonus = (2, 48) if n == 14 else (3, 0)

    def cost(w):
        return sum(F(x*K(n, j, w), 10**10) for j, x in enumerate(row, 1))

    def residual(w):
        return 3**max(1, k-n+w) - cost(w) - bonus*((w == 4)-2*(w == 2))

    low = min(map(residual, range(d, n+1)))
    lower = 1 - cost(0) + (3**k-1)*low + 2*cap*3**k*F(row[2], 10**10) - 4*bonus
    assert lower >= target and target**2 >= 9**(2*k)*F(5, 9)**n
    print("rank", k, "length", n, "triangles <=", cap, "count >=", lower // 1)


if __name__ == "__main__":
    assert [K(3, j, 2) for j in range(4)] == [1, 0, -3, 2]
    for t in range(3, 12):
        deletion(t)
    triangles(7, 14, 8, 85291)
    triangles(7, 15, 12, 58231)
    triangles(7, 16, 12, 43403)
    triangles(8, 16, 12, 390625)
