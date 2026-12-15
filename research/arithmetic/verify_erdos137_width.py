"""Exact margins in ERDOS_137_EXPLICIT_WIDTH.md. Standard library only."""
from fractions import Fraction as Q
from math import factorial


def require(test, name):
    if not test:
        raise ValueError(name)


def log_upper(x):
    """Range reduction and geometric remainder after 18 atanh terms."""
    def reduced(t):
        u = (t - 1) / (t + 1)
        return 2 * (sum(u**n / n for n in range(1, 36, 2)) + u**37 / (37 * (1-u*u)))

    require(x >= 1, "log domain")
    x = Q(x)
    n = (x.numerator // x.denominator).bit_length() - 1
    return n * reduced(Q(2)) + reduced(x / 2**n)


def main():
    L = 10**6
    require((Q(5, 3) - Q("0.0855"))**2 > Q(5, 2) > (2-Q("0.419"))**2, "weights")
    require(1 + (8 + Q("2.419")*Q("1.0001")*(L+6))/Q("0.0855")
            < Q("28.4")*L, "height")
    require((1-Q(6,23**3))*23/(23+Q("0.01")) > Q("0.99"), "derivative")
    require((Q("0.0099") - Q("0.334")/23**2)*10**10/24 - 1 > 12000, "primes")
    require(Q("0.99") - Q("0.334")*101/L > Q("0.9"), "short prime interval")

    d, D, r = 29, 435, 245
    s = (r+1)*d
    require(s == 7134 and D*Q(28, 29)**r < Q("0.081"), "mean value loss")
    require(d*D*log_upper(10**10) < 300000, "small mean value")
    log_g = log_upper(12000) + d*log_upper(Q(3*7200,d))
    require(log_g < 204, "classes")
    require(log_upper(2)+log_g+14400*log_upper(d) < 50000, "repeated entries")
    require(log_upper(2)+2*log_g+log_upper(factorial(d)) +
            Q(14400+D,100) < 640, "inductive factor")
    require(300000 + 650*r < 460000, "iteration")
    require(log_upper(11*L) < Q(L,10) and log_upper(202000*L**2) < Q(L,29),
            "translation and Taylor errors")
    require(903*(1 + 4*2**28) < 2**50, "overlap constant")
    require(min((max(1,t-1)*(29-t) for t in range(1,29))) == 27 and
            Q(2,29) < Q("0.07"), "spacing")
    total = (50*log_upper(2) + d*log_upper(8*d*1000*L)
             + 2*s*log_upper(2000*L) + 460000)
    require(total < Q("0.789")*L and Q(d+2*s,L) < Q("0.015"), "box count")
    require(log_upper(101000*L**2) < Q("0.06")*L, "exceptional indices")
    require(Q(10,40)*Q("1.1") < Q("0.3") and 2*3 < 9, "Fejer")
    print("Width estimates passed at log k = 1000000. Mean value d=29, s=7134.")


if __name__ == "__main__":
    main()
