"""Directed constants for the regional mixture and width transport (WT3)."""
from fractions import Fraction as Q

from flint import arb, ctx

from check_three_cell_asymmetric_995_tail import interval as A
from check_three_cell_independent_tail_995 import LEFT, RIGHT


def main():
    ctx.prec = 130
    l,u = map(A,(LEFT,RIGHT))
    dl,du = 1-l*l,1-u*u
    pi = arb.pi()
    L = (arb(4)/3).log()
    alpha,cosine = map(A,map(Q,(".758",".805")))
    p,q = (1-alpha)/dl,(1-u*u*cosine*cosine/alpha)/dl
    assert p>0 and q>0
    row_bound = (-p*L).exp()/(du*p*q)
    row = Q(".000310")
    assert row_bound < A(row)

    small,osc,direction = map(Q,(".0014",".01",".000586"))
    maximum = 200*direction+osc
    assert (pi*A(Q(".330")-maximum)).cos() < cosine
    assert 2*(Q(".356")+maximum)<1
    assert small < maximum
    signed_prices = tuple(map(Q,("1.4998e-7","1.2883e-7","2.0112e-7")))
    total = sum(signed_prices)
    adverse = Q("5.6544e-6")-row*small**2

    def leading_credit(low):
        return min(low*total+(upper-low)*min(signed_prices)
                   -Q("1e-7")-row*(upper*direction+osc)**2
                   for upper in (low,200))

    fixed_wide,fixed_inner = Q("-4.24e-6"),Q("3e-8")
    weighted_full = (pi/2).sqrt()
    weighted_core = weighted_full*L.sqrt().erf()-A(Q(3,4))*(2*L).sqrt()
    factor = 8*pi*u/(2*pi*du).sqrt()
    core,tail = factor*weighted_core,factor*(weighted_full-weighted_core)

    cases = (
        (fixed_inner, ".00003", "0", "5e-9"),
        (fixed_inner+adverse, ".00045", "0", "8.7e-8"),
        (fixed_wide+min(adverse,leading_credit(Q(21,2))), ".00014", "0", "7.6e-8"),
        (fixed_wide+leading_credit(158), ".00135", ".00025", "1.95e-6"),
        (fixed_wide+leading_credit(200), ".00175", "0", "1.99e-6"),
    )
    for credit,height,tail_height,threshold in cases:
        c,t = map(Q,(height,tail_height))
        debit = core*A((Q(3,2)*c)**2)+tail*A((Q(3,2)*t)**2)
        result = A(credit)-debit
        assert result>A(Q(threshold)), result
        print("WT3 deficit lower",result.lower(),"core",c,"tail",t)


if __name__=="__main__":
    main()
