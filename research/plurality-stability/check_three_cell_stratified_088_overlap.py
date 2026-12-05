"""Directed relative correlation slope from the sharp .88 radial row."""
from fractions import Fraction as Q
import json
from flint import arb, ctx
from check_three_cell_sharp_angular_diagonal import sharp_rows,WITNESSES
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_angular_d875_fourth import verify_radial
from check_three_cell_phase_rate_transport import simplex,slope

LEFT=Q(".88")
HIGH=Q(".880001")
RIGHT=Q(".88000028")
CLASSIFIED=Q(".8800008")

def strip_quadrature(rows,q,step=Q(1,40),outer=Q(12)):
    # Opposite-side strip average is bounded by min(1,9/(4A)), as in
    # THREE_CELL_SIGNED_STRIP_SLOPE_786 without the derivative factor.
    d=1-q*q
    a=(1-q)/(1+q)
    b=q/d
    xpeak=(1/(2*a)).sqrt()
    outer_a=enclose(outer)
    assert xpeak<outer_a/2
    tail_floor=rows[-1][2]
    assert enclose(rows[-1][0]).sqrt()<outer_a/2
    def exterior(ylow):
        value=2*ylow*(-a*ylow**2).exp()/tail_floor
        return (value*(arb.pi()/b).sqrt()).upper()
    tail=exterior(outer_a)
    enclosed_rows=[]
    for left,right,row,core in rows:
        L=enclose(left).sqrt()
        U=enclose(right).sqrt() if right is not None else outer_a
        assert L<U
        enclosed_rows.append((L.lower(),U.upper(),row,core))
    grid=int(outer/step)
    assert grid*step==outer and grid%2==0
    cells=[]
    for j in range(grid):
        xlo=enclose(j*step).lower()
        xhi=enclose((j+1)*step).upper()
        mass=arb(0)
        for L,U,row,core in enclosed_rows:
            vl,vu=max(xlo,L),min(xhi,U)
            if vl>=vu:
                continue
            if core:
                height=2*(-a*vl**2).exp()/row
            elif vl>xpeak:
                height=2*vl*(-a*vl**2).exp()/row
            elif vu<xpeak:
                height=2*vu*(-a*vu**2).exp()/row
            else:
                height=2*xpeak*(-arb(1)/2).exp()/row
            mass+=(height*(vu-vl)).upper()
        cells.append((xlo,xhi,mass.upper()))
    bound=arb(0)
    for xlo,xhi,_ in cells:
        total=tail
        for ylo,yhi,mass in cells:
            sep=max(arb(0),(xlo-yhi).lower(),(ylo-xhi).lower())
            A=(2*b*xlo*ylo).lower()
            factor=(1+min(arb(1),(arb(9)/(4*A)).upper()))/2 if A>0 else arb(1)
            total+=(mass*factor*(-b*sep**2).exp()).upper()
        bound=max(bound,total.upper())
    sep=outer_a/2
    distant=((-b*sep**2).exp()*sum(mass for _,_,mass in cells[:grid//2])).upper()
    bound=max(bound,(distant+exterior(sep)).upper())
    return (bound/d/(arb(1).exp()*enclose(LEFT)*(q/enclose(HIGH)).log())).upper()

def main():
    ctx.prec=120
    rows=sharp_rows(LEFT,fine=True)
    row_mass=sum(c*((-enclose(lo)).exp()-(0 if hi is None else (-enclose(hi)).exp()))
                 for lo,hi,c,core in rows if not core)
    assert row_mass>enclose(Q(".1"))
    print("sharp row mass lower",float(row_mass.lower()),flush=True)
    signed_bound=strip_quadrature(rows,enclose(Q(".92")))
    assert signed_bound<130,signed_bound
    print("relative upper slope",signed_bound,flush=True)
    ctx.prec=384
    pt,=[v for v in json.loads(WITNESSES.read_text())["point_rank_one"] if Q(v["rate"])==Q(".875")]
    verify_radial(rows,HIGH,tuple(pt["direction"]),Q(".6627"),Q(".8682"),Q(".869"))
    small_relative=Q(".13184")*Q(".032")/(Q(".6627")+Q(".032"))
    assert small_relative>130*(CLASSIFIED-LEFT)
    mid_relative=130*Q(".6627")/Q(".131")
    assert Q(".00019")>mid_relative*(RIGHT-LEFT)
    annuli=((Q(".008"),Q(".0515")),(Q(".0103"),Q(".0464")),
            (Q(".0117"),Q(".0442")),(Q(".0138"),Q(".0316")),
            (Q(".0158"),Q(".00019")),(Q(".017"),Q(".00203")),
            (Q(".018"),Q(".00322")),(Q(".019"),Q(".00073")))
    def absolute_slope(reserve):
        lo,hi=map(enclose,(LEFT,HIGH))
        mass=arb(2)/3
        centered=simplex(lo)-arb(1)/3-enclose(reserve)
        alpha=(centered/mass).log()/lo.log()
        assert 1<alpha and 0<centered<mass
        return mass*alpha*hi**(alpha-1)-slope(lo)
    for index,(radius,reserve) in enumerate(annuli):
        assert absolute_slope(radius**2*reserve)<enclose(Q(".7"))
        paid=reserve>mid_relative*(CLASSIFIED-LEFT) or radius**2*reserve>Q(".7")*(CLASSIFIED-LEFT)
        assert paid==(index!=4)
    assert absolute_slope(Q(".0000006"))<enclose(Q(".7"))
    assert Q(".0000006")>Q(".7")*(CLASSIFIED-LEFT)
    print("strict through",RIGHT, "possible branches through",CLASSIFIED, "0.0158–0.017")
if __name__=="__main__":
    main()
