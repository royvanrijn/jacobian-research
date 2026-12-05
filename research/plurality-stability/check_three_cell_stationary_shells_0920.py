
from fractions import Fraction as Q
from flint import arb,ctx
from check_three_cell_stationary_shells import scores, INNER, OUTER
from check_three_cell_radial_purity_extension import simplex, radial_caps
from check_three_cell_radial_angular_prices import enclose

def disk_derivative(r,observation,threshold):
    d=1-r*r
    k=r*r/d
    lam,z=k*observation,threshold/d
    term=(-lam-z).exp()*z
    series=arb(0)
    for n in range(129):
        series+=term
        term*=lam*z/((n+1)*(n+2))
    q=lam*z/(130*131)
    assert q<1
    tail=(term/(1-q)).upper()
    return -k*series.union(series+tail)


def test(left,right):
    ctx.prec=200
    r=enclose(left).union(enclose(right))
    first=scores(r,arb(0))
    inner=scores(r,INNER)
    outer=scores(r,OUTER)
    c=inner[0]-inner[1]
    h=outer[1]-outer[2]
    D_derivative=2*disk_derivative(r,INNER,INNER)-disk_derivative(r,INNER,OUTER)
    E_derivative=2*disk_derivative(r,OUTER,OUTER)-disk_derivative(r,OUTER,INNER)
    all_gaps=(1-abs(c),1-abs(h),first[0]-first[1]-c,
              inner[1]-inner[2]-h,-outer[0]+outer[1]+c,-D_derivative,-E_derivative)
    assert all(v>0 for v in all_gaps), (left,right,all_gaps)
    r0,r1=map(enclose,(left,right))
    R2,R4,R6=radial_caps()
    # Pure circular widths have only radial degrees, starting at two.
    pure=(arb(1)/3+arb(2)/3*r1**8+(r1**2-r1**8)*R2
          +(r1**4-r1**8)*R4+(r1**6-r1**8)*R6)
    value_gap=simplex(r0)-pure
    assert value_gap>0,(left,right,value_gap)
    mix=[]
    for bound in (Q(".05"),Q(".06"),Q(".0625"),Q(".065"),Q(".067"),Q(".07")):
        m=enclose(bound)
        T=(2/(3*m)).log()
        first_cap=64*T.gamma_upper(arb(3)/2)**2/(9*arb.pi()**2)
        mix.append((value_gap-(r1**2-r0**8)*m-(r0-r0**2)*first_cap).lower())
    return min(v.lower() for v in all_gaps),value_gap.lower(),mix

def main():
    lo,hi,step=Q(".892"),Q(".92"),Q(".00005")
    n=(hi-lo)/step
    assert n.denominator==1
    results=[test(lo+i*step,lo+(i+1)*step) for i in range(n.numerator)]
    print("verified exact shell winner and pure shortfall",lo,hi,
          "slabs",len(results),"min margins",float(min(r[0] for r in results)),
          float(min(r[1] for r in results)),flush=True)
    print("minimum near-pure margins at .05 .06 .0625 .065 .067 .07",
          [float(min(v[2][j] for v in results)) for j in range(6)],flush=True)
    assert min(v[2][2] for v in results)>0

if __name__=="__main__":
    main()
