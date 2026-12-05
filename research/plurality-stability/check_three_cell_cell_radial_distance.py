
from fractions import Fraction as Q
from flint import arb,ctx
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_one_dimensional_band import normal_density

BANDS=(
    (".892",".90",".02517","2.426",".0075"),
    (".90",".92",".01771","2.575",".0050"),
)

def main():
    ctx.prec=160
    for a,b,delta,cdf_argument,threshold in BANDS:
        lo,hi,gap,x,e=map(lambda s:enclose(Q(s)),(a,b,delta,cdf_argument,threshold))
        flux=normal_density(enclose(Q(".431")))*(1-hi*hi).sqrt()/(hi*(2/arb.pi()).sqrt())
        lam=gap*(1-hi)*flux/(1-lo*lo*flux)
        min_centroid=(2*lam/3).sqrt()
        assert min_centroid>normal_density(x)
        assert (x/arb(2).sqrt()).erfc()/2>e
        print(a,b,"lambda",float(lam.lower()),"min cell centroid",float(min_centroid.lower()),
              "radial mismatch >",threshold,flush=True)

if __name__=="__main__":
    main()
