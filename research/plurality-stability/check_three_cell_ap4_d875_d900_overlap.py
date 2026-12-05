"""Directed D875–D900 comparison on the sharp aligned-pair adverse Gram cone."""
from fractions import Fraction as Q
import json

from flint import arb, arb_mat, ctx
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_radial_angular_probe_transition import probe_vector
from check_three_cell_sharp_aligned_pair import gram, energy, tail
from check_three_cell_sharp_angular_diagonal import WITNESSES

LEFT=Q(221,250)
N=48
DEGREES=36
TAU=Q(3,4)
ALPHA=Q(47,50)
CASES=(
    (".886","720951/1000000000",".87831","31621/50000","152329/500000",
     "75189/100000","332189/1000000","2199069/100000","1796499/1000000"),
    (".888","417677/500000000",".88615","3097/5000","154169/500000",
     "37053/50000","168631/500000","1017841/50000","1767637/1000000"),
    (".890","970999/1000000000",".89412","15121/25000","7817/25000",
     "18231/25000","343331/1000000","1873719/100000","10877/6250"),
)

def cholesky(gram_matrix):
    n=gram_matrix.nrows()
    lower=arb_mat(n,n)
    for i in range(n):
        diag=gram_matrix[i,i]-sum(lower[i,k]**2 for k in range(i))
        assert diag>0,i
        lower[i,i]=diag.sqrt()
        for j in range(i+1,n):
            lower[j,i]=(gram_matrix[j,i]-sum(lower[j,k]*lower[i,k] for k in range(i)))/lower[i,i]
    return lower

def main():
    ctx.prec=1500
    references=(Q(7,8),Q(9,10))
    entries=json.loads(WITNESSES.read_text())["point_rank_one"]
    directions={Q(x["rate"]):tuple(x["direction"]) for x in entries}
    assert all(len(directions[ref])==N for ref in references)
    identity=arb_mat([[int(i==j) for j in range(2*N)] for i in range(2*N)])
    for record in CASES:
        upper,epsilon,c,cl,ml,cu,mu,ce,me=map(Q,record)
        assert LEFT<upper and 0<epsilon<c<1
        G,cap=gram(LEFT,upper,N,1,"origin")
        assert tail(upper,N,DEGREES,cap)<enclose(epsilon)
        lower=cholesky(G)
        H=lower.transpose()*energy(LEFT,upper,N,DEGREES)*lower
        M=H-enclose(1-epsilon)*identity
        probes=(probe_vector(directions[ref],N,upper,ref) for ref in references)
        a,b=(lower.transpose()*arb_mat([*v.tolist(),*[[arb(0)] for _ in range(N)]])
             for v in probes)
        v=a-enclose(ALPHA)*b
        pivots=(
            positive_pivots(enclose(c-epsilon)*identity-H+enclose(TAU)*b*b.transpose()),
            positive_pivots(a*a.transpose()-enclose(cl)*b*b.transpose()-enclose(ml)*M),
            positive_pivots(b*b.transpose()-enclose(cu)*a*a.transpose()-enclose(mu)*M),
            positive_pivots(b*b.transpose()-enclose(ce)*v*v.transpose()-enclose(me)*M),
        )
        print("AP4 band",LEFT,upper,"tau",TAU,"c",c,"ratio squared interval",cl,1/cu,
              "ellipse radius squared",1/ce,
              "minimum directed pivots",*[float(x) for x in pivots],flush=True)

if __name__=="__main__":
    main()
