"""Directed physical D875–D900 probe transfer on three correlation bands."""
from fractions import Fraction as Q
import json
from flint import arb_mat, ctx
from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows, WITNESSES
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_radial_angular_probe_transition import probe_vector

LEFT = Q(221,250)
N = 48
LAMBDA = Q(16,25)
ALPHA = Q(47,50)
CASES = (
    (".886", "2621/25000000", ".89392", "51909/100000", "12377/40000",
     "73033/100000", "367023/1000000", "944003/50000", "1866097/1000000"),
    (".888", "132571/1000000000", ".89891", "24987/50000", "62213/200000",
     "36109/50000", "373939/1000000", "892233/50000", "185879/100000"),
    (".890", "33521/200000000", ".90399", "2987/6250", "312639/1000000",
     "3567/5000", "381973/1000000", "80851/5000", "909271/500000"),
)

def main():
    ctx.prec = 420
    candidates = json.loads(WITNESSES.read_text())["point_rank_one"]
    references = (Q(7,8),Q(9,10))
    directions = {Q(e["rate"]):tuple(e["direction"]) for e in candidates}
    assert all(len(directions[ref])==N for ref in references)
    identity = arb_mat([[int(i == j) for j in range(N)] for i in range(N)])
    row = sharp_rows(LEFT,True)
    for record in CASES:
        upper,epsilon,c,cl,ml,cu,mu,ce,me = map(Q,record)
        assert LEFT<upper and 0<epsilon<c<1
        G,tail = sharp_gram(row,upper,N)
        assert tail<enclose(epsilon)
        positive_pivots(G)
        M = identity - enclose(1-epsilon)*G.inv()
        a,b = (probe_vector(directions[ref],N,upper,ref) for ref in references)
        precision = identity-enclose(LAMBDA)*b*b.transpose()
        positive_pivots(precision)
        p0 = positive_pivots(enclose(c-epsilon)*precision.inv()-G)
        p1 = positive_pivots(a*a.transpose()-enclose(cl)*b*b.transpose()-enclose(ml)*M)
        p2 = positive_pivots(b*b.transpose()-enclose(cu)*a*a.transpose()-enclose(mu)*M)
        v = a-enclose(ALPHA)*b
        p3 = positive_pivots(b*b.transpose()-enclose(ce)*v*v.transpose()-enclose(me)*M)
        print("D900 band",LEFT,upper,"tau",LAMBDA,"c",c,
              "ratio squared interval",cl,1/cu,"ellipse radius squared",1/ce,
              "minimum directed pivots",*[float(x) for x in (p0,p1,p2,p3)],flush=True)

if __name__=="__main__":
    main()
