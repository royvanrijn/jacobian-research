\\ Level 431: the residual block of E0,E1, its Fricke signs, and the lengths of lem:signorder.
\\ Part 2 of 3 of ../data/watkins_431.txt; usage in watkins_controls_431.gp.
\\ Block members: 2-adic factors of newform coefficient fields with a_p = a_p(E0) mod the 2-adic
\\ maximal ideal for p in P; x = T_3 + 1; f and q are the characteristic polynomials of x on the
\\ Fricke eigenspaces W_N = -1 (a_431 = +1) and W_N = +1 (a_431 = -1).
\\ Predictions (series, lem:signorder with e=1,t=1): v2(m_E0) = 1 + v(q'(b0)) = 1 (q linear),
\\ v2(m_E1) = v(f'(b1)) - 1, so v(f'(b1)) = 4 if v2(m_E1) = 3.
default(parisize, "400M");
N = 431;
mf = mfinit([N, 2], 0);
L = mfeigenbasis(mf);
F = mffields(mf);
E0 = ellinit([1,0,0,0,-1]);
P = [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59];
B = 431;
liftc(c) = if (type(c) == "t_POLMOD", lift(c), c);
blk = List();
{
for (i = 1, #L,
  c = mfcoefs(L[i], B);
  pol = F[i];
  fa = factorpadic(pol, 2, 40);
  for (j = 1, #fa[,1],
    Pj = fa[j,1];
    ok = 1;
    for (k = 1, #P,
      p = P[k];
      d = liftc(c[p+1]) - ellap(E0, p);
      if (valuation(polresultant(Pj, d + 0*'y, 'y), 2) <= 0, ok = 0; break));
    if (ok,
      a431 = liftc(c[N+1]);
      chx = polresultant(Pj, 'X - (liftc(c[4]) + 1) + 0*'y, 'y);
      listput(blk, [i, j, poldegree(Pj), a431, chx]);
      print("block: orbit ", i, " (deg ", poldegree(pol), ") 2-adic factor ", j,
            " deg ", poldegree(Pj), " a431=", a431))));
}
fminus = prod(k = 1, #blk, if (blk[k][4] == 1, blk[k][5], 1));
fplus  = prod(k = 1, #blk, if (blk[k][4] == -1, blk[k][5], 1));
print("deg f (W=-1, a431=+1) = ", poldegree(fminus), "   deg q (W=+1, a431=-1) = ", poldegree(fplus));
b0 = ellap(E0, 3) + 1;
E1 = ellinit([1,-1,1,-9,-8]); b1 = ellap(E1, 3) + 1;
print("b0 = ", b0, "  b1 = ", b1);
print("E0: v(q'(b0)) = ", valuation(subst(deriv(fplus, 'X), 'X, b0), 2), "  => predicted v2(m) = 1 + that");
print("E1: v(f'(b1)) = ", valuation(subst(deriv(fminus, 'X), 'X, b1), 2), "  => predicted v2(m) = that - 1");
print("actual v2(m): E0 ", valuation(ellmoddegree(E0), 2), "  E1 ", valuation(ellmoddegree(E1), 2));
