\\ Selmer data at 431 through the cubic field.
\\ Part 3 of 3 of ../data/watkins_431.txt; usage in watkins_controls_431.gp.
\\ Prediction (2-descent): Sel2(E) is inside <eps0>, eps0 the norm-one fundamental unit;
\\ eps0 lies in Sel2(E) iff eps0 is a square at the simple prime above 431 and
\\ eps0 = 1 mod 4 at the dyadic embedding of the connected 2-torsion point.
default(parisize, "200M");
info(name, a) = {
  my(E = ellinit(a), b2 = E.b2, b4 = E.b4, b6 = E.b6, T, K, u, eps, pr, rts, val);
  T = 'X^3 + b2*'X^2 + 8*b4*'X + 16*b6;          \\ X = 4x
  K = bnfinit(T, 1);
  u = lift(nfbasistoalg(K, K.fu[1]));
  eps = if (norm(Mod(u, T)) == 1, u, -u);
  print(name, ": T = ", T, "  disc ", factor(nfdisc(T)), "  class group ", K.cyc,
        "  N(eps0) = ", norm(Mod(eps, T)));
  pr = idealprimedec(K, 431);
  for (k = 1, #pr,
    my(m = nfmodprinit(K, pr[k]), r = nfmodpr(K, eps, m));
    print("   prime above 431 with e=", pr[k].e, " f=", pr[k].f,
          ": eps0 residue is a square? ", issquare(r)));
  rts = polrootspadic(T, 2, 30);
  for (k = 1, #rts,
    val = subst(eps, 'X, rts[k]);
    print("   dyadic root X=", rts[k] + O(2^6), "  v2(x)=", valuation(rts[k], 2) - 2,
          (if (valuation(rts[k], 2) - 2 < 0, "  [connected]", "")),
          "  eps0 mod 8 = ", lift(Mod(truncate(val), 8))));
  \\ descent image of generators
  my(G = ellrank(E)[4]);
  for (k = 1, #G,
    my(z = Mod(4*G[k][1] - 'X, T));
    print("   generator ", G[k], ": (x-e)*eps0 square in K? ",
          #nfroots(K, varhigher("Z")^2 - lift(z*eps)) > 0));
}
info("E0", [1,0,0,0,-1]);
info("E1", [1,-1,1,-9,-8]);
print("fields isomorphic: ", nfisisom(polredabs('X^3+'X^2-64), polredabs('X^3-3*'X^2-136*'X-496)) != 0);
