\\ Dyadic Hilbert bits of the 2-Selmer group and the deeper column b' at the two fields of the
\\ open cotangent row below 200000 (PARI/GP 2.15.4).
\\ Usage: gp -fq < second_order_columns.gp
\\ Sel_2(K) is spanned by -1, the fundamental unit u and a generator of b^2 for an ideal b of order 2
\\ in Cl(K) = Z/4.  For every nonzero element z it prints the bits eps_v(z) = [(z,-1)_v = -1] and
\\ gamma_v(z) = [(z,2)_v = -1] at the three dyadic places, in PARI's order of idealprimedec(K,2), and
\\ the column b'_v = (class of p_v)/2 mod 2.  The retained output is
\\ ../data/second_order_columns.txt.
bits(K, z, D, t) = vector(3, k, nfhilbert(K, z, t, D[k]) == -1);
doit(f) = {
  my(K = bnfinit(f, 1), D = idealprimedec(K, 2), u, b2, a, sel);
  if (!bnfcertify(K) || K.cyc != [4] || #D != 3, error("field"));
  u = nfbasistoalg(K, K.fu[1]);
  b2 = idealpow(K, K.gen[1], 2);
  a = nfbasistoalg(K, bnfisprincipal(K, idealpow(K, b2, 2))[2]);
  sel = [-1, u, a];
  print("field ", f, " disc ", K.disc, " dyadic classes ", vector(3, k, bnfisprincipal(K, D[k], 0)[1]));
  for (m = 1, 7,
    print("  ", if (bittest(m, 0), "-1 ", ""), if (bittest(m, 1), "u ", ""), if (bittest(m, 2), "a0 ", ""),
          ": eps ", bits(K, prod(i = 1, 3, if (bittest(m, i - 1), sel[i], 1)), D, -1),
          " gamma ", bits(K, prod(i = 1, 3, if (bittest(m, i - 1), sel[i], 1)), D, 2)));
  print("  b' ", vector(3, k, (bnfisprincipal(K, D[k], 0)[1] / 2) % 2));
}
doit(x^3 + 49*x - 114);
doit(x^3 - 47*x - 242);
