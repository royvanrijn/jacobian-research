\\ Controls at conductor 431: rank, 2-Selmer bounds, modular degree, Atkin-Lehner sign, dyadic splitting.
\\ Part 1 of 3 of ../data/watkins_431.txt (PARI/GP 2.15.4); see research/arithmetic/HECKE_WATKINS_SCALAR_AT_TWO.md.
\\ Usage: (gp -fq < watkins_controls_431.gp; gp -fq < watkins_block_431.gp; gp -fq < watkins_selmer_431.gp) > ../data/watkins_431.txt
default(parisize, "200M");
print(version());
show(name, a) = {
  my(E = ellinit(a), md = ellmoddegree(E), r = ellrank(E), ar = ellanalyticrank(E), d = ellglobalred(E));
  my(cub = elldivpol(E, 2), fa = factorpadic(cub, 2, 8));
  print(name, " ", a, "  conductor ", d[1], "  disc ", factor(E.disc));
  print("  a2=", ellap(E, 2), " a431=", ellap(E, 431), " rootno=", ellrootno(E));
  print("  modular degree ", md, "  v2=", valuation(md, 2));
  print("  ellrank [lower, upper(sel2-based), ...] ", r[1..2], "  analytic rank ", ar[1]);
  print("  2-division polynomial over Q2: ", #fa[,1], " factors, degrees ", apply(poldegree, fa[,1]~));
  print("  torsion ", elltors(E)[1]);
}
show("E0", [1,0,0,0,-1]);
show("E1", [1,-1,1,-9,-8]);
print("elldata check: ", iferr(ellsearch(431), err, "no elldata"));
