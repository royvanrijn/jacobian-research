\\ Return the unique twist of minimal dyadic conductor among -4, 8, -8.
\\ The input is a minimal model, with exponent 4 or 6 and defect 2 or 6.
basecurve(a)={
  my(E=ellinit(a), D=[-4,8,-8], out=[], F, n);
  for(i=1,#D,
    F=ellminimalmodel(elltwist(E,D[i]));
    n=elllocalred(F,2)[1];
    if(n<=2,
      if(#out,error("ambiguous twist"));
      out=[D[i],n,ellap(F,2),valuation(E.disc,2),valuation(F.disc,2),ellglobalred(F)[1],F[1..5]]));
  if(!#out,error("missing twist"));
  print(out)
};
