\\ Finite cross-check of the dyadic conductor table in PARI/GP 2.15.4.
default(parisizemax, 1024M);
test(n,k) = {
  my(m=mfinit([2^n,k],0), d=mfdim(m));
  if(!d, return(0));
  my(tab=if(n==3, [[3,5],[5,7]],
         if(n==4, [[3,3]], [[if(n%2,3,5), 2^(4-ceil(n/2))]])));
  for(i=1,#tab,
    my(l=tab[i][1], depth=tab[i][2]);
    my(f=charpoly(mfheckemat(m,l)-(1+l^(k-1))));
    if(Set(newtonpoly(f,2))!=[depth], error([n,k,l])));
  return(d)
}
control() = {
  my(sumd=0, cnt=0);
  for(n=3,10, forstep(k=2,22,2,
    if((k-1)*2^n<3000,
      my(z=test(n,k)); sumd+=z; cnt+=(z>0))));
  if(cnt!=63 || sumd!=1369, error([cnt,sumd]));
  print("63 nonempty newspaces, total dimension 1369")
}
control()
quit
