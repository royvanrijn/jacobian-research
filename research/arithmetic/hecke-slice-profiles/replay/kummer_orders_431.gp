\\ Exact identities in the rational function field, no finite sampling.
\\ Run from the repository root with gp -qf -s 64M on this file.
assertzero(z,name)=if(z!=0,error(name));
{
  \\ x and u are the shifted abscissae X and q. f,g,h are indeterminates.
  d = x*u-f;
  w = (u+x^2+g*x+h)/d;
  x1 = u*w-x-g; u1 = f*w;
  assertzero(x*x1-u-u1-h,"first incidence");
  assertzero(u*u1-f*(x+x1+g),"second incidence");
  assertzero((u1+x1^2+g*x1+h)/(x1*u1-f)-u/f,"inverse graph");
}
\\ The addition slopes have squared numerators F(s)+F(t) +/- 2 y_s y_t.
cubic(s,a,b,c)=s^3+a*s^2+b*s+c;
{
sumprod(s,t,a,b,c)=
  my(v=cubic(s,a,b,c),z=cubic(t,a,b,c),k=(s-t)^2,
     m=(v+z)/k-a-s-t,prod=m^2-4*v*z/k^2);
  assertzero(m-((s+t)*(s*t+b)+2*a*s*t+2*c)/k,"addition sum");
  assertzero(prod-((s*t-b)^2-4*c*(s+t+a))/k,"addition product");
  [2*m,prod];
}
{
  sp=sumprod(x,u,g,h,f);
  \\ Keep only polynomial numerators after multiplying by d^2.
  t=x1*d; v=u1*d;
  px=(x*t-h*d)^2-4*f*d*((x+g)*d+t);
  pu=(u*v-g*f*d)^2-4*f^2*d*((u+h)*d+v);
  sx=(x*d+t)*(x*t+h*d)+2*g*x*t*d+2*f*d^2;
  su=(u*d+v)*(u*v+g*f*d)+2*h*u*v*d+2*f^2*d^2;
  assertzero(px-(u*d-v)^2,"first difference ratio");
  assertzero(pu-f^2*(x*d-t)^2,"second difference ratio");
  assertzero(su-f*sx,"reciprocal sums");
  \\ The determinants of the two linear fractional maps on fixed lines.
  assertzero(-f^2-u*(u^2+h*u+f*g)+cubic(u,h,g*f,f^2),"fixed q");
  assertzero(-f^2-x*f*(x^2+g*x+h)+f*cubic(x,g,h,f),"fixed X");
  print("Graph, addition, reciprocal pairs and line determinants passed.");
}
