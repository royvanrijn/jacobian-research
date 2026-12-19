#!/usr/bin/env python3
"""Verify the field inputs at 26855 using PARI/GP 2.15.4.

The two Frobenius rows use the simple and ramified places above 41.
No modular symbols, Hecke actions, theta coefficients or witness masks enter.
"""
import json
from pathlib import Path
import subprocess


def require(condition, label):
    if not condition:
        raise ValueError(label)


def fields():
    prediction = json.loads((Path(__file__).resolve().parents[1] /
                             "data/pilot/prediction_26855.json").read_text())
    require(prediction["level"] == 26855 and prediction["coordinates"] ==
            {"w": "T_23 + 1", "z": "T_3 T_23^4 + 1"} and
            prediction["prediction"] == "w^16 z^2 = z^6 != 0", "committed test")
    program = """
    {
      candidates=0; ranktwo=0; three=0; possible=[];
      forstep(N=7,26855,8,
        if(!issquarefree(N)||omega(N)<3,next); candidates++;
        k=bnfinit(x^2-x+(1+N)/4,1); if(!bnfcertify(k),error("quadratic"));
        if(#select(z->z%4==0,k.cyc)!=2,next); ranktwo++;
        if(k.no%3,next); three++;
        c=bnfisprincipal(k,idealprimedec(k,2)[1],0);
        idx=select(j->k.cyc[j]%3==0,vector(#c,j,j));
        if(#idx>1||c[idx[1]]%3==0,possible=concat(possible,[N]))
      );
      N=26855; k=bnfinit(x^2-x+6714,1);
      if(!bnfcertify(k)||k.cyc!=[48,4],error("class group"));
      pp=[2,3,23,5,41,131];
      cl=vector(6,j,my(pr=idealprimedec(k,pp[j])[1],v=bnfisprincipal(k,pr,0));
        if(pr.f!=1,error("residue degree"));[v[1]%16,v[2]%4]);
      P=x^3-x^2-30*x-80; K=bnfinit(P,1);
      if(!polisirreducible(P)||K.disc!=-N||K.index!=2||!bnfcertify(K)||K.no!=1,error("cubic"));
      roots=polrootspadic(P,2,70);
      if(#roots!=3||#idealprimedec(K,2)!=3,error("2"));
      unit=lift(-norm(K.fu[1])*K.fu[1]);
      vals=vecsort(vector(3,j,my(y=subst(unit,x,roots[j]));
        if(padicprec(y,2)<3,error("unit"));lift(y)%8));
      rows=vector(3,j,my(p=pp[3+j],pr=select(v->v.e==2,idealprimedec(K,p))[1]);
        concat([p%4==3,nfmodpr(K,unit,pr)^((p-1)/2)!=1],
          vector(3,i,kronecker(if(i==j,-N/p,pp[3+i]),p)==-1)));
      if(#idealprimedec(K,3)!=1||#idealprimedec(K,23)!=1,error("cubic Frobenius"));
      if(nfeltnorm(K,unit)!=-1,error("norm"));
      places=idealprimedec(K,41);
      if(#places!=2||-N/41%41!=1,error("places at 41"));
      basis=[-1,unit,5,-N/41,131];
      localbits=vector(2,i,my(v=select(t->t.e==i,places)[1]);
        if(v.f!=1,error("degree above 41"));
        vector(5,j,my(u=nfmodpr(K,basis[j],v));if(u==0,error("nonunit"));u^20!=1));
      chi=vector(5,i,kronecker(41,[2,3,5,23,131][i]));
      print([candidates,ranktwo,three,possible,cl,vals,rows,localbits,chi])
    }
    """
    total, two, three, possibles, cl, vals, rows, localbits, chi = json.loads(
        subprocess.check_output(["gp", "-q"], input=program, text=True))
    require((total, two, three, possibles) == (704, 24, 10, [26855]), "minimality")
    require(vals == [1, 1, 7] and rows == [[0, 1, 0, 0, 0]]*2 + [[1, 0, 0, 0, 1]], "rows")

    require(chi == [1, -1, 1, 1, 1], "character of conductor 41")
    simple, ramified = localbits
    require(simple == [0]*5 and ramified == rows[1], "Frobenius evaluations at 41")
    upper = [x ^ y for x, y in zip(simple, ramified)]
    require(upper == [0, 1, 0, 0, 0], "derivative row at 41")
    print(f"PASS simple {simple}, ramified {ramified}, upper right {upper}, signs {chi}")

    def mult(a, i):
        return [i*a[0] % 16, i*a[1] % 4]

    def plus(a, b):
        return [(a[0]+b[0]) % 16, (a[1]+b[1]) % 4]

    c, d, r, p5, p41, p131 = cl
    require(mult(c, 16) == mult(d, 4) == [0, 0] and
            len({tuple(plus(mult(c, i), mult(d, j))) for i in range(16) for j in range(4)}) == 64,
            "basis")
    require(r in [mult(c, i) for i in range(1, 16, 2)], "23 generates the line of 2")
    require(mult(c, 8) == p41 and mult(d, 2) == p131 and plus(p41, p131) == p5, "ramified")
    print(f"PASS {total} levels, {two} of 4-rank two, {three} with 3-torsion, possible {possibles}")
    print(f"PASS projected classes {cl}, residues {vals}, rows {rows}")


if __name__ == "__main__":
    fields()
