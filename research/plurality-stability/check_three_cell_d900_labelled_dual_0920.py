"""Directed replay of a mixed-label moment bound at 23/25."""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import json
import lzma

import numpy as np
from flint import arb, arb_mat, ctx
from three_cell_d900_labelled_radial import directed_radial_data


J = 16
R = 14
DIM = 42
HEAD = [(m, l) for m in range(1, 8) for l in range(m % 2, m + 1, 2)]


def Q(x):
    x = Fraction(x)
    return arb(x.numerator) / x.denominator


def grid_ends():
    for v in product((0, 1, 2), repeat=3):
        if max(v) == 2 and min(v) == 0 and v < tuple(2-x for x in v):
            yield v


def scalar_descriptors():
    for a in range(R):
        for b in range(a, R):
            for k, i, j in product(range(9), range(3), range(3)):
                if a != b or i <= j:
                    yield ('pair', a, b, k, i, j)
    for a in range(R):
        for i, l in product(range(3), range(8)):
            yield ('circle', a, i, l)
        for l, i in product(range(7), range(3)):
            yield ('alias', a, i, l)
    for a in range(R):
        for u, weight in product(grid_ends(), ((1,1),(3,2),(2,3))):
            yield ('grid', a, u, weight)
    for l in range(8):
        yield ('legendre', l)
    for j in range(len(HEAD)):
        for l in range(8):
            yield ('res_sine', j, l)
        yield ('res_mass', j)


class Proof:
    def __init__(self, packet, radial):
        self.packet = packet
        assert packet['scale'] == 2**40
        self.P = radial['width_table']
        self.S = radial['covariance']
        self.radial = radial
        self.mass = radial['mass']
        self.W = [Q(t) for t in radial['dyadic_covariance_scales']]
        self.dealias = [2 if l < 8 else 1 for l in range(1, 9)]
        self.phase = [[b*(2*arb.pi()*l*k/J).cos() for k in range(J)]
                      for l,b in enumerate(self.dealias, 1)]
        self.sinc2 = [((arb.pi()*l/J).sin()/(arb.pi()*l/J))**2 for l in range(1,9)]
        self.debias = [b/s for b,s in zip(self.dealias,self.sinc2,strict=True)]
        self.L = [[1/arb(2).sqrt(),1/arb(6).sqrt()],[-1/arb(2).sqrt(),1/arb(6).sqrt()],[arb(0),-2/arb(6).sqrt()]]
        self.head = radial['head_probes']
        self.residual = [[arb(0) for _ in range(DIM*(DIM+1)//2)] for _ in range(8)]
        self.bound = arb(radial['radial_objective_const'])
        for (m,l), v in zip(HEAD,self.head,strict=True):
            if l:
                self.trace_outer(l-1,v,(8-m)*Q('23/25')**m*self.debias[l-1])
        self.cap = [[(arb.pi()*q).sin()**2/arb.pi()**2 for q in p]for p in self.P]
        self.inv_grid_precision = 2**24
        self.grid = {}
        # Rounded phase coordinates with a certified error at most two at the
        # integer scale. Everything in the support maximum then is exact.
        m = self.inv_grid_precision
        self.root_re = []
        self.root_im = []
        for l in (1,2):
            pts=[2*arb.pi()*l*k/J for k in range(J)]
            series=[]
            for fun in (arb.cos,arb.sin):
                vals=[fun(t) for t in pts]
                integers=np.array([round(float(t.mid())*m) for t in vals],dtype=np.int64)
                assert all(abs(t*m-int(k))<2 for t,k in zip(vals,integers,strict=True))
                series.append(integers)
            self.root_re.append(series[0])
            self.root_im.append(series[1])

    def add(self,l,i,j,v):
        if i>j:i,j=j,i
        self.residual[l][j*(j+1)//2+i] += v

    def trace_outer(self,l,v,w):
        for j,q in enumerate(v):
            if q==0:continue
            for i,p in enumerate(v[:j+1]):
                if p==0:continue
                for c in range(2):
                    self.add(l,2*i+c,2*j+c,w*p*q*(1 if i==j else 2))

    def pair(self,a,b,k,i,j,coefficient):
        """Add a signed multiple of one affine labelled pair probability."""
        for l in range(8):
            scale=coefficient*self.phase[l][k]
            for i0,j0 in product(range(2),repeat=2):
                self.add(l,2*a+i0,2*b+j0,scale*self.L[i][i0]*self.L[j][j0])
        return coefficient*self.P[a][i]*self.P[b][j]

    def collision(self,a,b,k,w):
        for l in range(8):
            for c in range(2):
                self.add(l,2*a+c,2*b+c,w*self.phase[l][k])
        return w*sum(u*v for u,v in zip(self.P[a],self.P[b],strict=True))

    def directional(self,l,a,u,w):
        label=[sum(u[j]*self.L[j][i]for j in range(3))for i in range(2)]
        for i in range(2):
            for j in range(i+1):
                self.add(l,2*a+i,2*a+j,w*label[i]*label[j]*(1 if i==j else 2))

    def grid_bound(self,mu,weight):
        """Exact maximum over the proposed integer Fourier grid, plus error."""
        v=J*mu
        n=int(np.floor(float(v.mid())))
        assert 0<=n<J and n<v<n+1
        m=self.inv_grid_precision
        extra=round(float((v-n).mid())*m)
        assert abs(v-n-Q(Fraction(extra,m)))<Q(Fraction(2,m))
        if n not in self.grid:
            indices=np.array(list(combinations(range(1,J),n)),dtype=np.int64)
            self.grid[n]=([r[indices].sum(axis=1) for r in self.root_re],
                          [r[indices].sum(axis=1) for r in self.root_im])
        real,imag=self.grid[n]
        total=sum(c*((a+extra)**2+b*b) for c,a,b in zip(weight,real,imag,strict=True))
        # At most 15 selected points plus the fractional point. The error
        # of each real/imag coordinate divided by J is at most 2/m.
        # Squared-modulus error is below 12/m as both amplitudes are <=1+4/m.
        return Q(Fraction(int(total.max()),(m*J)**2))+Q(Fraction(12*sum(weight),m))

    def scalar(self):
        names=list(scalar_descriptors())
        assert len(names)==9188
        leg=[self.mass[i]*c for i,c in enumerate((1,-4,6,-4,1))]+[arb(0)]*16
        for nr, raw in self.packet['scalar']:
            assert type(raw) is int and raw>0 and 0<=nr<len(names)
            d=Q(Fraction(raw,2**40))
            desc=names[nr]
            kind=desc[0]
            args=desc[1:]
            if kind=='pair':
                a,b,k,i,j=args
                self.bound += self.pair(a,b,k,i,j,d)
            elif kind in ('circle','alias'):
                a,i,l=args
                mass=self.P[a][i]
                ei=[int(j==i)for j in range(3)]
                cap=self.cap[a][i]
                if kind=='alias':
                    r=Q(Fraction(l+1,J-l-1))
                    cap=(1-r*r)*cap+r*r*mass*(1-mass)/2
                self.directional(l,a,ei,-d if kind=='circle' else -d/self.sinc2[l])
                self.bound += d*cap
            elif kind=='grid':
                a,u,weight=args
                u=[Q(Fraction(x,2))for x in u]
                mu=sum(v*w for v,w in zip(u,self.P[a],strict=True))
                self.bound += d*self.grid_bound(mu,weight)
                for l,c in enumerate(weight):
                    self.directional(l,a,u,-d*c)
            elif kind=='legendre':
                l=args[0]
                self.trace_outer(l,leg,-d)
                self.bound += d*arb(self.radial['legendre_cap'])
            else:
                j=args[0]
                coeff=[arb(0)]*R+self.head[j][R:]
                if kind=='res_sine':
                    self.trace_outer(args[1],coeff,-d)
                    self.bound += d*arb(self.radial['residual_sine_caps'][j])
                else:
                    assert kind=='res_mass'
                    self.bound += d*arb(self.radial['residual_variance_caps'][j])
                    for l,b in enumerate(self.debias):
                        self.trace_outer(l,coeff,-d*b)
        print('after scalar upper constant',self.bound,flush=True)

    def labelled(self):
        for key,z in self.packet['label']:
            a,b,c,t,k,h,i,j,m=key
            assert 0<=t<4 and z>0
            d=Q(Fraction(z,2**40))
            coefficient=((1,1,-1),(1,-1,1),(-1,1,1),(-1,-1,-1))[t]
            mass=(self.P[a][i],self.P[b][j],self.P[c][m])
            cap=mass[t] if t<3 else 1-sum(mass)
            self.bound+=d*cap
            for s,edge in zip(coefficient,((a,b,k,i,j),(a,c,h,i,m),(b,c,(h-k)%J,j,m)),strict=True):
                self.bound+=self.pair(*edge,-d*s)
        print('through mixed triangles',self.bound,flush=True)

    def structural(self):
        for (name,nodes),z in self.packet['structural']:
            d=Q(Fraction(z,2**40))
            assert d>0
            if name=='tri':
                assert len(nodes)==3
                edges=list(combinations(range(3),2))
                weights=(1,1,-1)
                cap=1
            else:
                assert len(nodes)==4
                edges=list(combinations(range(4),2))
                if name=='star':
                    weights=(1,1,1,-1,-1,-1)
                    cap=1
                else:
                    assert name=='quartet'
                    weights=(-1,)*6
                    cap=-1
            self.bound+=d*cap
            for (i,j),w in zip(edges,weights,strict=True):
                a,k=nodes[i]
                b,l=nodes[j]
                assert 0<=a<R and 0<=b<R and 0<=k<J and 0<=l<J
                self.bound+=self.collision(a,b,(l-k)%J,-d*w)
        print('through same-label inequalities',self.bound,flush=True)

    def cone(self):
        desc=[('positive',tuple(range(DIM)),None)]*8
        for a,p in enumerate(self.P):
            gamma=[[sum((int(i==j)*p[i]-p[i]*p[j])*self.L[i][u]*self.L[j][v]
                        for i,j in product(range(3),repeat=2))for v in range(2)]for u in range(2)]
            desc.append(('unscaled',(2*a,2*a+1),gamma))
        desc.append(('scaled',tuple(range(DIM)),self.radial['covariance_scaled']))
        for panel in [range(5),range(5,10),range(10,13),[13]]:
            inds=tuple(2*a+j for a in panel for j in (0,1))
            p=sum(self.mass[a]for a in panel)
            desc.append(('unscaled',inds,[[p*self.S[i][j] for j in inds]for i in inds]))
        for bl, (kind,inds,C),factor in zip(self.packet['blocks'],desc,self.packet['cone'],strict=True):
            assert bl==len(inds)==len(factor)
            assert all(len(row)==len(factor[0]) for row in factor)
            W=arb_mat([[Q(Fraction(z,2**40))for z in row]for row in factor]) if factor[0] else None
            if kind == 'positive':
                if W is not None:
                    self.positive_block(W*W.transpose(), bl)
                self.positive_idx += 1
                continue
            if W is None:
                continue
            Z = W*W.transpose()
            for j,b in enumerate(inds):
                for i,a in enumerate(inds[:j+1]):
                    g=Z[i,j]*(1 if i==j else 2)
                    self.bound+=C[i][j]*g
                    if kind=='scaled':
                        g*=self.W[a]*self.W[b]
                    for l,w in enumerate(self.debias):
                        self.add(l,a,b,-g*w)
        print('through all directed cone debits',self.bound,flush=True)

    def positive_block(self,Z,size):
        l=self.positive_idx
        for j in range(size):
            for i in range(j+1):
                self.add(l,i,j,Z[i,j]*(1 if i==j else 2))

    def prove(self):
        self.positive_idx=0
        self.scalar()
        self.labelled()
        self.structural()
        self.cone()
        costs=[sum(abs(row[j*(j+1)//2+i])*((self.S[i][i]*self.S[j][j]).sqrt())
                   for j in range(DIM) for i in range(j+1))/b
               for b,row in zip(self.debias,self.residual,strict=True)]
        print('entrywise residual debits',[float(t.upper()) for t in costs],flush=True)
        a,b=(-Q('23/25')).acos(),(Q('23/50')).acos()
        r=Q('23/25')
        target=3*(8*(a*a-b*b)-r*(2*a/(1-r*r).sqrt()+b/(1-r*r/4).sqrt()))/(4*arb.pi()**2)
        print('entrywise upper',self.bound+sum(costs), 'target',target,flush=True)
        upper=self.bound+sum(costs)
        assert upper < Q("2.76832")
        assert target-upper > Q(".00284")
        return upper

def main():
    ctx.prec = 260
    directory = Path(__file__).resolve().parent
    packet = json.loads(lzma.decompress((directory/"three_cell_d900_labelled_dual_0920.json.xz").read_bytes()))
    profiles = json.loads((directory/"three_cell_d900_width_hulls_0920.json").read_text())
    radial = directed_radial_data(packet, profiles["anchors"]["fit208"])
    upper = Proof(packet, radial).prove()
    # Ordinary width transplantation costs at most 10^-8 mismatch.
    # All signed head weights are nonnegative and their operator norm is <=7.
    r0 = Q("23/25")
    radius = Q("1/100000")
    r = r0 + arb(0, radius.upper())
    extended = ((upper*((r0+radius)/r0)**7).sqrt() + Q("14/100000000").sqrt())**2
    a, b = (-r).acos(), (r/2).acos()
    target = 3*(8*(a*a-b*b)-r*(2*a/(1-r*r).sqrt()+b/(1-r*r/4).sqrt()))/(4*arb.pi()**2)
    assert target-extended > Q(".0012")
    print("Band right-contact margin after width transplantation", (target-extended).lower(), flush=True)


if __name__ == "__main__":
    main()
