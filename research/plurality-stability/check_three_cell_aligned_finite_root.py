"""Directed local certification of one finite priced width response."""

import json
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.linalg import qr
from flint import arb, arb_mat, ctx
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_radial_angular_prices import positive_pivots

def ar(q):
    q=Fraction(q)
    return arb(q.numerator)/q.denominator

ctx.prec=180
record=json.loads(Path(__file__).with_name(
    'three_cell_aligned_finite_root.json'
).read_text())
n=record['panels']
r=ar(record['rate'])
d=1-r*r
rho2=r*r/d
pi=arb.pi()
target=list(map(ar,record['constraint_target']))
t=[-ar(Fraction(2*j+1,2*n)).log() for j in range(n)]
a=[[2*r*(s*u).sqrt()/d for u in t] for s in t]
base=[[-rho2*(s+u) for u in t] for s in t]
last=100
coefficients=[]
for i in range(n):
    rows=[]
    for j in range(n):
        if j<i:
            row=coefficients[j][i]
        else:
            c=base[i][j].exp()/d
            row=[c*a[i][j].bessel_i(m) for m in range(last+1)]
        rows.append(row)
    coefficients.append(rows)
# The Bessel generating function bounds the tail of the derivative series.
growth=ar(Fraction(1,2*n)).log()*(-2)*(r*arb(1).cosh()-r*r)/d
tail=2*(growth-last-1).exp()/(d*pi*(last+1)*(1-arb(-1).exp()))
assert tail < ar('1e-30')
price_cols=[[arb(1)/n for j in range(n)]]
for probe in directions():
    values=[]
    for s in t:
        L0,L1=arb(1),1-s
        total=ar(probe[0])*L1
        for j,c in enumerate(probe[1:],2):
            L0,L1=L1,((2*j-1-s)*L1-(j-1)*L0)/j
            total+=ar(c)*L1
        values.append(total/n)
    price_cols.append(values)
A=arb_mat([[price_cols[h//2][cell] if label==2*(h%2) else arb(0)
            for cell in range(n) for label in range(3)] for h in range(6)])
refidx=record['active_coordinates']
p=len(refidx)
e_rows=[[0 for k in range(p)] for _ in range(3*n)]
fixed=list(record['fixed_widths'])
for k,(j,i,other) in enumerate(refidx):
    e_rows[3*j+i][k]=1
    e_rows[3*j+other][k]=-1
E=arb_mat(e_rows)
AE=A*E
center=arb_mat([[ar(s)] for s in record['center']])
radius=ar(record['radius'])
rad=arb(0,radius.upper())
truth=arb_mat([[ar(v)] for v in fixed])

def widths(z):
    pv=truth+E*arb_mat([[z[i,0]] for i in range(p)])
    return [[pv[3*j+i,0] for i in range(3)] for j in range(n)]

def gradient(q):
    sn=[[[ (pi*m*q[j][i]).sin()/(pi*m) for i in range(3)] for j in range(n)]
        for m in range(1,last+1)]
    values=[]
    for j in range(n):
        for i in range(3):
            mass=sum(coefficients[j][b][0]*q[b][i] for b in range(n))
            head=sum(2*(pi*m*q[j][i]).cos()*
                     sum(coefficients[j][b][m]*sn[m-1][b][i] for b in range(n))
                     for m in range(1,last+1))
            values.append([2*(mass+head+arb(0,(n*tail).upper()))/n**2])
    return arb_mat(values)

def kkt_jacobian(q):
    H=arb_mat(3*n,3*n)
    for i in range(3):
        for j in range(n):
            diag=arb(0)
            for b in range(n):
                c=base[j][b]
                M1=(c+a[j][b]*(pi*(q[j][i]+q[b][i])).cos()).exp()/d
                M2=(c+a[j][b]*(pi*(q[j][i]-q[b][i])).cos()).exp()/d
                H[3*j+i,3*b+i]=(M1+M2)/n**2
                diag+=M1-M2
            H[3*j+i,3*j+i]+=diag/n**2
    physical=E.transpose()*H*E
    J=arb_mat([[physical[i,j] if i<p and j<p else
                AE[i-p,j] if i>=p and j<p else
                AE[j-p,i] if i<p and j>=p else arb(0)
                for j in range(p+6)] for i in range(p+6)])
    return J,physical

def maximum_norm(matrix):
    return max(sum(abs(matrix[i,j]).upper() for j in range(matrix.ncols())).upper()
               for i in range(matrix.nrows()))

def vector_norm(matrix):
    return max(abs(matrix[i,0]).upper() for i in range(matrix.nrows()))

def price_part(z):
    return arb_mat([[z[p+j,0]] for j in range(6)])

q=widths(center)
v=E.transpose()*gradient(q)+AE.transpose()*price_part(center)
head=A*arb_mat([[x] for row in q for x in row])-arb_mat([[x] for x in target])
error=arb_mat([[v[j,0]] for j in range(p)]+[[head[j,0]] for j in range(6)])
inv=kkt_jacobian(q)[0].inv()
R=arb_mat([[inv[i,j].mid() for j in range(p+6)] for i in range(p+6)])
box=arb_mat([[center[i,0]+rad] for i in range(p+6)])
qi=widths(box)
J,H=kkt_jacobian(qi)
I=arb_mat([[int(i==j) for j in range(p+6)] for i in range(p+6)])
contraction=maximum_norm(I-R*J)
offset=vector_norm(R*error)
print('contraction',contraction.str(10),'offset',offset.str(10),flush=True)
assert contraction < ar('0.01') and offset+radius*contraction < radius

value=gradient(qi)+A.transpose()*price_part(box)
for j in range(n):
    active=[i for i in range(3) if fixed[3*j+i] or any(row[0]==j and row[1]==i for row in refidx)]
    assert all(qi[j][i]>0 for i in active)
    inactive=[i for i in range(3) if i not in active]
    assert all(value[3*j+i,0] < value[3*j+active[-1],0] for i in inactive)

# Check the Hessian on the exact affine tangent space of this face.
Af=np.array([[float(AE[i,j].mid()) for j in range(p)] for i in range(6)])
_,_,piv=qr(Af,pivoting=True)
used=list(map(int,piv[:6]))
free=list(map(int,piv[6:]))
inverse=arb_mat([[AE[i,j] for j in used] for i in range(6)]).inv()
comp=-(inverse*arb_mat([[AE[i,j] for j in free] for i in range(6)]))
Z=arb_mat([[comp[used.index(i),f] if i in used else int(i==j)
            for f,j in enumerate(free)] for i in range(p)])
min_piv=positive_pivots(-(Z.transpose()*H*Z))
print('negative Hessian pivot',min_piv.lower().str(10),'rational radius',record['radius'],flush=True)

# Enclose the objective of the certified root, with the same positive Fourier head.
energy = arb(0)
for m in range(last+1):
    values = [[(pi*m*u).sin()/(pi*m) if m else u for u in row] for row in qi]
    energy += (2 if m else 1)*sum(
        coefficients[j][k][m]*sum(x*y for x,y in zip(values[j],values[k],strict=True))
        for j in range(n) for k in range(n)
    )/n**2
# The energy tail is smaller than the absolute endpoint-derivative tail cap
# used above, since each nonzero Fourier coefficient is at most 1/(pi*m).
energy += arb(0,tail.upper())
simplex=arb(1)/3+3*((-r).acos()**2-(r/2).acos()**2)/(4*pi*pi)
assert energy-simplex < ar('-.0119')
print('finite model gain', (energy-simplex).str(10))
