"""Numerical CPQ test of common pair tables for four three-point orbit panels."""
import argparse
from itertools import combinations, permutations, product

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

import experiment_three_cell_cpq_polar_panels as polar
from experiment_three_cell_cpq_polar_panels import REFERENCE, RHO, tables

def run(mass, radial, angular, value_slack, branch):
    kernels = tables(radial, angular, 9.0, mass)
    k, slope, j, sq, dil, cs, sn = kernels[:7]
    n = len(REFERENCE)
    orbits = np.array([[6*i+offset+2*h for h in range(3)]
                      for i in range(2) for offset in range(2)])
    orbit_of = np.empty(n, dtype=int)
    part_of = np.empty(n, dtype=int)
    for o, points in enumerate(orbits):
        orbit_of[points] = o
        part_of[points] = np.arange(3)
    pairs = [(a, b) for a in range(4) for b in range(a, 4)]
    t = np.array(list(product(range(3), repeat=3)))
    units = np.eye(3)[t]
    points = len(t)
    size = 4*points + len(pairs)*points**2
    m = np.arange(4*points).reshape(4, points)
    joint = np.arange(4*points, size).reshape(len(pairs), points, points)
    w = np.repeat([mass/6, (1-mass)/6], 6)
    eye = np.eye(3)
    # The norm of the off-diagonal operator block is obtained from the
    # r² kernel without building a basis outside the cell projection.
    polar.RHO = RHO**2
    try:
        composed = tables(radial, angular, 9.0, mass)[0]
    finally:
        polar.RHO = RHO
    normalize = np.sqrt(np.outer(w, w))
    step = (k+k.T)/(2*normalize)
    cross_gram = (composed+composed.T)/(2*normalize)-step@step
    cross_norm = np.sqrt(max(np.linalg.eigvalsh(cross_gram)))
    print('projection cross-block norm', cross_norm, flush=True)
    moment = np.zeros((n, 3, size))
    pair = np.zeros((n, n, 3, 3, size))
    for i, a in enumerate(orbit_of):
        moment[i][:,m[a]] = units[:,part_of[i],:].T
        for b, jpanel in enumerate(orbit_of):
            u,v = units[:,part_of[i],:], units[:,part_of[b],:]
            ids = joint[pairs.index(tuple(sorted((a,jpanel))))]
            if a > jpanel:
                ids = ids.T
            pair[i,b][:,:,ids.ravel()] = np.einsum('xa,yb->abxy',u,v).reshape(3,3,-1)
    G = np.einsum('cdiiw->cdw',pair)
    def weighted(q):
        return np.einsum('ij,ijw->w', q, G)
    S = weighted(k)
    Sp = weighted(slope)
    J = weighted(j)
    P = weighted(sq)
    B = weighted(dil)
    ref = eye[REFERENCE]
    F = ref@ref.T
    eq = []
    rhs = []
    ge = []
    lower = []
    def add_eq(x, b=0):
        eq.append(x)
        rhs.append(b)
    def add_ge(x,b=0):
        ge.append(x)
        lower.append(b)
    def unit(indices):
        x = np.zeros(size)
        x[np.asarray(indices)] = 1.
        return x
    for a in range(4):
        add_eq(unit(m[a]),1)
    for a,(i,jj) in enumerate(pairs):
        for c in range(points):
            add_eq(unit(joint[a,c])-unit(m[i,c]))
            add_eq(unit(joint[a,:,c])-unit(m[jj,c]))
        if i==jj:
            for c,e in combinations(range(points),2):
                add_eq(unit(joint[a,c,e])-unit(joint[a,e,c]))
    # Exact balance after conditioning on a whole orbit tuple.
    cnt = units.sum(axis=1)
    wo = w[orbits[:,0]]
    for a in range(4):
        for c in range(points):
            for i in range(3):
                row = -unit(m[a,c])/3
                for b in range(4):
                    ids = joint[pairs.index(tuple(sorted((a,b))))]
                    ids = ids[c] if a<=b else ids[:,c]
                    row = row + wo[b]*sum(z*unit(key) for z,key in zip(cnt[:,i],ids) if z)
                add_eq(row)
    for a,b,c in combinations(range(n),3):
        add_ge(G[a,c]-G[a,b]-G[b,c],-1)
        add_ge(G[a,b]-G[a,c]-G[b,c],-1)
        add_ge(G[b,c]-G[a,b]-G[a,c],-1)
    # Choose the reported alignment from the same orbit marginals.
    align = np.unique(np.vstack([
        np.roll(np.array(perm)[REFERENCE].reshape(2,6), shift, axis=1).ravel()
        for perm in permutations(range(3)) for shift in range(6)]),axis=0)
    conditioned = []
    for t2 in align:
        score = w[:,None]*(ref-eye[t2])
        add_ge(np.einsum('ci,ciw->w',score,moment))
        orbit_score = np.einsum('aij,cij->ac',score[orbits],units)
        for a in range(4):
            for c in range(points):
                row = np.zeros(size)
                for b in range(4):
                    ids = joint[pairs.index(tuple(sorted((a,b))))]
                    row[ids[c] if a<=b else ids[:,c]] = orbit_score[b]
                conditioned.append(row)
    bisector = np.angle(np.einsum('ci,c->i',ref,np.exp(1j*np.tile(
        (np.arange(6)+.5)*np.pi/3,2))))
    angle = np.tile(np.arange(6)*np.pi/3,2)[:,None]-bisector
    qcos = np.cos(angle)
    qsin = np.sin(angle)
    weight_grid = 2*np.sinc(1/6)*np.cos(angle+np.pi/6)
    C = np.einsum('c,ci,ciw->w',w,(1-weight_grid)*(1-ref),moment)
    wc = cs[:,:,None]*qcos[:,None,:]-sn[:,:,None]*qsin[:,None,:]
    Pg = np.einsum('cdi,cdiiw->w',wc,pair)+np.einsum(
        'cdi,diw->w',sq[:,:,None]*ref[:,None,:]-wc*ref[:,None,:],moment)
    r = RHO; d = 1-r*r
    objective = -r*r*(2*r*r-1)/d*B + r/(2*(1+r)**2)*J
    off = -r*r*(2*r*r-1)/d*np.sum(dil*F)+r/(2*(1+r)**2)*np.sum(j*F) - r*r/(2*d*d)*np.sum(sq*F)
    H = objective-r*r/(2*d*d)*Pg
    Hfull = objective-r*r/(2*d*d)*P
    Hfloor = H+r*(4*r*r-3)*Sp-r*r/100*C
    Hfull += r*(4*r*r-3)*Sp
    off += r*(4*r*r-3)*np.sum(slope*F)
    reference_value = np.sum(k*F)
    if value_slack > 0:
        add_ge(S, reference_value - value_slack)
        add_ge(-S, -reference_value - value_slack)
    else:
        add_eq(S, reference_value)
    add_ge(-Sp, -np.sum(slope*F))
    perms = []
    for a,b in combinations(range(n),2):
        if w[a]==w[b]:
            p = np.arange(n); p[a],p[b] = p[b],p[a]
            perms.append(p)
    for o in orbits:
        for i in [-1,1]:
            p = np.arange(n); p[o] = np.roll(o,i)
            perms.append(p)
    A = csr_matrix(np.asarray(eq))
    b = np.array(rhs)
    transpositions = [S-weighted(k[np.ix_(p,p)]) for p in perms]
    cases = [('unconditioned + competitors', transpositions),
             ('conditioned alignment', conditioned),
             ('conditioned alignment + competitors', conditioned + transpositions)]
    if branch != 'all':
        cases = cases[:1] if branch == 'unconditioned' else cases[1:]
    delta_obj = np.einsum('c,ci,ciw->w',w,1-ref,moment)
    agreement = np.einsum('c,ccw->w', w, G)
    for name,rows in cases:
        mat = csr_matrix(-np.asarray(ge + rows))
        bound = -np.r_[lower, np.zeros(len(rows))]
        print(name, flush=True)
        for label,obj in [('calibrated minus floors',Hfloor),('exact regret',Hfull),('orbit distance',delta_obj)]:
            sol = linprog(-obj,A_ub=mat,b_ub=bound,A_eq=A,b_eq=b,bounds=(0,1),
                          method='highs-ipm',options={'dual_feasibility_tolerance':1e-8,
                                                   'primal_feasibility_tolerance':1e-8})
            if not sol.success:
                print(label,sol.message,flush=True)
                continue
            x = sol.x
            delta = 1-np.einsum('c,ci,ciw,w->',w,ref,moment,x)
            gain = max(weighted(k[np.ix_(p,p)])@x - S@x for p in perms)
            orbit_sum = [sum(x[m[a,c]] for c in range(points) if len(set(t[c]))==2)
                         for a in range(4)]
            print(label,'upper',obj@x-(0 if label=='orbit distance' else off),'delta',delta,'tau',np.sum(slope*F)-Sp@x,
                  'value deficit',reference_value-S@x,'spread',1-agreement@x,
                  'cost',C@x,'regret',r*r/(2*d*d)*((P-Pg)@x),'max tested gain',gain,
                  'orbit mixed',orbit_sum, flush=True)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mass',type=float,default=.5)
    parser.add_argument('--radial',type=int,default=35)
    parser.add_argument('--angular',type=int,default=22)
    parser.add_argument('--branch', choices=('all', 'unconditioned', 'conditioned'), default='all')
    parser.add_argument('--value-slack', type=float, default=0.0)
    o = parser.parse_args()
    run(o.mass, o.radial, o.angular, o.value_slack, o.branch)
