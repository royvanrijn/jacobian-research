"""Numerical SOCP for a stationary three-cell contact with coupled OU residuals."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from itertools import product
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse

from three_cell_signed_contact_assignment import simplex_moments
from three_cell_signed_contact_panel_kernel import local_kernel_regression, rectangular_grid
from three_cell_signed_contact_residual_search import (
    ANCHOR_RATES, PRICE_HIGH, PRICE_LOW, RHO, axis_map, read_inputs, simplex_stability, simplex_weights,
)

from three_cell_signed_contact_transfer import simplex_panel_tables


LABEL_PLANE = np.array([[1., 1/np.sqrt(3)], [-1., 1/np.sqrt(3)], [0., -2/np.sqrt(3)]])/np.sqrt(2)
PAIRS = ((0, 1), (0, 2), (1, 2))
HDEG = np.array([1, 1, 2, 2, 2])
EYE3 = np.eye(3)
TOLERANCE = 2e-7


def inverse_root(matrix):
    """Spectral inverse square root on resolved positive modes."""
    matrix = (matrix+matrix.T)/2
    eigenvalues, vectors = np.linalg.eigh(matrix)
    keep = eigenvalues > 2e-11
    return (vectors[:, keep]/np.sqrt(eigenvalues[keep])).T


def affine_sum(a, b):
    """Apply a constant matrix to the leading axis of affine rows."""
    return np.einsum("ab,b...->a...", a, b)


class Problem:
    """Collect affine cone arguments in Clarabel's b - A x convention."""

    def __init__(self):
        self.equalities, self.inequalities, self.socs = [], [], []
        self.extension = None

    def eq(self, *rows):
        self.equalities.extend(rows)

    def positive(self, *rows):
        self.inequalities.extend(rows)

    def soc(self, *rows):
        self.socs.append(rows)

    def energy(self, rows, energy, mass):
        self.soc(energy+mass, energy-mass, *(2*rows.reshape(-1, rows.shape[-1])))

    def run(self, objective, settings):
        n = len(objective)
        rows = np.vstack([*self.equalities, *self.inequalities,
                          *(row for cone in self.socs for row in cone)])
        cones = []
        if self.equalities:
            cones.append(clarabel.ZeroConeT(len(self.equalities)))
        if self.inequalities:
            cones.append(clarabel.NonnegativeConeT(len(self.inequalities)))
        cones.extend(clarabel.SecondOrderConeT(len(parts)) for parts in self.socs)
        system = sparse.csc_matrix(-rows[:, :n])
        rhs = rows[:, -1].copy()
        if self.extension is not None:
            extra, extra_rhs, extra_cones = self.extension
            system = sparse.hstack((system, sparse.csc_matrix((len(rows), extra.shape[1]-n))))
            system = sparse.vstack((system, extra), format="csc")
            rhs = np.r_[rhs, extra_rhs]
            objective = np.r_[objective, np.zeros(extra.shape[1]-n)]
            cones.extend(extra_cones)
            n = extra.shape[1]
        return clarabel.DefaultSolver(sparse.csc_matrix((n, n)), objective, system,
                                     rhs, cones, settings).solve()


class SparseAffineRows:
    """Additional Clarabel rows on the dense head and sparse kernel variables."""

    def __init__(self, base_dimension, extra_dimension, extra_columns=None):
        self.base_dimension = base_dimension
        self.dimension = base_dimension+extra_dimension
        self.extra_columns = extra_columns
        self.i, self.j, self.a, self.b = [], [], [], []

    def add(self, affine, terms=()):
        i = len(self.b)
        self.b.append(affine[-1])
        where = np.flatnonzero(affine[:self.base_dimension])
        self.i.extend([i]*len(where))
        self.j.extend(where)
        self.a.extend(-affine[where])
        for column, value in terms:
            if value:
                self.i.append(i)
                self.j.append(self.base_dimension+column if self.extra_columns is None else self.extra_columns[column])
                self.a.append(-value)

    def matrix(self):
        return sparse.csc_matrix((self.a, (self.i, self.j)),
                                 shape=(len(self.b), self.dimension))


def price_products(problem, w, mass, beta, panel_mass, one):
    """McCormick boxes for m*beta, with the exact sharing sum rules."""
    lower, upper = PRICE_LOW, PRICE_HIGH
    for j in range(3):
        value = w[j]
        b = beta[j]
        problem.positive(value-lower*mass,
                         value-upper*mass-panel_mass*(b-upper*one),
                         upper*mass-value,
                         lower*mass+panel_mass*(b-lower*one)-value)


class CoupledModel:
    problem_type = Problem

    def __init__(self, bins, degree, kernel, *, kernel_slack=False, signed_transfer=False, signed_kernel_fit=False):
        self.grid = rectangular_grid(bins, RHO)
        self.kernel = kernel if isinstance(kernel, str) else ("full" if kernel else "none")
        self.kernel_slack = kernel_slack
        self.signed_transfer = signed_transfer
        self.signed_kernel_fit = signed_kernel_fit
        if signed_kernel_fit and (not signed_transfer or self.kernel!="local"):
            raise ValueError("The signed Mehler fit requires local kernel mode and signed transfer")
        if signed_transfer and (self.kernel not in ("full","gram","local","flow") or kernel_slack):
            raise ValueError("Signed transfer requires the OU Gram linkage in winner mode")
        self.n = n = len(self.grid.mass)
        self.degree = degree
        self.prob = p = self.grid.mass
        self.phi = self.grid.features[:, 1:]
        self.h = p[:, None]*self.phi
        self.theta = self.h*RHO**HDEG
        self.whiten_panel = np.array([inverse_root(c[1:, 1:])
                                      for c in self.grid.feature_covariance])
        j = self.grid.features*p[:, None]
        degree_h = np.r_[0, HDEG]

        def residual_gram(grid, rate):
            kernel_mass = grid.kernel_mean*p[None, :]
            return kernel_mass - (j*rate**degree_h)@j.T

        k1 = np.diag(p)-j@j.T
        self.panel_root = inverse_root(k1)
        if self.kernel in ("full", "gram", "local", "flow"):
            kr = residual_gram(self.grid, RHO)
            k2 = residual_gram(rectangular_grid(bins, RHO**2), RHO**2)
            self.weighted_root = inverse_root(kr)
            self.joint_root = inverse_root(np.block([[k1, kr], [kr, k2]]))
        self.degrees = np.arange(1, degree+1)
        self.r_power = RHO**self.degrees
        self.r2_power = self.r_power**2
        self.head_map = axis_map()
        a, b = np.arccos(-RHO), np.arccos(RHO/2)
        self.scaled_slope = 3*RHO/(2*np.pi**2)*(a/np.sqrt(1-RHO**2)
                                                + b/(2*np.sqrt(1-RHO**2/4)))
        if self.kernel == "local":
            self.regression = local_kernel_regression(self.grid)
        if signed_transfer:
            self.transfer_rates = tuple(map(float, ANCHOR_RATES))+(RHO,)
            self.transfer_tables = simplex_panel_tables(self.grid,self.transfer_rates,regression=self.regression if signed_kernel_fit else None)
            self.reference_head = np.array([[float(value.mid()) for value in row]
                                            for row in simplex_moments()])
        self.setup_variables()
        self.make_settings()
        if self.kernel in ("local", "flow"):
            self.local_extension = self.local_mehler_rows()

    def setup_variables(self):
        n = self.n
        sizes = [(n,3), (n,3,5), (n,3), (n,3,3), (n,3), (3,n,3),
                 (n,3,3), (3,), (9,), (self.degree+4,), (1,)]
        if self.kernel == "local":
            sizes.append((n,3))
        if self.signed_kernel_fit:
            sizes.append((n,n,2))
        if self.signed_transfer:
            sizes.extend(((self.degree+4,),self.transfer_tables.mean.shape,(n,3),(3,n,3)))
        dim = sum(int(np.prod(shape)) for shape in sizes)
        unit = np.eye(dim+1)
        self.one = unit[-1]
        variables = []
        offset = 0
        for shape in sizes:
            count = int(np.prod(shape))
            variables.append(unit[offset:offset+count].reshape((*shape, dim+1)))
            offset += count
        (self.m, self.d, self.dev, self.z, self.charge, self.pair_charge,
         self.w, self.beta, self.x, self.spectrum, tau) = variables[:11]
        if self.kernel == "local":
            self.regression_dev = variables[11]
        if self.signed_kernel_fit:
            self.kernel_vars = variables[12]
        if self.signed_transfer:
            self.transfer_spectrum,self.transfer_eta,self.transfer_charge,self.transfer_pair_charge = variables[-4:]
        self.tau = tau[0]
        self.head = np.einsum("ijk,kd->ijd", self.head_map, self.x)
        self.objective = self.tau[:-1].copy()

    def make_settings(self):
        self.settings = clarabel.DefaultSettings()
        self.settings.verbose = False
        self.settings.max_iter = 125
        self.settings.time_limit = 10.
        self.settings.max_threads = 1
        self.settings.tol_feas = 1e-8
        self.settings.tol_gap_abs = 1e-8


    def spectrum_rows(self, problem, box, lo, hi):
        w = self.spectrum[:self.degree]
        mass_tail, energy_tail, square_tail, slope_tail = self.spectrum[-4:]
        one = self.one
        r = RHO
        degree = self.degree+1
        total_energy = self.r_power@w + energy_tail
        slope = (self.degrees*self.r_power)@w + slope_tail
        squared_score = self.r2_power@w + square_tail
        residual_mass = (2/3)*one-w[0]-w[1]
        residual_overlap = total_energy-r*w[0]-r*r*w[1]
        residual_energy = squared_score-r*r*w[0]-r**4*w[1]
        problem.positive(*self.spectrum)
        problem.eq(w.sum(axis=0)+mass_tail-(2/3)*one,
                   total_energy-(simplex_stability(r)-1/3)*one)
        problem.positive(r**degree*mass_tail-energy_tail,
                         r**degree*energy_tail-square_tail,
                         slope_tail-degree*energy_tail,
                         degree*r**degree*mass_tail-slope_tail,
                         self.scaled_slope*one-slope,
                         w[0]-(2473/10000)*one,
                         (9/(8*np.pi))*one-w[0])
        problem.energy(energy_tail[None, :], square_tail, mass_tail)
        for anchor in ANCHOR_RATES:
            a = float(anchor)
            energy = squared_score if a == r*r else a**self.degrees@w
            problem.positive((simplex_stability(a)-1/3)*one-energy)
        for i, columns in enumerate((slice(0, 2), slice(2, 5))):
            head = self.head[:, columns]
            l, h = lo[:, columns], hi[:, columns]
            chord = np.einsum("ij,ijd->d", l+h, head)-(l*h).sum()*one
            problem.positive(chord-w[i])
            problem.energy(head, w[i], one)
        problem.positive(*(self.x-box[:, :1]*one), *(box[:, 1:]*one-self.x))
        problem.positive(*(self.head-lo[..., None]*one).reshape(15, -1),
                         *(hi[..., None]*one-self.head).reshape(15, -1))
        return residual_mass, residual_overlap, residual_energy

    def signed_transfer_rows(self, problem, aggregate):
        """Link the absolute and signed spectra to the same spatial assignment."""
        one = self.one
        r = RHO
        degree = self.degree+1
        tables = self.transfer_tables
        flows = (tables.mean[...,None]*self.m[:,:,None,:]
                 +np.einsum("cifk,cikd->cifd",tables.coefficients,self.d)
                 +np.einsum("cifk,cikd->cifd",tables.residual_root,self.transfer_eta))
        if self.signed_kernel_fit:
            kernels = np.concatenate((self.kernel_vars,-self.kernel_vars.sum(axis=2,keepdims=True)),axis=2)
            flows += np.einsum("cifk,kcid->cifd",tables.kernel_fit,kernels[:-1])
        for c,i in product(range(self.n),range(3)):
            # One centered-indicator projection uses both the local Hermites
            # and the orthogonal regression residuals of the simplex scores.
            m = self.m[c,i]
            d = self.whiten_panel[c]@self.d[c,i]
            p = self.prob[c]
            fit = tables.kernel_root[c]@kernels[:-1,c,i] if self.signed_kernel_fit else []
            problem.soc(p*one,2*m-p*one,*(2*d),*(2*self.transfer_eta[c,i]),*(2*f for f in fit))
            # The first flow counts the part of this label agreeing with t.
            same = flows[c,i,0]
            reference_mass = tables.sector_masses[c,i]*one
            problem.positive(same,m-same,reference_mass-same,
                             same-m-reference_mass+p*one)

        cross = flows.sum(axis=(0,1))
        score_index = {a:k+1 for k,a in enumerate(self.transfer_rates)}
        reference = simplex_weights(self.degree)[1:]
        absolute = self.spectrum[:self.degree]
        w = self.transfer_spectrum[:self.degree]
        mass_tail,energy_tail,square_tail,slope_tail = self.transfer_spectrum[-4:]
        energy = self.r_power@w+energy_tail
        squared_score = self.r2_power@w+square_tail
        slope = (self.degrees*self.r_power)@w+slope_tail
        norm = w.sum(axis=0)+mass_tail
        absolute_r2 = self.r2_power@absolute+self.spectrum[-2]
        absolute_slope = (self.degrees*self.r_power)@absolute+self.spectrum[-1]
        problem.eq(norm-2*(one-cross[0]),
                   energy-2*(simplex_stability(r)*one-cross[score_index[r]]),
                   squared_score-absolute_r2-(simplex_stability(r*r)+1/3)*one+2*cross[score_index[r*r]],
                   slope-absolute_slope-self.scaled_slope*one+2*cross[-2])
        problem.positive(*self.transfer_spectrum,r**degree*mass_tail-energy_tail,
                         r**degree*energy_tail-square_tail,slope_tail-degree*energy_tail,
                         degree*r**degree*mass_tail-slope_tail)
        problem.energy(energy_tail[None,:],square_tail,mass_tail)
        for anchor in ANCHOR_RATES:
            a = float(anchor)
            target = squared_score if a==r*r else a**self.degrees@w
            problem.positive(2*(simplex_stability(a)*one-cross[score_index[a]])-target)

        for i,columns in enumerate((slice(0,2),slice(2,5))):
            pair = np.einsum("ik,ikd->d",self.reference_head[:,columns],self.head[:,columns])
            problem.eq(w[i]-absolute[i]-reference[i]*one+2*pair)

        reference_tail = (2/3-reference.sum(),
                          simplex_stability(r)-1/3-self.r_power@reference,
                          simplex_stability(r*r)-1/3-self.r2_power@reference,
                          self.scaled_slope-(self.degrees*self.r_power)@reference)
        # Cauchy-Schwarz for each chaos and its four nonnegative weighted
        # direct sums on the omitted tail.
        for f,e,t in zip(self.spectrum,self.transfer_spectrum,
                         (*reference,*reference_tail),strict=True):
            problem.soc(f+t*one,f+t*one-e,f-t*one)

        residual_norm = norm-w[0]-w[1]
        residual_overlap = energy-r*w[0]-r*r*w[1]
        residual_energy = squared_score-r*r*w[0]-r**4*w[1]
        head_error = self.head-self.reference_head[...,None]*one
        panel_error = (self.m-tables.sector_masses[...,None]*one
                       -np.einsum("ck,jkd->cjd",self.h,head_error))
        reference_residual = (self.prob[:,None]*(tables.mean[:,:,score_index[r]]-1/3)
                              -self.theta@self.reference_head.T)
        score_error = aggregate-reference_residual[...,None]*one
        problem.energy(affine_sum(self.panel_root,score_error),residual_energy,one)
        problem.energy(affine_sum(self.weighted_root,score_error),residual_overlap,one)
        problem.energy(affine_sum(self.joint_root,np.concatenate((panel_error,score_error))),
                       residual_norm,one)

        # The shifted perspective charges the same signed spectrum, using
        # each assigned slice's integral of the reference score.
        reference_flows = np.empty_like(self.z)
        for i in range(3):
            reference_flows[:,i,i] = flows[:,i,score_index[r]]
            reference_flows[:,i,(i+1)%3] = flows[:,i,-1]
            reference_flows[:,i,(i+2)%3] = self.m[:,i]-flows[:,i,score_index[r]]-flows[:,i,-1]
        problem.eq(*(reference_flows.sum(axis=1)
                     -self.prob[:,None,None]*tables.mean[:,:,score_index[r],None]*one).reshape(-1,len(one)))
        owned_head = self.phi[:,None,:,None]*self.m[:,:,None,:]+self.d
        reference_piece = (reference_flows-self.m[:,:,None,:]/3
                           -np.einsum("jk,k,cikd->cijd",self.reference_head,r**HDEG,owned_head))
        z = self.z-reference_piece
        cross_tail = reference_piece.sum(axis=0)
        ref_tail_overlap = simplex_stability(r)-1/3-r*reference[0]-r*r*reference[1]
        label_projection = np.eye(3)-np.ones((3,3))/3
        overlap = (self.z.sum(axis=0)-cross_tail-cross_tail.transpose(1,0,2)
                   +.5*ref_tail_overlap*label_projection[...,None]*one)
        a = np.einsum("ia,ijd,jb->abd",LABEL_PLANE,overlap,LABEL_PLANE)
        problem.soc(a[0,0]+a[1,1],a[0,0]-a[1,1],2*a[0,1])
        problem.positive(residual_energy-self.transfer_charge.sum(axis=(0,1)))
        for k,(i,j) in enumerate(PAIRS):
            signed_pair = overlap[i,i]+overlap[j,j]-overlap[i,j]-overlap[j,i]
            problem.positive(r**3*signed_pair-self.transfer_pair_charge[k].sum(axis=(0,1)))
        for c,i in product(range(self.n),range(3)):
            m = self.m[c,i]
            problem.energy(z[c,i],self.transfer_charge[c,i],m)
            for k,(j,l) in enumerate(PAIRS):
                contrast = z[c,i,j]-z[c,i,l]
                problem.energy(contrast[None,:],self.transfer_pair_charge[k,c,i],m)

    def residual_rows(self, problem, overlap_budget, energy):
        one = self.one
        z = self.z
        aggregate = z.sum(axis=1)
        overlap = z.sum(axis=0)
        problem.eq(*(z.sum(axis=2).reshape(-1, len(one))), *aggregate.sum(axis=0))
        problem.eq(*(overlap[i,j]-overlap[j,i] for i,j in PAIRS),
                   sum(overlap[i,i] for i in range(3))-overlap_budget)
        a = np.einsum("ia,ijd,jb->abd", LABEL_PLANE, overlap, LABEL_PLANE)
        problem.soc(a[0,0]+a[1,1], a[0,0]-a[1,1], 2*a[0,1])
        problem.positive(energy-self.charge.sum(axis=(0, 1)))
        problem.energy(affine_sum(self.panel_root, aggregate), energy, one)
        for k, (i,j) in enumerate(PAIRS):
            pair_overlap = overlap[i,i]+overlap[j,j]-overlap[i,j]-overlap[j,i]
            problem.positive(RHO**3*pair_overlap-self.pair_charge[k].sum(axis=(0, 1)))
            contrast_head = self.head[i]-self.head[j]
            problem.energy(contrast_head, (2/3)*one-pair_overlap/RHO**3, one)
        for c,i in product(range(self.n), range(3)):
            mass = self.m[c,i]
            problem.energy(z[c,i], self.charge[c,i], mass)
            for k, (j,l) in enumerate(PAIRS):
                contrast = z[c,i,j]-z[c,i,l]
                problem.energy(contrast[None, :], self.pair_charge[k,c,i], mass)
        return aggregate

    def kernel_rows(self, problem, aggregate, residual_mass, overlap):
        one = self.one
        projected = np.einsum("ck,jkd->cjd", self.h, self.head) + self.prob[:,None,None]*one/3
        v = self.m-projected
        head_score = np.einsum("ck,jkd->cjd", self.theta, self.head)+self.prob[:,None,None]*one/3
        full = aggregate+head_score
        slack = self.tau if self.kernel_slack else np.zeros_like(one)
        if self.kernel in ("full", "range", "local", "flow"):
            lo = affine_sum(self.grid.kernel_lo, self.m)
            hi = affine_sum(self.grid.kernel_hi, self.m)
            padding = self.prob[:,None,None]*slack
            problem.positive(*(full-lo+padding).reshape(-1, len(one)),
                             *(hi-full+padding).reshape(-1, len(one)))
        if self.kernel in ("full", "gram", "local", "flow"):
            problem.energy(affine_sum(self.joint_root, np.concatenate((v, aggregate))),
                           residual_mass+slack, one)
            problem.energy(affine_sum(self.weighted_root, aggregate), overlap+slack, one)

    def local_mehler_rows(self):
        """Sparse standardized kernel contributions with both conservation laws."""
        n = self.n
        one = self.one
        columns = np.argmax(self.kernel_vars.reshape(2*n*n,-1),axis=1) if self.signed_kernel_fit else None
        extra = 0 if self.signed_kernel_fit else 2*n*n
        equalities = SparseAffineRows(len(one)-1,extra,columns)
        inequalities = SparseAffineRows(len(one)-1,extra,columns)
        mean = self.grid.kernel_mean
        local = self.kernel == "local"
        if local:
            coeff = self.regression.coefficients
            # The positive floor only enlarges the model if numerical SD is tiny.
            sd = np.maximum(1e-14, self.regression.residual_sd)
        else:
            coeff = np.zeros((n, n, 5))
            sd = np.ones((n, n))
        low, high = self.grid.kernel_lo, self.grid.kernel_hi
        pad = self.tau if self.kernel_slack else np.zeros_like(one)
        full = (self.z.sum(axis=1)+np.einsum("ck,jkd->cjd", self.theta, self.head)
                +self.prob[:,None,None]*one/3)

        def terms(c, d, j, scale):
            k = 2*(c*n+d)
            if j < 2:
                return ((k+j, scale),)
            # The third residual is minus the other two. Thus the label
            # sum of u on each source-target pair is exactly p_D times mean.
            return ((k,-scale), (k+1,-scale))

        for c,d,j in product(range(n), range(n), range(3)):
            mass = self.m[d,j]
            if local:
                error = self.regression_dev[d,j]+self.prob[d]*pad
                inequalities.add(error, terms(c,d,j,1.))
                inequalities.add(error, terms(c,d,j,-1.))
            prediction = mean[c,d]*mass+coeff[c,d]@self.d[d,j]
            inequalities.add(prediction-low[c,d]*mass+self.prob[d]*pad, terms(c,d,j,sd[c,d]))
            inequalities.add(high[c,d]*mass-prediction+self.prob[d]*pad, terms(c,d,j,-sd[c,d]))

        for d,j in product(range(n), range(2)):
            prediction = (mean[:,d].sum()-1)*self.m[d,j]+coeff[:,d].sum(axis=0)@self.d[d,j]
            equalities.add(prediction,
                           (term for c in range(n) for term in terms(c,d,j,sd[c,d])))
        # The final target equation follows from the source totals, and the
        # third label follows from the first two and the exact label sums.
        for c,j in product(range(n-1), range(2)):
            prediction = (mean[c]@self.m[:,j]
                          +np.einsum("dk,dkf->f", coeff[c], self.d[:,j])-full[c,j])
            equalities.add(prediction,
                           (term for d in range(n) for term in terms(c,d,j,sd[c,d])))

        matrix = sparse.vstack((equalities.matrix(), inequalities.matrix()), format="csc")
        rhs = np.r_[equalities.b, inequalities.b]
        cones = [clarabel.ZeroConeT(len(equalities.b)),
                 clarabel.NonnegativeConeT(len(inequalities.b))]
        return matrix, rhs, cones

    def winner_rows(self, problem, box, lo, hi):
        one = self.one
        shape = self.grid.feature_covariance[:, 1:, 1:]
        signs = np.array(list(product((-1., 1.), repeat=5)))
        weights = RHO**HDEG
        problem.eq(self.beta.sum(axis=0))
        problem.positive(*(self.beta-PRICE_LOW*one), *(PRICE_HIGH*one-self.beta), self.tau)
        slots = self.w
        problem.eq(*slots.sum(axis=2).reshape(-1, len(one)),
                   *(slots.sum(axis=1)-self.prob[:,None,None]*self.beta).reshape(-1, len(one)),
                   *(slots.sum(axis=0)-self.beta[None,:,:]/3).reshape(-1, len(one)))
        for c,i in product(range(self.n), range(3)):
            mass, deviation = self.m[c,i], self.d[c,i]
            p = self.prob[c]
            v = self.dev[c,i]
            price_products(problem, slots[c,i], mass, self.beta, p, one)
            problem.soc(p*one, 2*v, 2*mass-p*one)
            problem.positive(v)
            for j in range(3):
                if i == j:
                    continue
                left, right = weights*(lo[i]-hi[j]), weights*(hi[i]-lo[j])
                center, radius = (left+right)/2, (right-left)/2
                corners = signs*radius
                width = np.sqrt(max(0., np.einsum("ik,kl,il->i", corners, shape[c], corners).max()))
                row = self.z[c,i,i]-self.z[c,i,j]+slots[c,i,j]-slots[c,i,i]
                row = row+center@deviation+width*v+p*self.tau
                direction = (self.phi[c]*weights)@(self.head_map[i]-self.head_map[j])
                upper = np.maximum(direction, 0)@box[:,1]+np.minimum(direction, 0)@box[:,0]
                lower = np.maximum(direction, 0)@box[:,0]+np.minimum(direction, 0)@box[:,1]
                average = (self.phi[c]*weights)@(self.head[i]-self.head[j])
                problem.positive(row+upper*mass, row+lower*mass+p*(average-lower*one))

    def test(self, box, caps):
        direction = self.head_map
        lo = np.maximum(np.maximum(direction, 0)@box[:,0]+np.minimum(direction, 0)@box[:,1], caps[:,0])
        hi = np.minimum(np.maximum(direction, 0)@box[:,1]+np.minimum(direction, 0)@box[:,0], caps[:,1])
        if np.any(lo>hi):
            return "coordinate", 0., 0
        problem = self.problem_type()
        one = self.one
        n = len(one)
        problem.eq(*(self.m.sum(axis=1)-self.prob[:,None]*one),
                   *(self.m.sum(axis=0)-one/3), *self.d.sum(axis=1).reshape(-1, n))
        moments = np.einsum("ck,cid->ikd", self.phi, self.m)+self.d.sum(axis=0)
        problem.eq(*(moments-self.head).reshape(-1, n))
        for c,i in product(range(self.n), range(3)):
            p = self.prob[c]
            m = self.m[c,i]
            d = self.whiten_panel[c]@self.d[c,i]
            if self.kernel == "local":
                deviation = self.regression_dev[c,i]
                problem.positive(deviation)
                problem.soc(p*one, 2*m-p*one, *(2*d), 2*deviation)
            else:
                problem.soc(p*one, 2*m-p*one, *(2*d))
        if self.kernel in ("local", "flow"):
            problem.extension = self.local_extension
        residual_mass, residual_overlap, residual_energy = self.spectrum_rows(problem, box, lo, hi)
        aggregate = self.residual_rows(problem, residual_overlap, residual_energy)
        if self.signed_transfer:
            self.signed_transfer_rows(problem,aggregate)
        if self.kernel != "none":
            self.kernel_rows(problem, aggregate, residual_mass, residual_overlap)
        if self.kernel_slack:
            problem.positive(self.tau)
        else:
            self.winner_rows(problem, box, lo, hi)
        result = problem.run(self.objective, self.settings)
        status = str(result.status)
        if status == "PrimalInfeasible":
            return "base", 0., result.iterations
        if status != "Solved" and not (status == "AlmostSolved" and result.r_prim < 1e-7
                                       and result.obj_val <= TOLERANCE):
            return "unresolved", 0., result.iterations
        margin = float(result.obj_val)
        label = "kernel-gap" if self.kernel_slack else "winner"
        return (label if margin>TOLERANCE else "survives"), margin, result.iterations



def solve_box(task):
    box, caps = task
    out = MODEL.test(box, caps)
    baseline = BASELINE.test(box, caps) if BASELINE is not None else None
    return out, baseline


def select_entries(entries, count, probe, digest, probe_status=None):
    if probe:
        prior = json.loads(probe.read_text())
        key = "resume_sha256" if "rankings" in prior else "input_sha256"
        if prior["summary"][key] != digest:
            raise ValueError("The LP probe belongs to another frontier")
        if "rankings" in prior:
            ranked = prior["rankings"]
            if probe_status:
                chosen = [row for row in ranked if row["numerical_result"] == probe_status]
            else:
                chosen = [row for row in ranked if row["numerical_result"] in ("base", "unresolved")]
                chosen.extend(row for row in ranked if row["numerical_result"] == "survives")
        else:
            statuses = (probe_status,) if probe_status else ("base", "winner", "kernel-gap")
            chosen = [row for row in prior["boxes"] if row["coupled"][0] in statuses]
        if probe_status and count is not None and count<len(chosen):
            chosen = [chosen[j] for j in np.linspace(0, len(chosen)-1, count, dtype=int)]
        order = {tuple(map(tuple, entry["path"])): j for j, entry in enumerate(entries)}
        return [order[tuple(map(tuple, row["path"]))] for row in chosen[:count]]
    if count is None or count>=len(entries):
        return list(range(len(entries)))
    return np.linspace(0, len(entries)-1, count, dtype=int).tolist()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume", required=True, type=Path)
    parser.add_argument("--bins", type=int, default=3, help="panels per coordinate")
    parser.add_argument("--degree", type=int, default=12)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--sample", type=int, help="number of evenly spaced boxes or ranked LP cases")
    parser.add_argument("--probe", type=Path, help="prior LP rankings or conic exclusions to retest")
    parser.add_argument("--probe-status", choices=("base", "survives", "unresolved"),
                        help="sample boxes of this prior solver status")
    parser.add_argument("--kernel", choices=("full", "range", "gram", "local", "flow", "none"), default="full")
    parser.add_argument("--compare", action="store_true", help="also solve with the baseline kernel")
    parser.add_argument("--baseline-kernel", choices=("full", "range", "gram", "local", "flow", "none"), default="none")
    parser.add_argument("--signed-kernel-fit",action="store_true",
                        help="also fit the reference scores to the local standardized Mehler flows")
    parser.add_argument("--signed-transfer",action="store_true",
                        help="include the signed transfer spectrum and its simplex-score features")
    parser.add_argument("--kernel-slack", action="store_true",
                        help="minimize the slack needed to fit the kernel rows, with winners omitted")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.bins<2 or args.degree<3 or args.workers<1 or args.sample is not None and args.sample<1:
        parser.error("use bins>=2, degree>=3 and a positive worker and sample count")
    if args.kernel_slack and (args.kernel == "none" or args.compare):
        parser.error("--kernel-slack requires linkage and a single conic model")
    if args.signed_transfer and (args.kernel in ("none","range") or args.kernel_slack):
        parser.error("--signed-transfer requires the OU Gram linkage in winner mode")
    if args.signed_kernel_fit and (not args.signed_transfer or args.kernel!="local"):
        parser.error("--signed-kernel-fit requires --signed-transfer and --kernel local")
    receipt, digest, caps, boxes = read_inputs(args.resume)
    entries = receipt["frontier"]
    if args.probe_status and not args.probe:
        parser.error("--probe-status requires --probe")
    ids = select_entries(entries, args.sample, args.probe, digest, args.probe_status)
    global MODEL, BASELINE
    MODEL = CoupledModel(args.bins,args.degree,args.kernel,kernel_slack=args.kernel_slack,
                         signed_transfer=args.signed_transfer,signed_kernel_fit=args.signed_kernel_fit)
    BASELINE = CoupledModel(args.bins, args.degree, args.baseline_kernel) if args.compare else None
    tasks = [(boxes[j], caps) for j in ids]
    if args.workers==1:
        out = list(map(solve_box, tasks))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            out = list(pool.map(solve_box, tasks, chunksize=8))
    counts = dict(Counter(coupled[0] for coupled, _ in out))
    margins = [row[1] for row, _ in out if row[0] in ("survives", "winner", "kernel-gap")]
    summary = {"scope": "floating-point screening only", "input_sha256": digest,
               "total": len(entries), "tested": len(ids), "counts": counts,
               "bins": args.bins, "degree": args.degree, "probe": args.probe is not None,
               "kernel": args.kernel, "kernel_slack": args.kernel_slack,
               "margin_range": [min(margins), max(margins)] if margins else None}
    if args.signed_transfer:
        summary["signed_transfer"] = True
    if args.signed_kernel_fit:
        summary["signed_kernel_fit"] = True
    if MODEL.kernel == "local":
        summary["explained_kernel_variance"] = MODEL.regression.explained_fraction
    if args.probe_status:
        summary["probe_status"] = args.probe_status
    if args.compare:
        summary["baseline_kernel"] = args.baseline_kernel
        summary["baseline"] = dict(Counter(base[0] for _, base in out))
        summary["linked_only"] = sum(base[0]=="survives" and row[0] in ("base", "winner")
                                     for row, base in out)
    if args.output:
        details = [{"path": entries[j]["path"], "coupled": row, "baseline": base}
                   for j,(row,base) in zip(ids, out, strict=True)]
        args.output.write_text(json.dumps({"summary": summary, "boxes": details})+"\n")
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
