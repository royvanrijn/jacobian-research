"""Numerical local moments of simplex indicators, scores and score slopes."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.special import ndtr, roots_legendre


SQRT3 = np.sqrt(3.)
AXES = np.array(((1., 0.), (-.5, SQRT3/2), (-.5, -SQRT3/2)))
NORMALS = np.array([[(AXES[i]-AXES[j])/SQRT3 for j in range(3) if j!=i]
                    for i in range(3)])
GAUSSIAN_FACTOR = 1/np.sqrt(2*np.pi)
TAIL_CUTOFF = 11.


@dataclass(frozen=True)
class SimplexPanelTables:
    """Reference data indexed [panel, label, feature].

    The features are the indicator, the listed OU scores, the scaled
    derivative of the last score, and the next label's last OU score.
    Sector masses are unnormalized.
    """

    mean: np.ndarray
    coefficients: np.ndarray
    residual_root: np.ndarray
    sector_masses: np.ndarray
    kernel_fit: np.ndarray | None
    kernel_root: tuple


def _pdf(x):
    return GAUSSIAN_FACTOR*np.exp(-x*x/2)


def _hermites(points):
    x,y = points.T
    return np.column_stack((x, y, (x*x-1)/np.sqrt(2), x*y, (y*y-1)/np.sqrt(2)))


def _simplex_score_values(points, rates, labels):
    uv = np.einsum("nk,ilk->nil",points,NORMALS[list(labels)])
    u0,v0 = uv[:,:,0],uv[:,:,1]
    result = []
    # The two sector-normal scores have correlation 1/2. Plackett's
    # derivative expresses the bivariate integral on the finite interval
    # from independent scores to this correlation.
    nodes, weights = _legendre(20)
    correlations = (nodes+1)/4
    denominators = 1-correlations**2
    quadrature = (weights/4)/(2*np.pi*np.sqrt(denominators))
    for a in rates:
        scale = a/np.sqrt(1-a*a)
        u,v = u0*scale,v0*scale
        density = np.exp(-(u[:,:,None]**2+v[:,:,None]**2
                          -2*(u*v)[:,:,None]*correlations)/(2*denominators))
        result.append(ndtr(u)*ndtr(v)+density@quadrature)
    du = _pdf(u)*ndtr((v-u/2)/(SQRT3/2))
    dv = _pdf(v)*ndtr((u-v/2)/(SQRT3/2))
    result.append((u*du+v*dv)/(1-rates[-1]**2))
    return np.stack(result,axis=-1)


@lru_cache(maxsize=4)
def _legendre(order):
    return roots_legendre(order)


def _quadrature(rectangle, order, label=None):
    """Gaussian-weighted tensor rule, split at each active wedge boundary."""
    (xl,xh),(yl,yh) = np.clip(rectangle,-TAIL_CUTOFF,TAIL_CUTOFF)
    nodes, weights = _legendre(order)
    knots = [xl,xh]
    if label is not None:
        knots.extend(x for x in (0.,yl/SQRT3,-yl/SQRT3,yh/SQRT3,-yh/SQRT3)
                     if xl<x<xh)
    knots = sorted(set(knots))
    points,normal_weights = [],[]
    for left,right in zip(knots[:-1],knots[1:]):
        x = (left+right)/2+(right-left)*nodes/2
        wx = (right-left)*weights*_pdf(x)/2
        low, high = np.full(order,yl),np.full(order,yh)
        if label == 0:
            low,high = np.maximum(low,-SQRT3*x),np.minimum(high,SQRT3*x)
        elif label == 1:
            low = np.maximum(low,np.maximum(0.,SQRT3*x))
        elif label == 2:
            high = np.minimum(high,np.minimum(0.,-SQRT3*x))
        keep = high>low
        x,wx,low,high = x[keep],wx[keep],low[keep],high[keep]
        y = (low+high)[:,None]/2+(high-low)[:,None]*nodes/2
        wy = (high-low)[:,None]*weights*_pdf(y)/2
        points.append(np.column_stack((np.repeat(x,order),y.ravel())))
        normal_weights.append((wx[:,None]*wy).ravel())
    return np.concatenate(points),np.concatenate(normal_weights)


def _kernel_errors(points, centered_head, grid, regression, source):
    r = grid.rho
    sigma = np.sqrt(1-r*r)
    cdf = ndtr((grid.edges[None,:,None]-r*points[:,None,:])/sigma)
    probabilities = np.diff(cdf,axis=1)
    kernel = (probabilities[:,:,0,None]*probabilities[:,None,:,1]).reshape(len(points),len(grid.mass))
    mu = grid.kernel_mean[:-1,source]
    a = regression.coefficients[:-1,source]
    scale = np.maximum(1e-14,regression.residual_sd[:-1,source])
    return (kernel[:,:-1]-mu-centered_head@a.T)/scale


def simplex_panel_tables(grid, rates, *, order=32, regression=None):
    """Prepare a Gram regression for the reference features in each panel.

    The exact construction uses conditional integrals. These sample them
    numerically, clipping each source tail at eleven standard deviations.
    The optional kernel fit removes the projection on the resolved modes
    of the standardized local Mehler residuals. The cone then shares the
    centered indicator's budget between Hermites, Mehler residuals, and
    the orthogonal regression errors. A small diagonal allowance is
    added before the regression root.
    """
    rates = tuple(map(float,rates))
    n = len(grid.mass)
    size = len(rates)+3
    mean = np.empty((n,3,size))
    coefficients = np.empty((n,3,size,5))
    root = np.empty((n,3,size,size))
    sector_masses = np.empty((n,3))
    kernel_fit = np.empty((n,3,size,n-1)) if regression is not None else None
    kernel_roots = []
    for c,rectangle in enumerate(grid.rectangles):
        p = grid.mass[c]
        points,w = _quadrature(rectangle,order)
        smooth = _simplex_score_values(points,rates,range(3))
        head = _hermites(points)-grid.features[c,1:]
        covariance = grid.feature_covariance[c,1:,1:]
        if regression is not None:
            err = _kernel_errors(points,head,grid,regression,c)
            err_gram = err.T@(w[:,None]*err)/p
            values,vectors = np.linalg.eigh(err_gram)
            keep = values>1e-8
            whiten = (vectors[:,keep]/np.sqrt(values[keep])).T
            kernel_roots.append(whiten)
        for j in range(3):
            other = (j+1)%3
            values = np.column_stack((smooth[:,j],smooth[:,other,-2]))
            subpoints,subweight = _quadrature(rectangle,order,label=j)
            smooth_on_sector = _simplex_score_values(subpoints,rates,(j,other))
            subvalues = np.column_stack((smooth_on_sector[:,0],smooth_on_sector[:,1,-2]))
            sector_products = np.r_[subweight.sum(),subweight@subvalues]
            sector_masses[c,j] = sector_products[0]
            mu = np.r_[sector_products[0],w@values]/p
            cross = np.column_stack((subweight@(_hermites(subpoints)-grid.features[c,1:]),
                                     head.T@(w[:,None]*values)))/p
            second = np.empty((size,size))
            second[0,:],second[:,0] = sector_products,sector_products
            second[1:,1:] = values.T@(w[:,None]*values)
            fit = np.linalg.solve(covariance,cross)
            residual = second/p-np.outer(mu,mu)-cross.T@fit
            if regression is not None:
                suberr = _kernel_errors(subpoints,_hermites(subpoints)-grid.features[c,1:],
                                        grid,regression,c)
                cross_k = np.column_stack((subweight@suberr,err.T@(w[:,None]*values)))/p
                whiten_cross = whiten@cross_k
                kernel_fit[c,j] = whiten_cross.T@whiten
                residual -= whiten_cross.T@whiten_cross
            residual = (residual+residual.T)/2
            if np.linalg.eigvalsh(residual)[0] < -1e-9:
                raise ArithmeticError("Reference regression covariance lost positivity")
            mean[c,j],coefficients[c,j] = mu,fit.T
            root[c,j] = np.linalg.cholesky(residual+2e-10*np.eye(size))
    return SimplexPanelTables(mean,coefficients,root,sector_masses,kernel_fit,tuple(kernel_roots))
