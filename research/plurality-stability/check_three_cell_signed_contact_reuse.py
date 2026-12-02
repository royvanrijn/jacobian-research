"""Reuse a directed spatial cone ray as a quadratic bound on true heads."""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import json

from flint import ctx
import numpy as np

from check_three_cell_signed_contact_coupled import (
    PRECISION, UNIT, certificate_data, dual_affine, exact_endpoint, model,
)
from check_three_cell_signed_contact_global import ROOT


@dataclass(frozen=True)
class HeadBound:
    constant: Fraction
    linear: tuple[Fraction, ...]
    first: Fraction
    second: Fraction

    def upper(self, box):
        a,b,d = (self.first*Fraction(3,2)*factor for factor in (1,2,1))
        value = self.constant + sum(quadratic_max(t,s,*ends)
                                    for t,s,ends in zip((a,b,d),self.linear[:3],box[:3],strict=True))
        for i,j in ((3,6),(4,7),(5,8)):
            value += pair_max(2*self.second,self.linear[i],self.linear[j],box[i],box[j])
        return value


def quadratic_max(a,b,lo,hi):
    if a<0:
        t = min(hi,max(lo,-b/(2*a)))
        return (a*t+b)*t
    return max((a*lo+b)*lo,(a*hi+b)*hi)


def pair_max(a,b,c,xb,yb):
    value = max(
        *(quadratic_max(a,c+a*x,*yb)+(a*x+b)*x for x in xb),
        *(quadratic_max(a,b+a*y,*xb)+(a*y+c)*y for y in yb),
    )
    if a<0:
        x,y = (c-2*b)/(3*a),(b-2*c)/(3*a)
        if xb[0]<=x<=xb[1] and yb[0]<=y<=yb[1]:
            value = max(value,a*(x*x+y*y+x*y)+b*x+c*y)
    return value


@lru_cache(maxsize=6)
def static_model(bins, local, whitening_text):
    data,whitening = certificate_data(bins,local,whitening_text)
    return model(ROOT,data,whitening)


def head_bound(settings, ray):
    with ctx.workprec(PRECISION):
        bins,local = settings["bins"],settings.get("local",False)
        if type(bins) is not int or bins not in (4,6) or type(local) is not bool or local and bins!=4:
            raise ValueError("Unsupported directed panel model")
        problem = static_model(bins,local,json.dumps(settings["whitening"],separators=(",",":")))
        constant,defect = dual_affine(problem,ray,drop_box=True)
        head,weight = problem.head_indices,problem.weight_indices
        special = set(head+weight)
        linear = tuple(defect[i].mid() for i in head)
        constant += sum((defect[i]-x).abs_upper() for i,x in zip(head,linear,strict=True))
        constant += sum(x.abs_upper() for i,x in enumerate(defect) if i not in special)
        return HeadBound(exact_endpoint(constant.upper())/UNIT,
                         tuple(exact_endpoint(x)/UNIT for x in linear),
                         *(exact_endpoint(defect[i].upper())/UNIT for i in weight))


def verify_head_bound(box, settings, ray):
    if len(box)!=9 or any(not -1<=lo<=hi<=1 for lo,hi in box):
        raise ValueError("The retained moment box must lie in the unit cube")
    return head_bound(settings,ray).upper(box)


def numerical_upper(bound, boxes):
    """Floating proposal scores. Only the exact maximum enters replay."""
    linear = tuple(map(float,bound.linear))
    first,second = float(bound.first),float(bound.second)

    def max1(a,b,ends):
        low,high = ends.T
        if a<0:
            t = np.clip(-b/(2*a),low,high)
            return (a*t+b)*t
        return np.maximum((a*low+b)*low,(a*high+b)*high)

    total = np.full(len(boxes),float(bound.constant))
    for j in range(3):
        total += max1(1.5*first*(2 if j==1 else 1),linear[j],boxes[:,j,:])
    a = 2*second
    for i,j in ((3,6),(4,7),(5,8)):
        bx,by = boxes[:,i,:],boxes[:,j,:]
        b,c = linear[i],linear[j]
        vals = [max1(a,c+a*x,by)+(a*x+b)*x for x in bx.T]
        vals.extend(max1(a,b+a*y,bx)+(a*y+c)*y for y in by.T)
        if a<0:
            x,y = (c-2*b)/(3*a),(b-2*c)/(3*a)
            inside = ((bx[:,0]<=x)&(x<=bx[:,1])&(by[:,0]<=y)&(y<=by[:,1]))
            vals.append(np.where(inside,a*(x*x+y*y+x*y)+b*x+c*y,-np.inf))
        total += np.maximum.reduce(vals)
    return total
