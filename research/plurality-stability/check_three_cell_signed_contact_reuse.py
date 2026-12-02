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


@dataclass(frozen=True)
class GroupCheck:
    polynomial: HeadBound | None
    box: tuple | None

    def covers(self, box):
        if self.polynomial is not None:
            return (len(box)==9 and all(-1<=lo<=hi<=1 for lo,hi in box)
                    and self.polynomial.upper(box)<0)
        return len(box)==9 and all(l<=a<=b<=h for (l,h),(a,b) in zip(self.box,box,strict=True))


def spatial_sources(parent):
    from check_three_cell_signed_contact_coupled import path_id

    return {path_id(item["path"]):item["witness"] for item in parent["prunes"]
            if item.get("geometry")=="coupled-spatial"}


def group_check(proof, models, sources):
    """Check a shared ray once before using it on multiple frontier boxes."""
    if "source" in proof:
        if set(proof)!={"source"} or proof["source"] not in sources:
            raise ValueError("Invalid reference to a prior spatial ray")
        witness = sources[proof["source"]]
    else:
        if set(proof) not in ({"model","ray"}, {"model","ray","box"}):
            raise ValueError("Invalid new spatial group ray")
        witness = proof
    index = witness["model"]
    if type(index) is not int or not 0<=index<len(models):
        raise ValueError("Invalid spatial model index")
    settings,ray = models[index],witness["ray"]
    if "box" not in proof:
        return GroupCheck(head_bound(settings,ray),None)

    from check_three_cell_signed_contact_coupled import box_of, verify_exclusion

    bounds = box_of(proof)
    if not verify_exclusion(bounds,**settings,ray=ray)<0:
        raise ValueError("Spatial ray does not exclude its enclosing box")
    return GroupCheck(None,bounds)


def verify_overlay(parent, parent_data, record, materialize=None):
    """Verify all group rays, retained paths, and exact containment."""
    from hashlib import sha256
    from check_three_cell_signed_contact_coupled import box_of, frontier_map

    if record["parent_sha256"]!=sha256(parent_data).hexdigest():
        raise ValueError("Group overlay belongs to a different frontier")
    models = parent.get("coupled_models", [])
    sources = spatial_sources(parent)
    frontier = frontier_map(parent)
    covered, extra = set(), []
    volume = Fraction(0)
    shared = list(parent.get("coupled_groups", []))
    q_count = 0
    for group in record["groups"]:
        proof,paths = group["proof"],group["paths"]
        checked = group_check(proof,models,sources)
        if not paths:
            raise ValueError("An exclusion group has no frontier paths")
        for key in paths:
            if key not in frontier or key in covered:
                raise ValueError("Unknown or repeated frontier path in group")
            entry = frontier[key]
            if not checked.covers(box_of(entry)):
                raise ValueError(f"Spatial group does not exclude {key}")
            covered.add(key)
            volume += Fraction(1,2**len(entry["path"]))
            q_count += checked.polynomial is not None
            if materialize:
                extra.append({"path":entry["path"],"reason":"coupled-group",
                              "geometry":"coupled-group","witness":{"group":len(shared)}})
        shared.append(proof)
    if materialize:
        full = dict(parent,prunes=[*parent["prunes"],*extra],coupled_groups=shared,
                    frontier=[entry for key,entry in frontier.items() if key not in covered])
        full["status"] = "incomplete" if full["frontier"] else "excluded"
        full["counts"] = dict(parent["counts"])
        full["counts"]["coupled-group"] = full["counts"].get("coupled-group",0)+len(covered)
        materialize.write_text(json.dumps(full,separators=(",",":"))+"\n")
    return {"excluded":len(covered),"frontier":len(frontier)-len(covered),
            "excluded_ambient_fraction":str(volume),"quadratic":q_count,
            "containment":len(covered)-q_count,"groups":len(record["groups"])}



def quadratic_targets(bound, boxes, numeric_boxes):
    proposals = np.flatnonzero(numerical_upper(bound,numeric_boxes)<0)
    return {int(i) for i in proposals if bound.upper(boxes[i])<0}


def reuse_task(source):
    sources,models,boxes,numeric_boxes = SEARCH_DATA
    witness = sources[source]
    coefficient = head_bound(models[witness["model"]],witness["ray"])
    return source,quadratic_targets(coefficient,boxes,numeric_boxes)


def greedy_cover(candidates, keys, covered):
    """Choose shared rays by uncovered count, breaking ties in input order."""
    result = []
    remaining = set(range(len(candidates)))
    while remaining:
        index = max(sorted(remaining),key=lambda j:len(candidates[j][1]-covered))
        remaining.remove(index)
        proof,targets = candidates[index]
        new = targets-covered
        if not new:
            break
        result.append({"proof":proof,"paths":[keys[j] for j in sorted(new)]})
        covered.update(new)
    return result


def generate(parent, data, proposals, workers):
    from concurrent.futures import ProcessPoolExecutor
    from hashlib import sha256
    from check_three_cell_signed_contact_coupled import box_of, frontier_map

    frontier = frontier_map(parent)
    keys,boxes = tuple(frontier),tuple(map(box_of,frontier.values()))
    numeric_boxes = np.array(boxes,dtype=float)
    sources,models = spatial_sources(parent),parent["coupled_models"]
    global SEARCH_DATA
    SEARCH_DATA = sources,models,boxes,numeric_boxes
    if workers==1:
        reused = list(map(reuse_task,sources))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            reused = list(pool.map(reuse_task,sources,chunksize=12))
    candidates = [({"source":source},targets) for source,targets in reused if targets]
    covered = set()
    groups = greedy_cover(candidates,keys,covered)
    reused_count = len(covered)
    fresh = []
    for path in proposals:
        document = json.loads(path.read_text())
        settings = {key:document[key] for key in ("bins","local","whitening")}
        index = next(j for j,settings_j in enumerate(models) if settings==settings_j)
        for group in document["successes"]:
            ray = group["ray"]
            enclosing = {"model":index,"ray":ray,"box":group["box"]}
            checked = group_check(enclosing,models,sources)
            targets = {i for i,box in enumerate(boxes) if i not in covered and checked.covers(box)}
            if targets:
                fresh.append((enclosing,targets))
            polynomial = {"model":index,"ray":ray}
            bound = head_bound(settings,ray)
            other = quadratic_targets(bound,boxes,numeric_boxes)-covered
            if other-targets:
                fresh.append((polynomial,other))
    groups.extend(greedy_cover(fresh,keys,covered))
    return {"parent_sha256":sha256(data).hexdigest(),
            "old_ray_exclusions":reused_count,"groups":groups}


def main():
    import argparse
    import lzma
    from pathlib import Path
    from check_three_cell_signed_contact_global import replay

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume",required=True,type=Path)
    parser.add_argument("--verify",type=Path)
    parser.add_argument("--generate",type=Path)
    parser.add_argument("--hulls",action="append",default=[],type=Path,
                        help="include already proposed enclosing rays")
    parser.add_argument("--materialize",type=Path)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    if (args.generate is None)==(args.verify is None) or args.workers<1:
        parser.error("Choose either --generate or --verify, with a positive worker count")
    data = args.resume.read_bytes()
    parent = json.loads(data)
    if parent["correlation"]!="3/4" or parent["settings"].get("regret_coordinates"):
        raise ValueError("Expected the expanded three-quarter linear-coordinate frontier")
    if args.generate:
        record = generate(parent,data,args.hulls,args.workers)
        encoded = (json.dumps(record,separators=(",",":"))+"\n").encode()
        args.generate.write_bytes(lzma.compress(encoded,preset=6) if args.generate.suffix==".xz" else encoded)
    else:
        with ctx.workprec(96):
            replay(parent)
        encoded = args.verify.read_bytes()
        record = json.loads(lzma.decompress(encoded) if args.verify.suffix==".xz" else encoded)
    print(json.dumps(verify_overlay(parent,data,record,args.materialize),sort_keys=True))


if __name__=="__main__":
    main()
