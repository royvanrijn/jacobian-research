"""Small floating-point comparisons of local label and multiscale Gram constraints."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse
import three_cell_signed_contact_coupled as base
from three_cell_signed_contact_directed_kernel import (
    directed_rectangular_grid, directed_joint_covariances,
)

class PilotProblem(base.Problem):
    def __init__(self):
        super().__init__()
        self.psds = []

    def psd(self, matrix):
        n = len(matrix)
        packed = [matrix[i,j]*(np.sqrt(2) if i!=j else 1)
                  for j in range(n) for i in range(j+1)]
        self.psds.append((n,packed))


    def run(self, objective, settings):
        if not self.psds:
            return super().run(objective,settings)
        n = len(objective)
        psd_rows = np.vstack([r for _,cone in self.psds for r in cone])
        matrix = sparse.csc_matrix(-psd_rows[:,:n])
        rhs = psd_rows[:,-1]
        cones = [clarabel.PSDTriangleConeT(k) for k,_ in self.psds]
        prior = self.extension
        if prior is not None:
            extra, extra_rhs, extra_cones = prior
            if extra.shape[1]>n:
                matrix = sparse.hstack((matrix,sparse.csc_matrix((len(rhs),extra.shape[1]-n))))
            matrix = sparse.vstack((extra,matrix),format="csc")
            rhs = np.r_[extra_rhs,rhs]
            cones = [*extra_cones,*cones]
        try:
            self.extension = matrix,rhs,cones
            return super().run(objective,settings)
        finally:
            self.extension = prior

class PilotModel(base.CoupledModel):
    problem_type = PilotProblem

    def __init__(self, label, other, shared, signed=False):
        self.label, self.other, self.shared = label, other, shared
        super().__init__(4,12,"local",signed_transfer=signed,signed_kernel_fit=signed)
        if label:
            exact_grid = directed_rectangular_grid(4,Fraction(3,4),precision=112)
            gram = directed_joint_covariances(exact_grid,precision=112)
            gram = np.vectorize(lambda a:float(a.mid()),otypes=[float])(gram)
            maps = []
            for c,G in enumerate(gram):
                n = self.n-1
                coeff = self.regression.coefficients[:-1,c]
                sd = np.maximum(1e-14,self.regression.residual_sd[:-1,c])
                residual = np.c_[-coeff,np.eye(n)]/sd[:,None]
                error_gram = residual@G@residual.T
                _,vectors = np.linalg.eigh((error_gram+error_gram.T)/2)
                modes = vectors[:,-3:].T
                basis = np.r_[np.eye(5+n)[:5],modes@residual]
                maps.append((modes,base.inverse_root(basis@G@basis.T)))
            self.local_maps = maps
        if other:
            self.second_grid = base.rectangular_grid(4,.9)
            self.second_reg = base.local_kernel_regression(self.second_grid)
            J = self.grid.features*self.prob[:,None]
            def projected(rate):
                if rate==1:
                    return np.diag(self.prob)-J@J.T
                grid = base.rectangular_grid(4,rate)
                return grid.kernel_mean*self.prob[None,:]-(J*rate**np.r_[0,base.HDEG])@J.T
            rates = (1.,.75,.9) if shared else (1.,.9)
            self.second_root = base.inverse_root(np.block([
                [projected(a*b) for b in rates] for a in rates
            ]))

    def setup_variables(self):
        super().setup_variables()
        n = self.n
        specs = []
        if self.label and not self.signed_kernel_fit:
            specs.append(("kernel_vars",(n,n,2)))
        if self.other:
            specs.append(("second_scores",(n,3)))
        extra = sum(int(np.prod(shape)) for _,shape in specs)
        if not extra:
            return
        old = self.one.size-1
        for name in ("one","m","d","dev","z","charge","pair_charge","w","beta","x",
                     "spectrum","tau","head","regression_dev","kernel_vars",
                     "transfer_spectrum","transfer_eta","transfer_charge","transfer_pair_charge"):
            if not hasattr(self,name):
                continue
            arr = getattr(self,name)
            zeros = np.zeros((*arr.shape[:-1],extra))
            setattr(self,name,np.concatenate((arr[...,:old],zeros,arr[...,-1:]),axis=-1))
        self.objective = self.tau[:-1].copy()
        unit=np.zeros((extra,self.one.size))
        unit[:,old:old+extra]=np.eye(extra)
        start=0
        for name,shape in specs:
            size=int(np.prod(shape))
            setattr(self,name,unit[start:start+size].reshape((*shape,self.one.size)))
            start+=size

    def local_mehler_rows(self):
        previous=self.signed_kernel_fit
        try:
            self.signed_kernel_fit=self.label or previous
            return super().local_mehler_rows()
        finally:
            self.signed_kernel_fit=previous

    def kernel_rows(self, problem, aggregate, residual_mass, overlap):
        super().kernel_rows(problem,aggregate,residual_mass,overlap)
        if self.label:
            kernels = np.concatenate((self.kernel_vars,-self.kernel_vars.sum(axis=2,keepdims=True)),axis=2)
            for c,(modes,whiten) in enumerate(self.local_maps):
                moments = np.concatenate((self.d[c].transpose(1,0,2),
                                           base.affine_sum(modes,kernels[:-1,c])),axis=0)
                columns = np.concatenate((self.m[c][None,:],base.affine_sum(whiten,moments)))
                centered = np.einsum("icd,ca->iad",columns,base.LABEL_PLANE)
                lower = np.einsum("ia,id,ib->abd",base.LABEL_PLANE,self.m[c],base.LABEL_PLANE)
                n = len(columns)
                block = np.zeros((n+2,n+2,self.one.size))
                block[:n,:n] = np.eye(n)[...,None]*self.prob[c]*self.one
                block[:n,n:] = centered
                block[n:,:n] = centered.transpose(1,0,2)
                block[n:,n:] = lower
                problem.psd(block)
        if self.other:
            p = self.prob[:,None,None]
            projected = np.einsum("ck,jkd->cjd",self.h,self.head)+p*self.one/3
            low = self.m-projected
            other = self.second_scores
            problem.eq(*other.sum(axis=0),*other.sum(axis=1))
            full = other+np.einsum("ck,jkd->cjd",self.h*.9**base.HDEG,self.head)+p*self.one/3
            grid,reg = self.second_grid,self.second_reg
            below,above = base.affine_sum(grid.kernel_lo,self.m),base.affine_sum(grid.kernel_hi,self.m)
            estimate = base.affine_sum(grid.kernel_mean,self.m)+np.einsum("cdk,djka->cja",reg.coefficients,self.d)
            width = base.affine_sum(reg.residual_sd,self.regression_dev)
            for B in (full-below,above-full,width+full-estimate,width-full+estimate):
                problem.positive(*B.reshape(-1,self.one.size))
            vectors = (low,aggregate,other) if self.shared else (low,other)
            problem.energy(base.affine_sum(self.second_root,np.concatenate(vectors)),residual_mass,self.one)

def key(path):
    return "".join(str(i)+str(j) for i,j in path)

def trial(task):
    i,box,caps=task
    return i,{label:model.test(box,caps) for label,model in MODELS.items()}


def sampled_rows(rows, prior, signed, count):
    flags = {key(entry["path"]):entry["coupled"][0] for entry in prior["boxes"]}
    selection = []
    first = "unresolved" if signed else "base"
    for status in (first,"survives"):
        group = [i for i,row in enumerate(rows) if flags[key(row["path"])]==status]
        if len(group)<count:
            raise ValueError(f"Only {len(group)} pilot boxes have status {status}")
        selection.extend(group[j] for j in np.linspace(0,len(group)-1,count,dtype=int))
    return selection


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume",type=Path,required=True)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--prior-signed-screen",type=Path)
    inputs.add_argument("--selection",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--samples-per-status",type=int,default=8)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--signed",action="store_true")
    args = parser.parse_args()
    if args.samples_per_status<1 or args.workers<1:
        parser.error("Use positive worker and sample counts")
    receipt,digest,caps,boxes = base.read_inputs(args.resume)
    rows = receipt["frontier"]
    if args.selection is not None:
        choice = "signed" if args.signed else "absolute"
        stored = json.loads(args.selection.read_text())["runs"][choice]
        if stored["frontier_sha256"] != digest or stored["signed"]!=args.signed:
            raise ValueError("The retained selection belongs to a different frontier or mode")
        index = {key(e["path"]):j for j,e in enumerate(rows)}
        selected = [index[key(e["path"])] for e in stored["results"]]
        prior_digest = stored["prior_sha256"]
    else:
        history_bytes = args.prior_signed_screen.read_bytes()
        selected = sampled_rows(rows,json.loads(history_bytes),args.signed,args.samples_per_status)
        prior_digest = sha256(history_bytes).hexdigest()
    global MODELS
    configs = (("base",False,False,False),("joint_label",True,False,False),
               ("two_independent",False,True,False),("two_shared",False,True,True),
               ("shared_and_label",True,True,True))
    MODELS = {name:PilotModel(label,other,shared,args.signed)
              for name,label,other,shared in configs}
    reference = np.array([[float(a.mid()) for a in row] for row in base.simplex_moments()])
    center = np.linalg.lstsq(MODELS["base"].head_map.reshape((15,9)),
                             reference.ravel(),rcond=None)[0]
    simplex_box = np.c_[center-1e-6,center+1e-6]
    tasks = [(-1,simplex_box,caps),*((i,boxes[i],caps) for i in selected)]
    if args.workers==1:
        out = list(map(trial,tasks))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            out = list(pool.map(trial,tasks,chunksize=1))
    output = {"scope":"floating-point screening", "frontier_sha256":digest,
              "prior_sha256":prior_digest,
              "clarabel":clarabel.__version__, "signed":args.signed,
              "samples_per_status":len(selected)//2,"simplex":out[0][1],
              "results":[{"path":rows[i]["path"],"models":r} for i,r in out[1:]]}
    args.output.write_text(json.dumps(output,separators=(",",":"))+"\n")
    print("simplex",out[0][1],flush=True)
    for name in MODELS:
        print(name,dict(Counter(r[name][0] for _,r in out[1:])),flush=True)


if __name__=="__main__":
    main()
