"""Directed full-row bootstrap with stage-updated residual ellipsoid clipping."""
from contextlib import ExitStack
from fractions import Fraction
from pathlib import Path
import json
import lzma
from hashlib import sha256
from unittest.mock import patch

from flint import arb,arb_mat
import numpy as np
from scipy.optimize import minimize

import check_three_cell_ellipsoidal_clipping as ellipse
import check_three_cell_exact_first_phase_tilts as exact
import check_three_cell_flat_row_spectral as spectral


base=exact.base
phase=exact.shifted
AMP_DEN=10**7
PRICE_DEN=2**44
NORMAL_DEN=2**20
RECEIPT=Path(__file__).with_name("three_cell_ellipsoidal_phase_tilts_verification.json.xz")


def as_numpy(a):
    return np.asarray([[float(a[i,j].mid()) for j in range(a.ncols())] for i in range(a.nrows())])


def square_enclosure(value):
    """Square a finite interval, including a symmetric ball about zero."""
    if not value.is_finite():
        raise ValueError("Nonfinite operand in a radial resolvent square")
    square = value**2
    if square.is_finite():
        return square
    return (value*value).nonnegative_part()


def nonnegative_upper(bound):
    """Enclose a known nonnegative value from a finite upper bound."""
    if not bound.is_finite():
        raise ValueError("Nonfinite radial resolvent bound")
    return max(arb(0),bound.upper())


class ProbeBank:
    def __init__(self,left,right,declared_fields=None):
        data=json.loads(lzma.decompress(ellipse.RECEIPT.read_bytes()))
        records=data["records"]
        widths={Fraction(r["panel_width"]) for r in records}
        assert len(widths)==1
        self.width=widths.pop()
        count=int(min(8/self.width, min(len(r["normal"]) for r in records)))
        size=base.cubic.BAND.mode_order+1
        den=base.cc10.PRECISION
        base.ctx.prec=den
        x=base.enclose(self.width)
        integrals=[]
        old=ellipse.incomplete(arb(0),size+1)
        masses=[]
        lo=base.enclose(left)
        hi=base.enclose(right)
        rates=(1-hi*hi,1-lo*lo)
        for i in range(count):
            values=ellipse.incomplete((i+1)*x,size+1)
            integrals.append([p-q for p,q in zip(old,values,strict=True)])
            old=values
            masses.append(( ((-(i*x)**2*rates[0]).exp()-(-((i+1)*x)**2*rates[0]).exp())/rates[0]).union(
                           ((-(i*x)**2*rates[1]).exp()-(-((i+1)*x)**2*rates[1]).exp())/rates[1]))
        scalar=[]
        label=[]
        for i in range(count):
            row=[]
            triples=[]
            for rec in records:
                vector=[arb(c)/rec["dyadic"] for c in rec["normal"][i]]
                center=sum(vector)/3
                vector=[v-center for v in vector]
                triples+=vector
                row += [max(v.upper() for v in vector),sum(v*v for v in vector)]
            scalar+=row
            label+=triples
        weight_count=2*len(records)
        label_count=3*len(records)
        moments=arb_mat(size,count,[p[j] for j in range(size) for p in integrals])
        row_moments=arb_mat(size,count,[p[j+1]/4 for j in range(size) for p in integrals])
        vectors=arb_mat(count,label_count,label)
        self.overlaps=moments*vectors
        self.masses=arb_mat(1,count,masses)*vectors
        self.scalars=row_moments*arb_mat(count,weight_count,scalar)
        self.count=len(records)
        self.nfeatures=size
        self.last=[]
        self.fields=[]
        self.declared_fields=declared_fields
        self.fresh_bank=None
        self.stage=0
        self.mass_matrix=arb_mat(1,count,masses)
        self.moment_matrix=moments
        self.row_moment_matrix=row_moments

    def prepare(self,row,roots,coefficients,tt,uu,ww,image,norm,delta,excess,residual,tail):
        n=len(roots)
        assert n==self.nfeatures
        center=sum(a*b for a,b in zip(coefficients,uu,strict=True))/ww
        normalized=norm.sqrt()
        gram=base.restricted.centered_gram([r*r for r in roots],tt,uu,ww)
        compressed=gram-image*image.transpose()/norm
        thr=2-tail-arb(1)/100000
        resolvent=-compressed
        for i in range(n):
            resolvent[i,i]+=thr
        normalized_modal=arb_mat(1,n,[coef/normalized for coef in coefficients])
        row_vector=arb_mat(1,len(row),row)
        penalty_growth=excess+residual**2/delta
        middle=as_numpy(resolvent)
        def merits(overlap_matrix,masses,scalars,count):
            overlaps=normalized_modal*overlap_matrix
            for i in range(3*count):
                overlaps[0,i]-=center*masses[0,i]/normalized
            rhs=arb_mat(n,3*count,[
                root*(overlap_matrix[j,i]-uu[j]*masses[0,i]/ww)
                    -overlaps[0,i]*image[j,0]/normalized
                for j,root in enumerate(roots) for i in range(3*count)
            ])
            proposed=np.linalg.solve(middle,as_numpy(rhs))
            sol=arb_mat(n,3*count,[arb(round(PRICE_DEN*float(x)))/PRICE_DEN for x in proposed.flat])
            sol_image=resolvent*sol
            rem=rhs-sol_image
            comparisons=row_vector*arb_mat(len(row),2*count,[scalars[i,j] for i in range(len(row)) for j in range(2*count)])
            result=[]
            for k in range(count):
                support=comparisons[0,2*k]
                row_norm=comparisons[0,2*k+1]
                columns=range(3*k,3*(k+1))
                coeffs=[overlaps[0,i] for i in columns]
                qnorm=nonnegative_upper(row_norm-sum(square_enclosure(masses[0,i]) for i in columns)/ww
                                         -sum(v*v for v in coeffs))
                correction=sum(2*rhs[j,i]*sol[j,i]-sol[j,i]*sol_image[j,i]+square_enclosure(rem[j,i])/delta
                               for j in range(n) for i in columns)
                dual=nonnegative_upper((qnorm+correction)/thr)
                penalty=(residual*qnorm.sqrt()/delta+(dual*penalty_growth).sqrt()).upper()
                coeffs.sort(key=lambda t: float(t.mid()),reverse=True)
                a=(2*coeffs[0]-coeffs[1]-coeffs[2])/arb(6).sqrt()
                b=(coeffs[1]-coeffs[2])/arb(2).sqrt()
                result.append((a,b,support.upper(),penalty))
            return result
        self.last=merits(self.overlaps,self.masses,self.scalars,self.count)
        if self.stage%3==0:
            index=len(self.fields)
            if self.declared_fields is None:
                old_caps=[self.cap(i,16,Fraction(29,100)) for i in range(16)]
                fields=self.propose_fresh(roots,coefficients,uu,ww,image,norm,thr,row,center,old_caps)
            else:
                if index>=len(self.declared_fields):
                    raise ValueError("Missing updated ellipsoid panel fields")
                fields=self.declared_fields[index]
            self.fields.append(fields)
            self.fresh_bank=self.field_moments(fields)
        if self.fresh_bank is not None:
            self.last+=merits(*self.fresh_bank)
        self.stage+=1

    def propose_fresh(self,roots,coefficients,uu,ww,image,norm,threshold,row,center,caps):
        # All quantities in this fit are proposals. Directed checks use the rounded
        # exact panel field, regardless of the optimizer or quadrature quality.
        shrink=2
        n=self.moment_matrix.ncols()
        powers=as_numpy(self.moment_matrix)
        row_powers=as_numpy(self.row_moment_matrix)
        masses=as_numpy(self.mass_matrix).ravel()
        p=powers[:,:n//shrink*shrink].reshape(len(roots),-1,shrink).sum(axis=2)
        q=row_powers[:,:n//shrink*shrink].reshape(len(roots),-1,shrink).sum(axis=2)
        m=masses[:n//shrink*shrink].reshape(-1,shrink).sum(axis=1)
        w=np.asarray([float(x.mid()) for x in row])@q[:len(row)]
        sqrt_w=w**.5
        ww_num=float(ww.mid())
        norm_root=float(norm.sqrt().mid())
        modal=(np.asarray([float(x.mid()) for x in coefficients])@p-float(center.mid())*m)/norm_root
        ordinary=np.asarray([float(x.mid()) for x in uu])
        features=np.asarray([float(x.mid()) for x in roots])[:,None]*(p-ordinary[:,None]*m[None,:]/ww_num)
        features-=as_numpy(image)*modal[None,:]/norm_root
        features/=sqrt_w[None,:]
        _,s,Vh=np.linalg.svd(features,full_matrices=False)
        active=s>1e-5
        kernel=s[active,None]*Vh[active,:]
        moment=np.column_stack([m/(sqrt_w*ww_num**.5),modal/sqrt_w])
        moment_coordinates=moment/sqrt_w[:,None]
        basis=np.array([[2/np.sqrt(6),0],[-1/np.sqrt(6),1/np.sqrt(2)],[-1/np.sqrt(6),-1/np.sqrt(2)]])
        a=float(threshold.mid())
        profiles=[]
        for i,cap in enumerate(caps):
            angle=(i+.5)*np.pi/(3*len(caps))
            v=basis@np.array([np.cos(angle),np.sin(angle)])
            A=max(.01,float(cap)-.008)
            trial=A*(modal/w)[:,None]*v
            target_moments=np.vstack([np.zeros(3),A*v])
            prices=np.zeros(4)
            perturbation=np.zeros_like(trial)
            def project(prices,plus):
                parameter=prices.reshape(2,2)@basis.T
                center=plus+moment_coordinates@parameter
                z=phase.project_simplex(center+1/3)-1/3
                val=np.sum(w[:,None]*z*(center-z/2))-np.sum(parameter*target_moments)
                residual=moment.T@(z*sqrt_w[:,None])-target_moments
                return center,z,val,(residual@basis).ravel()
            for step in range(18):
                plus=trial+(kernel.T@(kernel@perturbation))/(a*sqrt_w[:,None])
                def fun(prices):
                    _,_,val,grad=project(prices,plus)
                    return val,grad
                fit=minimize(fun,prices,jac=True,method="BFGS",options={"maxiter":60,"gtol":1e-8})
                prices=fit.x
                center,z,_,_=project(prices,plus)
                updated=(z-trial)*sqrt_w[:,None]
                error=np.linalg.norm(updated-perturbation)
                perturbation=updated
                if error<2e-7:
                    break
            normal=center-z
            normal-=normal.mean(axis=1)[:,None]
            profiles.append(np.rint(NORMAL_DEN*normal).astype(np.int64).tolist())
        return profiles

    def field_moments(self,profiles):
        count=len(profiles)
        n=self.moment_matrix.ncols()
        if count!=16 or any(len(profile)*2!=n for profile in profiles):
            raise ValueError("Incomplete panel fields in the updated ellipsoid bank")
        labels=[]
        scalars=[]
        for i in range(n):
            for profile in profiles:
                vector=[arb(c)/NORMAL_DEN for c in profile[i//2]]
                mean=sum(vector)/3
                vector=[x-mean for x in vector]
                labels+=vector
                scalars.extend([max(v.upper() for v in vector),sum(v*v for v in vector)])
        normals=arb_mat(n,3*count,labels)
        return (self.moment_matrix*normals,self.mass_matrix*normals,
                self.row_moment_matrix*arb_mat(n,2*count,scalars),count)

    def cap(self,direction_index,angle_bins,incumbent):
        left=arb.pi()*direction_index/(3*angle_bins)
        right=arb.pi()*(direction_index+1)/(3*angle_bins)
        theta=left.union(right)
        for a,b,support,penalty in self.last:
            projection=a*theta.cos()+b*theta.sin()
            if projection > 0:
                projection=min((a*x.cos()+b*x.sin()).lower() for x in (left,right))
            remaining=(projection-penalty).lower()
            if remaining > 0:
                possible=(support/remaining).upper()
                safe=Fraction(int((AMP_DEN*possible).ceil().unique_fmpz()), AMP_DEN)
                incumbent=min(incumbent,safe)
        return incumbent


# The flat row is shared by the Hilbert-space Gram, the pointwise
# residual bounds, and the density-ratio checks.
flat_trial_tail=base.rescale(base.raw_trial_tail,"<flat ellipsoid tilted trial tail>",{
    "c = 1/(30*kappa.sqrt().upper())":"c = enclose(EXTERIOR_FLOOR)",
    "arb(degree)+arb(5)/2":"arb(degree)+arb(3)/2",
    "low.gamma_upper(arb(5)/2)":"low.gamma_upper(arb(3)/2)",
})
flat_trial_tail.__globals__["EXTERIOR_FLOOR"]=spectral.EXTERIOR_FLOOR

flat_ratio_cap=base.rescale(base.weight_ratio_cap,"<flat ellipsoid tilted ratio>",{
    "c = 1/(30*kappa.sqrt().upper())":"c = enclose(EXTERIOR_FLOOR)",
    "tilt/c*radius**2":"tilt/c*radius",
})
flat_ratio_cap.__globals__["EXTERIOR_FLOOR"]=spectral.EXTERIOR_FLOOR

flat_one_tilt=base.rescale(base.one_tilt_bound,"<flat ellipsoid tilted support>",{
    "((kappa_gap*radius**2).gamma_upper(arb(1)/2)\n"
    "                /(kappa_gap.sqrt()*30*kappa.sqrt().upper()))":
        "enclose(EXTERIOR_FLOOR)*(-kappa_gap*radius**2).exp()/kappa_gap",
})
flat_one_tilt.__globals__["EXTERIOR_FLOOR"]=spectral.EXTERIOR_FLOOR

flat_triangle=base.rescale(phase.triangle.priced_triangle_bounds,
                           "<flat ellipsoid triangle support>",{
    "scaling=1/(30*kappa.sqrt().upper())":"scaling=base.enclose(EXTERIOR_FLOOR)",
    "(tail_scale*radius**2).gamma_upper(arb(1)/2)*scaling/tail_scale.sqrt()":
        "scaling*(-tail_scale*radius**2).exp()/tail_scale",
})
flat_triangle.__globals__["EXTERIOR_FLOOR"]=spectral.EXTERIOR_FLOOR

STAGE=base.rescale(phase.STAGE,"<stage-updated residual ellipse>",{
    "    radius=arb(17)":"    radius=arb(10)",
    "    direction_index=-1":
        "    prepare_ellipsoid(row,roots,coefficients,tt,uu,ww,image,norm,delta,excess,residual)\n"
        "    direction_index=-1",
    "        right=clipping_cap(joint_clip_data,direction_index,angle_bins,h,right)":
        "        right=ellipsoid_amplitude_cap(direction_index,angle_bins,right)\n"
        "        right=clipping_cap(joint_clip_data,direction_index,angle_bins,h,right)",
})


def certify_slab(left,right,declared_stages=None,declared_fields=None):
    if not Fraction(7,10)<=left<=right<=Fraction(9,10):
        raise ValueError("The exterior flat row requires a correlation of at least seven tenths")
    base.ctx.prec=base.cc10.PRECISION
    for b,floor in spectral.FLOORS:
        if not spectral.flat_row_lower(arb(b))>base.enclose(floor):
            raise ValueError("The directed flat floor lacks its required margin")
    probes=ProbeBank(left,right,declared_fields)
    enclosure={}
    original_initialise=base.initialise
    def initialise(band,priced_bounds):
        current_parts=base.cc10.proof.spent.parts
        def remember_parts(*args):
            result=current_parts(*args)
            enclosure["tail"]=result[-1]
            return result
        with patch.object(base.cc10.proof.spent,"parts",remember_parts):
            return original_initialise(band,priced_bounds)

    def prepare_ellipsoid(row,roots,coefficients,tt,uu,ww,image,norm,delta,excess,residual):
        probes.prepare(row,roots,coefficients,tt,uu,ww,image,norm,delta,excess,residual,enclosure["tail"])

    with ExitStack() as context:
        bindings=[
            (base.central,"prepare_ellipsoid",prepare_ellipsoid),
            (base.central,"ellipsoid_amplitude_cap",probes.cap),
            (base,"initialise",initialise),
            (base,"SCALED_RADIUS",spectral.RADIUS),
            (base,"FullRowQuadrature",spectral.FlatRowQuadrature),
            (base,"raw_trial_tail",flat_trial_tail),
            (base,"weight_ratio_cap",flat_ratio_cap),
            (base,"one_tilt_bound",flat_one_tilt),
            (base.cubic,"mixed_parts",spectral.flat_parts),
            (phase.triangle,"priced_triangle_bounds",flat_triangle),
            (phase,"STAGE",STAGE),
        ]
        for module,name,value in bindings:
            context.enter_context(patch.object(module,name,value,create=True))
        result=exact.certify_slab(left,right,declared_stages)
    if declared_fields is not None and len(probes.fields)!=len(declared_fields):
        raise ValueError("Unexpected extra updated ellipsoid panel fields")
    return result | {"ellipsoid_fields":probes.fields}


def pins():
    paths=(Path(__file__),Path(ellipse.__file__),ellipse.RECEIPT,Path(spectral.__file__))
    return exact.pins() | {path.name:sha256(path.read_bytes()).hexdigest() for path in paths}


def replay_one(record):
    left,right=map(Fraction,record["rho"])
    check=certify_slab(left,right,record["stages"],record["ellipsoid_fields"])
    if check!=record:
        raise ValueError("The updated ellipsoid slab differs from the retained receipt")
    return check


verify=base.rescale(base.verify,"<ellipsoidal phase verify>",{})
verify.__globals__.update(pins=pins,replay_one=replay_one)
main=base.rescale(base.main,"<ellipsoidal phase command>",{})
main.__globals__.update(RECEIPT=RECEIPT,certify_slab=certify_slab,verify=verify,pins=pins)


if __name__=="__main__":
    main()
