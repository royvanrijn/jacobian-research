"""Matched finite Gaussian atom lift around the exact B12 binary-swap mass row."""
from dataclasses import dataclass
from math import log, pi, sqrt
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.special import ndtr, ndtri, roots_legendre


r = .90
d = 1-r*r
sigma = sqrt(d)
mass_scale = 1/4000
tau = np.array([[-.5,sqrt(3)/2],[-.5,-sqrt(3)/2]])
normal = np.array([[sqrt(3)/2,.5],[sqrt(3)/2,-.5]])
bisector = np.array([[.5,sqrt(3)/2],[.5,-sqrt(3)/2],[-1.,0.]])
side_ray = np.array([[1.,0.],*tau])


@dataclass
class Atom:
    nodes: np.ndarray
    weight: np.ndarray
    mass: float
    label: int
    switched: int
    group: int
    radius: tuple
    angle: tuple
    gap_floor: float


def nodes_on_interval(a,b,x):
    return a+(b-a)*x


def atoms(degree,leakage,outer_radius):
    x,w=roots_legendre(degree)
    x,w=(x+1)/2,w/2
    weight=(w[:,None]*w[None,:]).ravel()
    output=[]
    radius=[x for x in [sqrt(2*log(2)),1.4,1.8,2.4,3.2,4.2] if x<outer_radius]+[outer_radius]
    angle=[0.,.001,.003,.006,.02,.08,.23,pi/6]
    for side in range(2):
        for a,b in zip(radius[:-1],radius[1:],strict=True):
            for c,e in zip(angle[:-1],angle[1:],strict=True):
                wa,wb=np.exp(-np.array([a,b])**2/2)
                rad=np.sqrt(-2*np.log(nodes_on_interval(wb,wa,x)))[:,None]
                theta=(1-2*side)*nodes_on_interval(c,e,x)[None,:]
                output.append(Atom(np.stack([rad*np.cos(theta),rad*np.sin(theta)],-1).reshape(-1,2),
                                   weight,(wa-wb)*(e-c)/(2*pi),side,1-side,side,
                                   (a,b),((c,e) if side==0 else (-e,-c)),
                                   ndtr(r*a*np.cos(e)/sigma)*(2*ndtr(r*a*np.sin(c)/sigma)-1)))
    if leakage:
        for i in range(2):
            for side in range(2):
                label,switched=(i,2) if side==0 else (2,i)
                for a,b in ((.6,.7),(.7,.8)):
                    for c,e in ((0.,.001),(.001,.005),(.005,.05)):
                        sa,sb=ndtr([a,b])
                        ya,yb=ndtr([c,e])
                        s=ndtri(nodes_on_interval(sa,sb,x))[:,None,None]
                        y=(1-2*side)*ndtri(nodes_on_interval(ya,yb,x))[None,:,None]
                        pt=(s*tau[i]+y*normal[i]).reshape(-1,2)
                        beta=(1-2*i)*2*pi/3
                        sign=(1-2*side)*(-1+2*i)
                        angles=sorted([beta+sign*np.arctan(c/b),beta+sign*np.arctan(e/a)])
                        output.append(Atom(pt,weight,(sb-sa)*(yb-ya),label,switched,2+2*i+side,
                                           (np.hypot(a,c),np.hypot(b,e)),angles,
                                           ndtr(r*a/sigma)*(2*ndtr(r*c/sigma)-1)))
    return output


def mehler(x,y):
    # x and y are arrays of arbitrary points, flattened before broadcasting.
    delta=x[:,None,:]-y[None,:,:]
    xx=np.sum(x*x,axis=1)[:,None]
    yy=np.sum(y*y,axis=1)[None,:]
    return np.exp((r*(1-r)*(xx+yy)-r*np.sum(delta*delta,axis=2))/(2*d))/d

def mehler_bounds(first,second):
    (a,b),(c,e)=first.radius,second.radius
    lo=first.angle[0]-second.angle[1]
    hi=first.angle[1]-second.angle[0]
    cosines=[np.cos(lo),np.cos(hi)]
    for multiple in range(-2,3):
        if lo<=multiple*pi<=hi:
            cosines.append((-1.)**multiple)
    def extremal(cosine,func):
        xy=[(u,v) for u in [a,b] for v in [c,e]]
        for x in [a,b]:
            y=cosine*x/r
            if c<=y<=e:
                xy.append((x,y))
        for y in [c,e]:
            x=cosine*y/r
            if a<=x<=b:
                xy.append((x,y))
        return np.exp(func((2*r*cosine*x*y-r*r*(x*x+y*y))/(2*d) for x,y in xy))/d
    return extremal(min(cosines),min),extremal(max(cosines),max)

def projection_interval(atom, angle):
    lo,hi=np.subtract(atom.angle,angle)
    z=[np.cos(lo),np.cos(hi)]
    for multiple in range(-4,5):
        if lo<=multiple*pi<=hi:
            z.append((-1.)**multiple)
    a=[h*k for h in [min(z),max(z)] for k in atom.radius]
    return min(a),max(a)


def conditional_box_probability(source,target):
    direction=sum(target.angle)/2
    invariant=1.
    for angle in [direction,direction+pi/2]:
        left,right=projection_interval(target,angle)
        src_l,src_u=projection_interval(source,angle)
        mean=np.clip((left+right)/2,r*src_l,r*src_u)
        al,au=(left-mean)/sigma,(right-mean)/sigma
        # Evaluation as a lower-tail difference limits cancellation.
        part=ndtr(-al)-ndtr(-au) if al>0 else ndtr(au)-ndtr(al)
        invariant*=part
    return invariant


def reference_scores(x):
    e,w=roots_legendre(36)
    e,w=(e+1)/2,w/2
    a=x@bisector.T*(r/sigma)
    tangent=np.stack([-bisector[:,1],bisector[:,0]],axis=1)
    b=x@tangent.T*(r/sigma)
    cusp=np.clip(-b,-10,10)
    total=0.
    for l,h in [(-10.,cusp),(cusp,10.)]:
        q=np.expand_dims(l,-1)+np.expand_dims(h-l,-1)*e
        val=np.exp(-q*q/2)/sqrt(2*pi)*ndtr(a[:,:,None]-np.abs(b[:,:,None]+q)/sqrt(3))
        total=total+(val@w)*(h-l)
    return total


def reference_gradients(x):
    out=np.zeros((len(x),3,2))
    t=side_ray
    normals=np.array([[0.,1.],*normal])
    for j,(a,b) in enumerate([(0,1),(0,2),(1,2)]):
        nt=r*x@normals[j]/sigma
        st=r*x@t[j]/sigma
        factor=r/sigma*np.exp(-nt*nt/2)/sqrt(2*pi)*ndtr(st)
        out[:,a,:]+=factor[:,None]*normals[j]
        out[:,b,:]-=factor[:,None]*normals[j]
    return out


def field(x):
    result=np.zeros_like(x)
    for t,n in zip(tau,normal,strict=True):
        s,y=x@t,x@n
        q=np.clip(5*(s-.6),0.,1.)
        psi=64*q**3*(1-q)**3
        dp=960*q*q*(1-q)**2*(1-2*q)
        yy=np.clip(20*y,-1,1)
        zeta=(1-yy*yy)**3
        dz=-120*yy*(1-yy*yy)**2
        result+=(-psi*dz)[:,None]*t+(dp*zeta)[:,None]*n
    return result*(2*pi*np.exp(np.sum(x*x,axis=1)/2))[:,None]


def setup(degree,leakage,outer_radius):
    A=atoms(degree,leakage,outer_radius)
    n=len(A)
    v=np.eye(3)[[a.switched for a in A]]-np.eye(3)[[a.label for a in A]]
    cen=np.array([a.weight@a.nodes for a in A])
    P=np.array([a.mass for a in A])
    g=np.array([a.group for a in A])
    totals=np.r_[1.,1.,[leakage]*4] if leakage else np.ones(2)
    limits=np.minimum(totals[g],P/mass_scale)
    scores=np.array([a.weight@reference_scores(a.nodes) for a in A])
    probe_s=np.array([.22,.55,1.1])
    probe=np.concatenate([probe_s[:,None]*z for z in bisector])
    starts=np.repeat(np.arange(3),len(probe_s))
    origins=mehler(np.zeros((1,2)),np.concatenate([a.nodes for a in A])).reshape(n,-1)
    origin=origins@A[0].weight
    pK=np.array([mehler(probe,a.nodes)@a.weight for a in A]).T
    pS=reference_scores(probe)
    ray_points=np.concatenate([np.array([.2,.35])[:,None]*t for t in side_ray])
    rayK=np.array([mehler(ray_points,a.nodes)@a.weight for a in A]).T
    flow_L=np.array([a.weight@np.einsum('nj,nij,i->n',field(a.nodes),
                          reference_gradients(a.nodes),vec) for a,vec in zip(A,v,strict=True)])
    q,w=roots_legendre(24)
    q,w=(q+1)/2,w/2
    s=.6+.2*q
    dp=960*q*q*(1-q)**2*(1-2*q)
    for j,t in enumerate(tau):
        boundary=np.array([(.2*w*dp)@mehler(s[:,None]*t,a.nodes)@a.weight for a in A])
        flow_L-=boundary*(v[:,j]-v[:,2])
    K=np.zeros((n,n))
    flow=np.zeros((n,n))
    Vs=[field(a.nodes) for a in A]
    for i,a in enumerate(A):
        x,Vx=a.nodes,Vs[i]
        for j in range(i,n):
            c=A[j]
            y,Vy=c.nodes,Vs[j]
            k=mehler(x,y)
            K[i,j]=K[j,i]=a.weight@k@c.weight
            if np.any(Vx!=0) or np.any(Vy!=0):
                cx=np.sum(Vx*x,axis=1)
                cy=np.sum(Vy*y,axis=1)
                cv=(r/(2*d))*(Vx@y.T+x@Vy.T-r*(cx[:,None]+cy[None,:]))
                flow[i,j]=flow[j,i]=a.weight@(k*cv)@c.weight
    # Ward score variable reflects one common price vector calibrated at zero.
    return A,v,cen,g,totals,limits,scores,pK,pS,starts,origin,rayK,K,flow,flow_L


class LP:
    def __init__(self,n,limits):
        self.n=n
        tri=np.triu_indices(n)
        self.index=np.zeros((n,n),dtype=int)
        self.index[tri]=n+np.arange(len(tri[0]))
        self.index[(tri[1],tri[0])]=self.index[tri]
        self.dim=n+len(tri[0])
        self.scale=np.r_[limits,limits[tri[0]]*limits[tri[1]]]
        self.bounds=[(0.,1.)]*self.dim
        self.eq=[]
        self.ub=[]

    def extend(self,extra):
        indices=self.dim+np.arange(len(extra))
        self.dim+=len(extra)
        self.scale=np.r_[self.scale,extra]
        self.bounds.extend([(0.,1.)]*len(extra))
        return indices

    def add(self,ix,co,b=0.,equal=False):
        ix=np.asarray(ix)
        co=np.asarray(co)
        keep=np.abs(co)>1e-25
        (self.eq if equal else self.ub).append((ix[keep],co[keep],b))

    def matrix(self,rows):
        if not rows:
            return None,None
        scaled=[]
        for ix,co,b in rows:
            act=co*self.scale[ix]
            norm=max(abs(b),np.max(np.abs(act),initial=0.),1e-50)
            scaled.append((ix,act/norm,b/norm))
        rows=scaled
        row=np.repeat(np.arange(len(rows)),[len(t[0]) for t in rows])
        col=np.concatenate([t[0] for t in rows])
        values=np.concatenate([t[1] for t in rows])
        return coo_matrix((values,(row,col)),shape=(len(rows),self.dim)).tocsr(),np.array([t[2] for t in rows])

    def solve(self,objective,changes):
        base_eq=self.eq[:changes.get('eq_count',len(self.eq))]
        e,f=self.matrix(base_eq+changes.get('eq',[]))
        a,b=self.matrix(self.ub+changes.get('ub',[]))
        objective=objective*self.scale
        result=linprog(-objective/max(np.max(np.abs(objective)),1e-60),A_ub=a,b_ub=b,A_eq=e,b_eq=f,
                       bounds=self.bounds,method='highs',options={'primal_feasibility_tolerance':1e-9,
                       'dual_feasibility_tolerance':1e-9,'time_limit':45})
        if result.x is not None:
            result.x*=self.scale
        return result


def analyze(degree,leakage,outer_radius):
    A,v,cen,g,totals,limits,scores,pK,pS,starts,origin,rayK,K,flow,flow_L=setup(degree,leakage,outer_radius)
    n=len(A)
    lp=LP(n,limits)
    ids=np.arange(n)
    for group,total in enumerate(totals):
        idx=ids[g==group]
        lp.add(idx,np.ones(len(idx)),total,True)
        for k in ids:
            lp.add(np.r_[lp.index[k,idx],k],np.r_[np.ones(len(idx)),-total],0.,True)
    bare_eq_rows=len(lp.eq)
    # First-moment gauge about the reference, with conditional versions.
    mT=sqrt(3)/(2*sqrt(2*pi))
    refs=mT*bisector
    skew=cen[:,0]*(v@refs[:,1])-cen[:,1]*(v@refs[:,0])
    lp.add(ids,skew,0.,True)
    for k in ids:
        lp.add(lp.index[k,:],skew,0.,True)
    # Box products preserve information from narrow transfer subatoms.
    for i in ids:
        for j in ids:
            if limits[j]<totals[g[j]]-1e-10:
                lp.add([lp.index[i,j],i],[1.,-limits[j]])
    # Both authentic stability and flow use the same normalized x and pair products X.
    lin=2*np.array([scores[i,a.switched]-scores[i,a.label] for i,a in enumerate(A)])
    G=v@v.T
    objective=np.r_[lin,mass_scale*np.bincount(lp.index.ravel(),weights=(K*G).ravel(),minlength=lp.dim)[n:]]
    qflow=np.r_[flow_L,mass_scale*np.bincount(lp.index.ravel(),weights=(flow*G).ravel(),minlength=lp.dim)[n:]]
    flow_rows={'eq':[(np.arange(lp.dim),qflow,0.)]}
    winner_swapped={'ub':[]}
    winner_pure={'ub':[]}
    def add_win(where,ix,co,b=0.):
        where['ub'].append((np.array(ix),np.array(co),b))
    for k,a in enumerate(A):
        for new in range(3):
            if new==a.switched:
                continue
            g0=scores[k,a.switched]-scores[k,new]
            interaction=mass_scale*(K[k]-origin)*(v[:,a.switched]-v[:,new])
            add_win(winner_swapped,np.r_[k,lp.index[k,:]],-np.r_[g0,interaction])
    for k,i in enumerate(starts):
        for j in range(3):
            if j==i:
                continue
            add_win(winner_pure,ids,-mass_scale*(pK[k]-origin)*(v[:,i]-v[:,j]),pS[k,i]-pS[k,j])
    winner={'ub':winner_pure['ub']+winner_swapped['ub']}
    # Exact tie prices at zero, plus two separate unmodified probes per ray.
    fixed_rays={'eq':[]}
    for k,(i,j) in enumerate([(0,1),(0,2),(1,2)]):
        for row in rayK[2*k:2*k+2]:
            fixed_rays['eq'].append((ids,(row-origin)*(v[:,i]-v[:,j]),0.))
    # Explicit symmetric balanced fractional control and its rank-one lift.
    control=np.array([totals[j]*limits[i]/limits[g==j].sum() for i,j in enumerate(g)])
    tri=np.triu_indices(n)
    control=np.r_[control,control[tri[0]]*control[tri[1]]]
    eqv=max(abs(c@control[ii]-b) for ii,c,b in lp.eq)
    ubv=max(c@control[ii]-b for ii,c,b in lp.ub)
    assert eqv<2e-12 and ubv<2e-12, (eqv,ubv)
    print("Explicit balanced base rank-one control",eqv,ubv,"delta",objective@control*mass_scale,
          "flow",qflow@control*mass_scale,flush=True)
    separated_Q=np.r_[np.zeros(n),objective[n:]]
    separated_L=np.r_[objective[:n],np.zeros(lp.dim-n)]
    mehler_intervals=np.array([[mehler_bounds(a,b) for b in A] for a in A])
    raw=(G*np.take_along_axis(mehler_intervals,(G>=0).astype(int)[:,:,None],axis=2)[:,:,0]).ravel()
    continuous=np.r_[-2*np.array([a.gap_floor for a in A]),
                     mass_scale*np.bincount(lp.index.ravel(),weights=raw,minlength=lp.dim)[n:]]
    results={}
    for mode,cuts,goal in [('stability',{},objective),('winner_pure',winner_pure,objective),
                      ('winner',winner,objective),('flow',flow_rows,objective),
                      ('winner_flow',winner|flow_rows,objective),
                      ('winner_more_ties',winner|fixed_rays,objective),
                      ('separated_Q',{},separated_Q),('separated_L',{},separated_L),
                      ('continuous_ranges',{'eq_count':bare_eq_rows},continuous)]:
        result=lp.solve(goal,cuts)
        out={'status':int(result.status),'message':result.message}
        if result.x is not None:
            out.update(value=float(goal@result.x*mass_scale),adverse=float(objective@result.x*mass_scale),
                       flow=float(qflow@result.x*mass_scale),
                       loss=float(-lin@result.x[:n]*mass_scale),
                       interaction=float(objective[n:]@result.x[n:]*mass_scale))
        results[mode]=out
        print(degree,leakage,outer_radius,mode,out,flush=True)

    positive=np.array([(i,j) for i in ids for j in range(i,n) if G[i,j]>0])
    c,d_idx=positive.T
    weights=(1+(c!=d_idx))*G[c,d_idx]
    p=np.array([a.mass/mass_scale for a in A])
    # Each live positive kernel integral gets three independent upper constraints:
    # product range, integrated full-atom cap, and two conditional box probabilities.
    upper=np.minimum(K[c,d_idx]*p[c]*p[d_idx],
                     mehler_intervals[c,d_idx,1]*limits[c]*limits[d_idx])
    extra=lp.extend(upper)
    capped=np.r_[continuous,np.zeros(len(extra))]
    capped[lp.index[c,d_idx]]=0.
    capped[extra]=mass_scale*weights
    unsubpped={'ub':[],'eq_count':bare_eq_rows}
    cond_capped={'ub':[],'eq_count':bare_eq_rows}
    for i,j,z in zip(c,d_idx,extra,strict=True):
        unsubpped['ub'].append((np.array([z,lp.index[i,j]]),
                             np.array([1.,-mehler_intervals[i,j,1]]),0.))
        for a,b in [(i,j),(j,i)]:
            prob=conditional_box_probability(A[a],A[b])
            cond_capped['ub'].append((np.array([z,a]),np.array([1.,-prob/mass_scale]),0.))
    cond_capped['ub']+=unsubpped['ub']
    for mode,cuts in [('continuous_caps',unsubpped),('continuous_caps_conditional',cond_capped)]:
        res=lp.solve(capped,cuts)
        out={'status':int(res.status),'message':res.message}
        if res.x is not None:
            out['value']=float(capped@res.x*mass_scale)
            contribution=mass_scale**2*weights*res.x[extra]
            row=int(np.argmax(contribution))
            first,second=int(c[row]),int(d_idx[row])
            out['largest_positive_pair']=[first,second]
            out['largest_positive_pair_radii']=[A[first].radius,A[second].radius]
            out['largest_positive_pair_value']=float(contribution[row])
        results[mode]=out
        print(degree,leakage,outer_radius,mode,out,flush=True)

    return {'degree':degree,'leakage_per_side_relative_to_m':leakage,'radius':outer_radius,
            'atoms':n,'modes':results}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--degrees',type=int,nargs='+',default=[5,9])
    parser.add_argument('--leakage',type=float,nargs='+',default=[0.,1e-4,.01])
    parser.add_argument('--radius',type=float,nargs='+',default=[6.])
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    data=[]
    for degree in args.degrees:
        for leakage in args.leakage:
            for radius in args.radius:
                data.append(analyze(degree,leakage,radius))
                if args.output:
                    args.output.write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    main()
