"""Floating point matched, ordinary shared-three-ring collar test at rho=.788.

The input contains two fixed matched Stage-74 profile slices. Shell weights
are conservative Gaussian product-shell capacities, and each angular kernel
uses the center of the shell. Every enumerated angular assignment is an
ordinary partition with the given masses. Enumeration is exhaustive only in
the finite collar/template/rotation family. NumPy/SciPy arithmetic is floating.
"""

import json
from itertools import combinations, product

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import ive

RHO = .788
D = 1 - RHO**2
EDGES = ((0, 1), (0, 2), (1, 2))
M = np.arange(1, 29)

MATCHED = [
  {
    "case": "early-45-degrees",
    "amplitude": 0.1045,
    "raw_ratio": 0.9631887041514479,
    "norm_ratio": 1.0429907613913745,
    "shells": [
      [
        0.6846153846153846,
        0.7538461538461538
      ],
      [
        1.169230769230769,
        1.2384615384615383
      ],
      [
        1.8615384615384614,
        1.9307692307692306
      ]
    ],
    "widths": [
      [
        0.28534766427118247,
        0.3159647297285854,
        0.39868760600023206
      ],
      [
        0.3290070836715767,
        0.33056879637047804,
        0.3404241199579452
      ],
      [
        0.37976757571286207,
        0.34998452853881856,
        0.2702478957483193
      ]
    ]
  },
  {
    "case": "live-norm-high-60-degrees",
    "amplitude": 0.247,
    "raw_ratio": 1.550000000035945,
    "norm_ratio": 1.1635157079148848,
    "shells": [
      [
        0.8923076923076922,
        0.9615384615384615
      ],
      [
        1.0307692307692307,
        1.0999999999999999
      ],
      [
        1.2384615384615383,
        1.3076923076923075
      ]
    ],
    "widths": [
      [
        0.30752590218345954,
        0.3075259052999133,
        0.3849481925166271
      ],
      [
        0.3337697989147471,
        0.33376980216268953,
        0.3324603989225633
      ],
      [
        0.3643529603595189,
        0.36435296377874393,
        0.27129407586173715
      ]
    ]
  }
]

def cap_moments(p,m):
    return np.sin(np.pi*m[:,None,None]*p)/(np.pi*m[:,None,None])


def centers(p):
    return 2*np.pi*(np.cumsum(p,axis=-1)-p/2)


def weight_data(y,h):
    n=np.exp(-D*(y-h)**2)-np.exp(-D*(y+h)**2)
    k=2*RHO*y[:,None]*y
    # Finite radial density relative to the product radial law. The lower
    # estimate on each rectangle separates the negative exponential and I0.
    # This is directed analytically, but evaluated in double precision.
    kmin=2*RHO*(y-h)[:,None]*(y-h)
    row0=ive(0,kmin)*np.exp(kmin)
    radial=np.exp(-RHO**2*((y+h)[:,None]**2+(y+h)**2))*row0/D
    return n,k,radial*n[:,None]*n


def extraction(p,k):
    c=np.cos(np.pi*p)
    K=np.maximum((1-c[:,None,:]**2)*c[None,:,:]/c[:,None,:],
                 (1-c[None,:,:]**2)*c[:,None,:]/c[None,:,:]).max(axis=-1)
    K=np.minimum(K,4)
    fac=k*np.exp(-K*k/4-k)/ive(0,k)
    return K,fac


def optimize_consecutive(p,k,weight,m_max):
    m=np.arange(1,m_max+1)
    amp=cap_moments(p,m)
    bessel=ive(m[:,None,None],k)/ive(0,k)
    ang=centers(p)
    modepairs=[]
    for a,b in EDGES:
        best=-float("inf")
        for s in (1,-1):
            values=2*bessel[:,a,b]*np.sum(amp[:,a]*amp[:,b]*
                     np.exp(1j*m[:,None]*(ang[a]-s*ang[b])),axis=-1)
            phase=np.linspace(-np.pi,np.pi,128,endpoint=False)
            peaks=(np.real(np.exp(-1j*phase[:,None]*m)@values)).argmax()
            def obj(x):
                z=values*np.exp(-1j*m*x[0])
                return -z.real.sum(),np.array([-(m*z.imag).sum()])
            trial=minimize(obj,np.array([phase[peaks]]),jac=True,
                           method="BFGS",options={"gtol":1e-14})
            best=max(best,-trial.fun)
        modepairs.append(best+p[a]@p[b])

    all_results=[]
    for s1,s2 in product((1,-1),repeat=2):
        orient=np.array([1,s1,s2])
        ang0=ang*orient[:,None]
        raw=np.stack([2*bessel[:,a,b]*weight[a,b]*np.sum(amp[:,a]*amp[:,b]*
                       np.exp(1j*m[:,None]*(ang0[a]-ang0[b])),axis=-1)
                       for a,b in EDGES])
        def objective(x):
            z=np.r_[0,x]
            phase=np.array([z[a]-z[b] for a,b in EDGES])
            e=raw*np.exp(1j*m*phase[:,None])
            slope=-(e.imag@m)
            gradient=np.array([-slope[0]+slope[2],-slope[1]-slope[2]])
            return -e.real.sum(),-gradient
        starts=[np.angle(raw[:2,0]),np.zeros(2),np.array([np.pi,np.pi])]
        for start in starts:
            op=minimize(objective,start,jac=True,method="BFGS",options={"gtol":1e-15})
            static=sum(weight[a,b]*(p[a]@p[b]) for a,b in EDGES)
            all_results.append((-op.fun+static,op.x,orient))
    return np.array(modepairs),max(all_results,key=lambda x:x[0])


def pair_pose(p1,p2,kap,sign):
    c1,c2=centers(np.stack((p1,p2)))
    amp=cap_moments(np.stack((p1,p2)),M)
    mode=2*ive(M,kap)/ive(0,kap)*np.sum(amp[:,0]*amp[:,1]*
             np.exp(1j*M[:,None]*(c1-sign*c2)),axis=1)
    def score(theta):
        return -(np.exp(-1j*M*theta)@mode).real
    angles=np.linspace(-np.pi,np.pi,192,endpoint=False)
    slot=int(np.argmin([score(t) for t in angles]))
    a=angles[slot]
    opt=minimize_scalar(score,bounds=(a-np.pi/96,a+np.pi/96),method="bounded",
                        options={"xatol":1e-14})
    return float(opt.x)


def moment(left,right):
    return (np.exp(1j*M*right)-np.exp(1j*M*left))/(2j*np.pi*M)


def build_templates(p,half):
    # Three exact fixed core arcs and six half-collar panels, two per
    # interface. Every label gets exactly two of the six panels.
    ends=np.r_[0,2*np.pi*np.cumsum(p)]
    core=np.stack([moment(ends[j]+half,ends[j+1]-half) for j in range(3)],axis=1)
    if np.min(np.diff(ends))<=2*half:
        raise ValueError("Overlapping angular collars")
    panel=np.stack([moment(x-half,x) if j==0 else moment(x,x+half)
                    for x in ends[:3] for j in (0,1)],axis=1)
    patterns=[]
    indexes=tuple(range(6))
    for one in combinations(indexes,2):
        rem=tuple(x for x in indexes if x not in one)
        for two in combinations(rem,2):
            three=tuple(x for x in rem if x not in two)
            patterns.append(np.stack([panel[:,ij].sum(axis=1)
                                      for ij in (one,two,three)],axis=1)+core)
    a=np.stack(patterns)
    target=cap_moments(p[None,:],M)[:,0]*np.exp(1j*M[:,None]*centers(p))
    base=int(np.argmin(np.max(np.abs(a-target[None,...]),axis=(1,2))))
    if np.max(np.abs(a[base]-target))>1e-12:
        raise ValueError("The exact consecutive control is missing from the template")
    return a,base


def coefficients(p,cap_radius,k,weights):
    consecut_pairs, (consecut_common,phase,orientation)=optimize_consecutive(p,k,weights,len(M))
    rho01=pair_pose(p[0],p[1],k[0,1],1)
    rho02=pair_pose(p[0],p[2],k[0,2],1)
    # Pair geometry is in the common positive orientation.
    rho12=pair_pose(p[1],p[2],k[1,2],1)
    traces=[
        np.array([0.]),
        np.unique(np.r_[phase[0],rho01,rho02-rho12,phase[0]+np.array([-.02,-.005,0.,.005,.02])]),
        np.unique(np.r_[phase[1],rho02,rho01+rho12,phase[1]+np.array([-.02,-.005,0.,.005,.02])])
    ]
    signature=[]
    allstates=[]
    for j in range(3):
        data,baseline=build_templates(p[j],cap_radius)
        rotation_batches=[]
        labels=[]
        for sign in ([1] if j==0 else [1,-1]):
            for x in traces[j]:
                f=data if sign==1 else data.conj()
                rotation_batches.append(f*np.exp(1j*M*x)[None,:,None])
                labels.extend((float(x),sign,i==baseline) for i in range(len(f)))
        allstates.append(np.concatenate(rotation_batches,axis=0))
        signature.append(labels)
    r=[]
    for a,b in EDGES:
        kappa=k[a,b]
        w=(2*ive(M,kappa)/ive(0,kappa))[:,None]
        first=(allstates[a]*w).reshape(len(allstates[a]),-1)
        second=allstates[b].reshape(len(allstates[b]),-1)
        # Finite template matrix for the retained harmonics. Bessel coefficients are
        # shared between independent and ordinary three-ring models.
        matrix=weights[a,b]*((first@second.conj().T).real+p[a]@p[b])
        r.append(matrix)
    r01,r02,r12=r
    best=(-np.inf,None)
    for i, (ab,ac) in enumerate(zip(r01,r02,strict=True)):
        cur=ab[:,None]+ac[None,:]+r12
        pos=np.unravel_index(cur.argmax(),cur.shape)
        val=cur[pos]
        if val>best[0]:
            best=(val,(i,*pos))
    individual=sum(t.max() for t in r)
    return {
        "half_collar_radians":cap_radius,
        "colourings_per_rotation":90,
        "shared_states":[len(x) for x in allstates],
        "pair_matrices":[list(t.shape) for t in r],
        "shared_global_discrete_colour_optimum":float(best[0]),
        "pairwise_global_discrete_colour_optimum":float(individual),
        "pure_sharing_gap":float(individual-best[0]),
        "shared_winner_controls":[signature[j][i] for j,i in enumerate(best[1])],
        "pair_best_is_consecutive":[[signature[a][i],signature[b][j]] for t,(a,b) in zip(r,EDGES)
                    for i,j in [np.unravel_index(t.argmax(),t.shape)]],
        "continuous_consecutive_shared":float(consecut_common),
        "continuous_consecutive_pair":float(sum(weights[a,b]*v for v,(a,b) in zip(consecut_pairs,EDGES,strict=True))),
    }



def matched_shells():
    results=[]
    for exact in MATCHED:
        edges=np.asarray(exact["shells"])
        y=edges.mean(axis=1)
        p=np.asarray(exact["widths"])
        nu,k,w=weight_data(y,(edges[:,1]-edges[:,0])/2)
        a=exact["amplitude"]
        if np.max(abs(p.sum(axis=1)-1))>5e-14 or np.max(abs(p-1/3))>=.07:
            raise ValueError("Mass or GAC cube check failed")
        normalizer=2/(D*a*a)
        caps=np.sin(np.pi*p)/np.pi
        moments=caps*np.exp(1j*centers(p))
        gamma=np.maximum(0,caps@caps.T-np.abs(moments@moments.conj().T))
        _,fac=extraction(p,k)
        exact_pair=normalizer*sum(w[i,j]*fac[i,j]*gamma[i,j] for i,j in EDGES)
        zeta=1+2.1*RHO/4
        dminus=1-.786**2
        eps=.07
        c=(np.sin(np.pi*(1/3-eps))**2*(1-np.cos(2*np.pi*eps))/(12*np.pi**2*eps**2))
        density=2*zeta**1.5/(D*np.sqrt(np.pi))*y*np.exp(-(zeta-D)*y*y)
        coeff=np.pi*.786*c/(2*zeta**3)*(D/dminus)**2
        carried=normalizer*D*coeff*sum(
            nu[i]*nu[j]*density[i]*density[j]*np.sum((p[i]-p[j])**2)*
            np.exp(2.1*.786*D/(4*dminus)*(y[i]-y[j])**2) for i,j in EDGES)
        harmonics=cap_moments(p,M)
        effective=ive(M[:,None,None],k)/ive(0,k)
        pair_upper=sum(w[i,j]*(p[i]@p[j]+2*np.sum(
            effective[:,i,j,None]*harmonics[:,i]*harmonics[:,j])-fac[i,j]*gamma[i,j])
            for i,j in EDGES)
        tail=normalizer*sum(w[i,j]*ive(29,k[i,j])/ive(0,k[i,j]) for i,j in EDGES)
        rows=[]
        for eta in (.02,.07,.18):
            row=coefficients(p,eta,k,w)
            shared=row["shared_global_discrete_colour_optimum"]
            independent=row["pairwise_global_discrete_colour_optimum"]
            rows.append({
                "half_collar_radians":eta,
                "states":row["shared_states"],
                "normalized_increment_finite_family":normalizer*(independent-shared),
                "normalized_pair_gain_over_consecutive":
                    normalizer*(independent-row["continuous_consecutive_pair"]),
                "normalized_shared_gain_over_consecutive":
                    normalizer*(shared-row["continuous_consecutive_shared"]),
                "normalized_unrestricted_SA4_upper_at_shell_centers":
                    max(0,normalizer*(pair_upper-shared)+2*tail),
            })
        results.append({"case":exact["case"],"amplitude":a,"raw_ratio":exact["raw_ratio"],
                        "numerical_norm_over_amplitude_squared":exact["norm_ratio"],
                        "shell_centers":y.tolist(),
                        "existing_carried_pair_loss_center_sample":carried,
                        "GAC21_pair_loss_center_sample":exact_pair,
                        "analytic_positive_Bessel_tail_bound":tail,
                        "results":rows})
    return results


if __name__=="__main__":
    print(json.dumps(matched_shells(),indent=2))
