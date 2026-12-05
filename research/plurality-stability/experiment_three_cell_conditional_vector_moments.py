'''Floating-point latent moment pilot for CPQ6 at r=181/200.'''

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
from scipy.special import roots_hermitenorm, roots_legendre


def geometry(amplitudes, radial_order=24, angular_order=8):
    endpoints = [0., np.sqrt(-2*np.log(2/3)), np.sqrt(-2*np.log(1/3)), 5.5]
    legendre_r, weights_r = roots_legendre(radial_order)
    legendre_phi, weights_phi = roots_legendre(angular_order)
    angles = [-np.pi, np.pi]
    cuts_by_ring = []
    for v in amplitudes:
        p = np.array([1/3+v,1/3-v/2,1/3-v/2])
        cuts = 2*np.pi*np.array([-p[0]/2,p[0]/2,p[0]/2+p[1]])
        cuts_by_ring.append(cuts)
        angles += list((cuts+np.pi)%(2*np.pi)-np.pi)
    angles = sorted(set(angles))
    ang_grid = []
    ang_weights = []
    for lo,hi in zip(angles,angles[1:]):
        if hi-lo>1e-12:
            ang_grid.extend((lo+hi)/2+legendre_phi*(hi-lo)/2)
            ang_weights.extend(weights_phi*(hi-lo)/2)
    points, weights, labels = [], [], []
    for k,(lo,hi) in enumerate(zip(endpoints,endpoints[1:])):
        radii = (lo+hi)/2+legendre_r*(hi-lo)/2
        radial_weights = weights_r*(hi-lo)/2*radii
        relative = (np.array(ang_grid)-cuts_by_ring[k][0])%(2*np.pi)
        labels_phi = ((relative >= cuts_by_ring[k][1]-cuts_by_ring[k][0]).astype(int)
                      +(relative >= cuts_by_ring[k][2]-cuts_by_ring[k][0]).astype(int))
        for radius,weight in zip(radii,radial_weights):
            for phi,thetaw,label in zip(ang_grid,ang_weights,labels_phi):
                points.append([radius*np.cos(phi),radius*np.sin(phi)])
                weights.append(weight*thetaw)
                labels.append(label)
    return np.array(points), np.array(weights), np.array(labels)


def compare(amplitudes, latent):
    r=.905
    x, weights, labels = geometry(amplitudes)
    dist2 = ((x-np.sqrt(r)*np.array(latent))**2).sum(axis=1)
    masses = weights*np.exp(-dist2/(2*(1-r)))/(2*np.pi*(1-r))
    masses = masses/masses.sum()
    keep = masses > 1e-8
    x,masses,labels=x[keep],masses[keep],labels[keep]
    a=(x*x).sum(axis=1)
    n=len(masses)
    alloc=np.eye(3)[labels]*masses[:,None]
    v=alloc.sum(axis=0)
    u=alloc.T@a
    s=alloc.T@(a*a)
    value=2*(v@s-u@u)
    lowers=[]
    for index,features in enumerate([np.stack([np.ones(n),a]),
                                    np.stack([np.ones(n),a,x[:,0],x[:,1]])]):
        if index == 1 and not any(amplitudes):
            # The known vector data expose the simplex on every grid node.
            lowers.append(value)
            continue
        k=len(features)
        A=lil_matrix((n+2*k,3*n))
        for j in range(3):
            A[np.arange(n),np.arange(j*n,(j+1)*n)]=1
            if j<2:
                A[n+j*k:n+(j+1)*k,j*n:(j+1)*n]=features*masses
        targets=(alloc.T@features.T)[:2].ravel()
        result=linprog(np.outer(v,masses*a*a).ravel(),A_eq=A.tocsr(),
                       b_eq=np.r_[np.ones(n),targets],bounds=(0,None),method="highs",
                       options={"primal_feasibility_tolerance":1e-8})
        lowers.append(2*(result.fun-u@u) if result.success else None)
        if not result.success: print(result.status, result.message)
    print(amplitudes, latent, "exact sampled", value, "radial", lowers[0], "vector", lowers[1])


def integrated_identity(amplitudes):
    r = .905
    d = 1-r*r
    sigma_sq = 1-r
    x, weights, labels = geometry(amplitudes, radial_order=62, angular_order=30)
    a = (x*x).sum(axis=1)
    latent_nodes, latent_weights = roots_hermitenorm(96)
    latent_weights /= np.sqrt(2*np.pi)
    # Integrate all moments of each label against identical posterior atoms.
    features = np.column_stack((np.ones(len(x)), a, a*a, x, a[:, None]*x,
                                x[:, 0]**2, x[:, 0]*x[:, 1], x[:, 1]**2))
    features = (np.eye(3)[labels, :, None]*features[:, None, :]).reshape(len(x), -1)
    accum = np.zeros(11)
    for i, z1 in enumerate(latent_nodes):
        z = np.column_stack((np.full(len(latent_nodes), z1), latent_nodes))
        mu = np.sqrt(r)*z
        dist_sq = ((x[None, :, :]-mu[:, None, :])**2).sum(axis=2)
        conditional = np.exp(-dist_sq/(2*sigma_sq))*weights[None, :] / (2*np.pi*sigma_sq)
        moments = (conditional@features).reshape(-1, 3, 10)
        v, u, s = [moments[:, :, j] for j in range(3)]
        p = moments[:, :, 3:5]
        third = moments[:, :, 5:7]
        K = moments[:, :, 7:10].copy()
        K[:, :, 1] *= np.sqrt(2)
        dv = (np.sqrt(r)/sigma_sq)*(p-mu[:, None, :]*v[:, :, None])
        z_dv = (z[:, None, :]*dv).sum(axis=2)
        z_sq = (z*z).sum(axis=1)[:, None]
        Lv = z[:, 0, None]*dv[:, :, 1]-z[:, 1, None]*dv[:, :, 0]
        H = 2*(v*s-u*u).sum(axis=1)
        H_jet = (2*d/r)*((z_sq*v-2*v-2*z_dv)*u).sum(axis=1)
        J = 2*(p*third).sum(axis=(1, 2))
        J_jet = 2*(u*((1+r)*z_sq*v+(d/r)*z_dv-u)).sum(axis=1)
        P = H+2*(u*u).sum(axis=1)+2*(K*K).sum(axis=(1, 2))-2*J
        stability = (v*v).sum(axis=1)
        combined_radial = 2*(v*u).sum(axis=1)
        dot = (p*p).sum(axis=(1, 2))
        slope = (2*r*d*stability+(1+r*r)*dot-r*combined_radial)/d**2
        dilation = 4*stability-(combined_radial-2*r*dot)/d
        volume = ((2*r*r/d)*stability+r*(4*r*r-3)*slope
                  -(r*r*(2*r*r-1)/d)*dilation
                  +r*J/(2*(1+r)**2)-r*r*P/(2*d*d))
        volume_jet = (4*stability-dilation-(Lv*Lv).sum(axis=1)
                      +(u*(r*r*z_sq*v/sigma_sq**2
                           +(1+r)*z_dv/sigma_sq
                           +2*(2*r-1)*v/sigma_sq)).sum(axis=1)
                      -r*(u*u).sum(axis=1)/sigma_sq**2)
        accum += latent_weights[i]*(np.stack(
            (H,H_jet,J,J_jet,P,stability,slope,dilation,volume,volume_jet,v.sum(axis=1)),
            axis=1).T@latent_weights)
    H, H_jet, J, J_jet, _, S, _, _, volume, volume_jet, mass = accum
    print(amplitudes, "integrated mass", mass, "stability", S,
          "H direct and jet", H,H_jet, "J direct and jet", J,J_jet,
          "dilation direct and jet",volume,volume_jet)


for latent in ([1.,0.],[.9,.45]):
    for amplitudes in ([0.,0.,0.],[.01,-.005,-.005],[.15,-.075,-.075]):
        compare(amplitudes,latent)
for amplitudes in ([0.,0.,0.],[.15,-.075,-.075]):
    integrated_identity(amplitudes)
