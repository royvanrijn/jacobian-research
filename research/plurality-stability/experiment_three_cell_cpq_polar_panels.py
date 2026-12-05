'''Floating-point CPQ diagnostic on six angular panels and two radial bins.'''
import argparse
from itertools import combinations, permutations
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import beta, gamma, gammainc, gammaincc

RHO = 181/200
N = 12
REFERENCE = np.tile(np.repeat(np.arange(3), 2), 2)

def quadrature(lo, hi, n):
    z, w = leggauss(n)
    return (lo+hi)/2+(hi-lo)*z/2, (hi-lo)*w/2

def tables(n_r, n_a, radius, mass):
    r = RHO
    d = 1-r*r
    t, wt = quadrature(0, np.pi/3, n_a)
    wp = wt[:, None]*wt[None, :]/(2*np.pi)**2
    table = np.empty((2,2,6,21))
    cut = np.sqrt(-2*np.log1p(-mass))
    radial = [quadrature(0, cut, n_r), quadrature(cut, radius, n_r)]
    for i, (sx, wx) in enumerate(radial):
        for j, (sy, wy) in enumerate(radial):
            a=sx[:,None,None,None]**2
            b=sy[None,:,None,None]**2
            ab=np.sqrt(a*b)
            wxwy=(wx*sx)[:,None,None,None]*(wy*sy)[None,:,None,None]
            for k in range(6):
                theta = t[:,None]-t[None,:]-np.pi*k/3
                c=ab*np.cos(theta)
                density=wxwy*wp/d*np.exp(-(a+b-2*r*c)/(2*d))
                slope=2*r/d+((1+r*r)*c-r*(a+b))/d**2
                square=(a-c)**2+(b-c)**2
                table[i,j,k]=[
                    density.sum(),
                    (density*slope).sum(),
                    (density*(a+b)*c).sum(),
                    (density*square).sum(),
                    (density*(4-(a+b-2*r*c)/d)).sum(),
                    (density*square*2*np.cos(t[:,None])).sum(),
                    (density*square*2*np.sin(t[:,None])).sum(),
                    (density*2*np.cos(t[:,None])).sum(),
                    (density*2*np.sin(t[:,None])).sum(),
                    (density*(a-c)).sum(),
                    (density*(a-c)*2*np.cos(t[:,None])).sum(),
                    (density*(a-c)*2*np.sin(t[:,None])).sum(),
                    (density*(b-c)).sum(),
                    (density*(b-c)*2*np.cos(t[:,None])).sum(),
                    (density*(b-c)*2*np.sin(t[:,None])).sum(),
                    (density*a).sum(),
                    (density*a*2*np.cos(t[:,None])).sum(),
                    (density*a*2*np.sin(t[:,None])).sum(),
                    (density*a**(2/3)).sum(),
                    (density*a**(2/3)*2*np.cos(t[:,None])).sum(),
                    (density*a**(2/3)*2*np.sin(t[:,None])).sum(),
                ]
    l=np.arange(N)
    whole=table[l[:,None]//6,l[None,:]//6,(l[None,:]-l[:,None])%6]
    return np.moveaxis(whole, -1, 0)

def all_balanced():
    labels=[]
    for a in combinations(range(N),4):
        remaining=tuple(j for j in range(N) if j not in a)
        for b in combinations(remaining,4):
            q=np.full(N,2,dtype=np.int8); q[[*a]]=0; q[[*b]]=1
            labels.append(q)
    return np.array(labels)

def energies(z,k):
    return np.einsum('bci,cd,bdi->b',z,k,z,optimize=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--radial',type=int,default=32)
    parser.add_argument('--angular',type=int,default=20)
    parser.add_argument('--radius',type=float,default=9.)
    parser.add_argument('--mass',type=float,default=.5)
    options=parser.parse_args()
    mass=options.mass
    assert 0 < mass < 1
    kernels=tables(options.radial,options.angular,options.radius,mass)
    k, slope, j, sq, dil, cs, sn, cos_agreement, sin_agreement, *row_moments=kernels
    k=(k+k.T)/2
    labels=all_balanced()
    if mass!=.5:
        labels=labels[np.all(np.eye(3)[labels[:,:6]].sum(axis=1)==2,axis=1)]
    weight=np.repeat([mass/6,(1-mass)/6],6)
    z=np.eye(3)[labels]
    ref=np.eye(3)[REFERENCE]
    ref_idx=np.where(np.all(labels==REFERENCE,axis=1))[0][0]
    s=energies(z,k); ds=energies(z,slope); j_values=energies(z,j)
    p=energies(z,sq); b=energies(z,dil)
    # Choose the least mismatch among panel-boundary poses and label permutations.
    alignments=np.array(list(permutations(range(3))))[:,REFERENCE]
    alignments=np.unique(np.vstack([np.roll(a.reshape(2,6),shift,axis=1).ravel()
                                   for a in alignments for shift in range(6)]),axis=0)
    errors=np.sum((labels[:,None,:]!=alignments[None,:,:])*weight,axis=2)
    delta=errors.min(axis=1)
    # Keep one best alignment for ties. Hcal uses this reference angular score at X.
    t_choice=alignments[errors.argmin(axis=1)]
    # The reference angular grid is a rotation and a label permutation of REFERENCE.
    # Derive the sector bisector of each label from its two labeled panel centers.
    panel_angle=np.tile((np.arange(6)+.5)*np.pi/3,2)
    fixed=np.eye(3)[t_choice]
    center=np.angle(np.einsum('bci,c->bi',fixed,np.exp(1j*panel_angle)))
    angle=np.tile(np.arange(6)*np.pi/3,2)[None,:,None]-center[:,None,:]
    cosine=np.cos(angle)
    sine=np.sin(angle)
    f_minus_t=z-fixed
    row=np.einsum('cd,bdi->bci',sq,z)
    row_cos=np.einsum('cd,bdi->bci',cs,z)
    row_sin=np.einsum('cd,bdi->bci',sn,z)
    tilted=np.sum(fixed*row+f_minus_t*(cosine*row_cos-sine*row_sin),axis=(1,2))
    w_mean=2*np.sinc(1/6)*np.cos(panel_angle[None,:,None]-center[:,None,:])
    angular_regret=np.sum((1-w_mean)*(z*(1-fixed))*weight[None,:,None],axis=(1,2))
    r=RHO; d=1-r*r
    h=-r*r*(2*r*r-1)/d*b+r/(2*(1+r)**2)*(j_values-j_values[ref_idx])-r*r/(2*d*d)*(tilted-p[ref_idx])
    tau=ds[ref_idx]-ds
    value_defect=s[ref_idx]-s
    # The winner-floor bound is applied as a benchmark. These shapes need not be stationary.
    gap_after_penalty=h-r*(4*r*r-3)*tau-r*r/100*angular_regret
    exact_penalty=r*r/(2*d*d)*(p-tilted)
    def transfer_integral(ordinary, cosine_weighted, sine_weighted):
        plain_row = np.einsum('cd,bdi->bci',ordinary,z)
        cos_row = np.einsum('cd,bdi->bci',cosine_weighted,z)
        sin_row = np.einsum('cd,bdi->bci',sine_weighted,z)
        return f_minus_t*(plain_row-cosine*cos_row+sine*sin_row)
    row_mass=transfer_integral(k,cos_agreement,sin_agreement)
    pair_first=transfer_integral(*row_moments[:3])
    pair_second=transfer_integral(*row_moments[3:6])
    perspective=np.divide(pair_first**2+pair_second**2,row_mass,
                          out=np.zeros_like(row_mass),where=row_mass>1e-14)
    jet_penalty=r*r/(2*d*d)*perspective.sum(axis=(1,2))
    cut_time=-np.log1p(-mass)
    mean_t=np.repeat([(mass-(1-mass)*cut_time)/mass,1+cut_time],6)
    angular_mass=f_minus_t*(1-w_mean)*weight[None,:,None]
    radial_row=transfer_integral(*row_moments[6:9])
    weighted_row=row_mass/3+np.pi/(6*d)*radial_row
    norm_mass=angular_mass*(1/3+np.pi/(3*d)*mean_t[:,None])
    variance=np.divide(weighted_row**3,norm_mass**2,
                       out=np.zeros_like(row_mass),where=norm_mass>1e-14)
    cap=np.sqrt(2)/np.pi*beta(1/2,5/4)
    joint_scale=(3/7)*cap**(-4/3)*d**(-2/3)
    mean_a_two_thirds=np.repeat(2**(2/3)*gamma(5/3)*np.array([
        gammainc(5/3,cut_time)/mass,gammaincc(5/3,cut_time)/(1-mass)]),6)
    joint_weighted_row=joint_scale*transfer_integral(*row_moments[9:12])
    joint_norm_mass=joint_scale*angular_mass*mean_a_two_thirds[:,None]
    joint_variance=np.divide(np.maximum(joint_weighted_row,0)**(7/3),joint_norm_mass**(4/3),
                             out=np.zeros_like(row_mass),where=joint_norm_mass>1e-14)
    variance_penalty=r*r/2*variance.sum(axis=(1,2))
    joint_delta=r*r/2*np.maximum(joint_variance-variance,0).sum(axis=(1,2))
    lower=jet_penalty+variance_penalty+joint_delta
    assert np.min(exact_penalty-lower)>-1e-7
    non_ref=delta>0
    q=np.argmin(np.where(non_ref,value_defect,np.inf))
    print("Closest candidate: value deficit, jet, variance, extra joint, combined, full:",
          [v[q] for v in (value_defect,jet_penalty,variance_penalty,joint_delta,lower,exact_penalty)])
    eligible=non_ref&(tau >= -1e-8)
    if np.any(eligible):
        q=np.argmin(np.where(eligible,value_defect,np.inf))
        print("Closest one-sided-slope candidate: value deficit, jet, variance, extra joint, combined, full:",
              [v[q] for v in (value_defect,jet_penalty,variance_penalty,joint_delta,lower,exact_penalty)])
    mask=exact_penalty>1e-10
    print("Ratios vs exact, jet median, extra separate median, extra joint median, combined median:",
          [np.median(v[mask]/exact_penalty[mask]) for v in (jet_penalty,variance_penalty,joint_delta,lower)])

    # All symmetry and calibration statistics use the same common ordinary labeling.
    # A finite competitor permutes the same labels inside a physical rotation orbit;
    # every such map preserves Gaussian measure exactly.
    key0=np.array([3**i for i in range(N)])
    search=np.zeros((3**N,),dtype=np.int32); search[labels@key0]=np.arange(len(labels))
    orbit_max_gain=np.zeros(len(labels))
    pair_max_gain=np.zeros(len(labels))
    for a,c in combinations(range(N),2):
        if a//6!=c//6 and mass!=.5:
            continue
        changed=labels.copy(); changed[:,a],changed[:,c]=labels[:,c],labels[:,a]
        gain=s[search[changed@key0]]-s
        np.maximum(pair_max_gain,gain,out=pair_max_gain)
        if a//6==c//6 and (a-c)%2==0:
            np.maximum(orbit_max_gain,gain,out=orbit_max_gain)
    for i in range(2):
        for offset in range(2):
            orbit=[6*i+offset+2*j for j in range(3)]
            for direction in [-1,1]:
                changed=labels.copy()
                changed[:,orbit]=np.roll(labels[:,orbit],direction,axis=1)
                np.maximum(orbit_max_gain,s[search[changed@key0]]-s,out=orbit_max_gain)
    eligible=(delta>0)&(tau>=-1e-8)
    print(f'grid {options.radial} x {options.angular} radius {options.radius}, inner mass {mass}; {len(labels)} assignments')
    print(f'reference S={s[ref_idx]:.12f}, slope={ds[ref_idx]:.12f}, dilation={b[ref_idx]:.3g}')
    print(f'candidate counts nonreference={(delta>0).sum()} nonreference slope-eligible={eligible.sum()}')
    for threshold in [0,1e-6,1e-5,1e-4,.001,.005,.01,.025,.1]:
        subset=eligible&(value_defect<=threshold+1e-8)
        remaining=subset&(gap_after_penalty>2.5e-8)
        orbit_survivor=remaining&(orbit_max_gain<1e-8)
        pair_survivor=remaining&(pair_max_gain<1e-8)
        print(f'value tolerance {threshold:g}: {subset.sum()} slope-eligible; {remaining.sum()} above CPQ cap; '
              f'{orbit_survivor.sum()} pass physical permutations, {pair_survivor.sum()} pass all transpositions')
        if np.any(orbit_survivor):
            q=np.argmax(np.where(orbit_survivor,gap_after_penalty,-np.inf))
            print(f'    worst {labels[q].tolist()} CPQ={gap_after_penalty[q]:.8f} value_deficit={value_defect[q]:.8f} '
                  f'delta={delta[q]:.4f} actual slope deficit={tau[q]:.8f} orbit_gain={orbit_max_gain[q]:.3g} '
                  f'pair_gain={pair_max_gain[q]:.8f}, exact weighted regret={exact_penalty[q]:.8f}, '
                  f'joint row-moment penalty={jet_penalty[q]:.8f}')
    q=np.argmin(np.where(delta>0,value_defect,np.inf))
    print(f'closest nonreference deficit {value_defect[q]:.10f}')
    print(f'max exact-competitor gain over any assignment {np.max(pair_max_gain):.9f}')

if __name__=='__main__':
    main()
