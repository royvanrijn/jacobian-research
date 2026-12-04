from io import BytesIO
from itertools import combinations, permutations
from pathlib import Path
import lzma
import numpy as np


def main():
    name=Path(__file__).with_name("three_cell_b12_panel_positive_witness.npz.xz")
    with np.load(BytesIO(lzma.decompress(name.read_bytes()))) as a:
        q=a['q']; U=a['U']; YB=a['YB']; G=a['G']; T=a['T']
        mass=a['mass']; K=a['K']; Kchi=a['Kchi']; L=a['Kloss']
        prices=a['prices']; gamma=a['pressure_var']
        alpha=a['probes']; obs=a['probe_panels']; Z=a['Z']
        n=len(mass)
        q3=q.reshape(n,3)
        tref=T.reshape(n,3)
        same=U.reshape(n,3,n,3).transpose(0,2,1,3).trace(axis1=2,axis2=3)
        row_conservation=np.max(np.abs(U.reshape(n*3,n,3).sum(axis=2)-q[:,None]))
        balance=np.max(np.abs(mass@q3-1/3))
        balance_product=np.max(np.abs(np.einsum('icj,c->ij',U.reshape(n*3,n,3),mass)-q[:,None]/3))
        one_hot=0.
        for j in range(n):
            sel=slice(j*3,j*3+3)
            one_hot=max(one_hot,np.max(np.abs(U[sel,sel]-np.diag(q3[j]))))
        price_slack=min(np.min(q-abs(YB@(prices[i]-prices[j]))) for i,j in combinations(range(3),2))
        price_variance=max((prices[i]-prices[j])@gamma@(prices[i]-prices[j]) for i,j in combinations(range(3),2))
        skew=G[0,1]-G[1,0]; tr=G[0,0]+G[1,1]
        localizer=(a['lam']*(tr@q)+a['radial_c']*(a['rad_m']@U@tr)
                  -sum(g@U@g for g in G.reshape(4,n*3)))
        Gmean=(G@q+ (G@q).T)/2
        conditions=(U@G.reshape(4,n*3).T).reshape((-1,2,2))
        condition_eigs=np.linalg.eigvalsh(conditions)
        bad=np.unravel_index(condition_eigs.argmin(),condition_eigs.shape)[0]
        case_sectors=12
        cases=[np.array(p)[((np.arange(n)%case_sectors+h)%case_sectors)//(case_sectors//3)]
               for h in range(case_sectors) for p in permutations(range(3))]
        D=min(1-mass@q3[np.arange(n),c] for c in cases)
        loss=np.sum((tref-q3)*(L@tref))
        interaction=np.sum(Kchi*same)-2*np.sum(q3*(Kchi@tref))+np.sum(tref*(Kchi@tref))
        unlifted=np.sum((q3-tref)*(Kchi@(q3-tref)))
        rows={}
        for name,ids,W in [('integrated',np.arange(n),K/mass[:,None]),('probes',obs,alpha)]:
            slack=[]
            for i,j in permutations(range(3),2):
                k=3*ids+i
                left=U[k[:,None],(3*np.arange(n)+i)[None,:]]
                right=U[k[:,None],(3*np.arange(n)+j)[None,:]]
                slack.append(np.min(np.sum(W*(left-right),axis=1)-YB[k,:]@(prices[i]-prices[j])))
            rows[name]=float(min(slack))
        tri=0.
        for j in range(n):
            for i,k in combinations([i for i in range(n) if i!=j],2):
                tri=max(tri,same[i,j]+same[j,k]-same[i,k]-1)
        swap=[]
        ring=[]
        grid=np.arange(n)
        for i,j in combinations(range(n),2):
            new=grid.copy()
            new[i],new[j]=j,i
            swap.append(np.sum((K-K[new[:,None],new[None,:]])*same))
        for ring_index in range(2):
            sl=slice(ring_index*case_sectors,(ring_index+1)*case_sectors)
            for shift in range(1,case_sectors):
                new=grid.copy()
                new[sl]=np.roll(new[sl],shift)
                ring.append(np.sum((K-K[new[:,None],new[None,:]])*same))
        results=dict(row_conservation=row_conservation,
             balance=balance,balance_product=balance_product,one_hot=one_hot,
             psd_min=float(np.linalg.eigvalsh(Z)[0]),
             q_min=float(q.min()),pair_min=float(U.min()),head_min=float(np.linalg.eigvalsh(Gmean)[0]),
             skew_square=float(skew@U@skew),localizer=float(localizer),
             price_slack=float(price_slack),price_variance_max=float(price_variance),
             mismatch=float(D),lifted_adverse=float(interaction-loss),
             unlifted_deficit=float(loss-unlifted),winner_min=rows,
             panel_swap_margin=float(min(swap)),ring_rotation_margin=float(min(ring)),
             min_condition=float(condition_eigs.min()),bad_condition=(int(bad//3),int(bad%3)),
             triangle_violation=float(tri))
        assert max(row_conservation,balance,balance_product,one_hot)<1e-12
        assert results['psd_min']>0 and results['q_min']>=0 and results['pair_min']>-1e-12
        assert np.linalg.eigvalsh(Gmean)[0]>0
        assert abs(skew@U@skew)<1e-12 and localizer>0
        assert price_slack>0 and price_variance<1
        assert D>.37 and interaction-loss>.0051
        assert min(rows.values())>.006
        assert min(swap)>.0037 and min(ring)>.0209
        assert condition_eigs.min()<-.02 and tri>.18
        for k,v in results.items():
            print(k,v)

if __name__=="__main__":
    main()
