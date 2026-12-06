"""Directed compact-core width comparisons on the D900 band."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from math import comb, factorial
from flint import arb, arb_mat, arb_poly, ctx
from check_three_cell_sharp_aligned_pair import assoc_to_radial, lower_rows
from check_three_cell_radial_support_pressure import enclose, moments
from check_three_cell_radial_angular_prices import positive_pivots

ZERO=arb(0)
AP=100
ANGLE=92
N=154
END=Q(4)

def poly_moments(n,shape):
    exact=[]
    pi=arb.pi()
    for m in range(n+1):
        p=arb(0)
        for low,high,c0,c1 in shape:
            if m==0:
                p+=enclose(c0*(high-low)+c1*(high*high-low*low)/2)
                continue
            def primitive(t):
                x=enclose(t)
                pp=enclose(t*m)*pi
                return (enclose(c0+c1*t)*pp.sin()+enclose(c1)*pp.cos()/(m*pi))/(m*pi)
            p+=primitive(high)-primitive(low)
        exact.append(p)
    return [sum((comb(j,k)*exact[abs(j-2*k)] for k in range(j+1)),arb(0))/2**j for j in range(n+1)]

def coefficients(rate,delta):
    r=enclose(rate)
    d=1-r*r
    power=2*r/d
    cd=(2*arb.pi()*enclose(delta)).cos()
    cm=((Q(2,3)-2*delta).numerator*arb.pi()/(Q(2,3)-2*delta).denominator).cos()
    old_q=poly_moments(N,[(Q(0),Q(2,3),Q(1),Q(1,2)),(Q(2,3),Q(1),Q(4),Q(-4))])
    old_l=poly_moments(N,[(Q(0),Q(2,3),Q(1),Q(-5,2)),(Q(2,3),Q(1),Q(-2),Q(2))])
    qq=[ZERO]+[(cd**j/2+cm**j/2-old_q[j])*power**j/(d*factorial(j)) for j in range(1,N+1)]
    dd=[ZERO]+[(cd**j/2-cm**j/2-old_l[j])*power**j/(d*factorial(j)) for j in range(1,N+1)]
    assert all(v>0 for v in dd[1:]+qq[1:])
    a=power*enclose(END)
    peak=(2*r*enclose(END)/(1+r)).exp()/d
    tail_bound=4*peak*a**(N+1)/factorial(N+1)
    assert tail_bound < enclose(Q("1e-8"))
    return qq,dd,(r*r/d),tail_bound

def rows_at(r,kappa,dd,drop,mesh):
    iv=moments(1+kappa,arb(0),enclose(END).sqrt(),N+1)
    diag=arb_poly([dd[j]*iv[j+1] for j in range(N+1)])
    origin=arb_poly([dd[j]*iv[j+1] for j in range(1,N+1)])
    grid=sorted(set(Q(j*j,mesh*mesh) for j in range(2*mesh+1)))
    derivatives=(diag.derivative(),origin.derivative())
    ix=0
    for left,right,row,near in lower_rows(r,1):
        cap=1 if right is None or right>=1 else right
        assert row > enclose(Q(69,100)) * (arb(1) if near else enclose(cap).sqrt())
        if left>=END:
            yield enclose(left).sqrt(),None if right is None else enclose(right).sqrt(),(1-drop)*row,near,False
            continue
        mid=min(END,right)
        knots=[left]
        while ix<len(grid) and grid[ix]<=left:
            ix+=1
        while ix<len(grid) and grid[ix]<mid:
            knots.append(grid[ix])
            ix+=1
        knots.append(mid)
        for a,b in zip(knots,knots[1:]):
            x,y=enclose(a).sqrt(),enclose(b).sqrt()
            pp=origin if near else diag
            if a==0:
                l=pp(arb(0))*(-kappa*y*y).exp()
            else:
                center=(x+y)/2
                val=pp(center)
                slope=center*derivatives[int(near)](center)/val
                assert val>0 and slope>=0
                low_left=val*((x/center).log()*slope.upper()-kappa*x*x).exp()
                low_right=val*((y/center).log()*slope.lower()-kappa*y*y).exp()
                l=min(low_left.lower(),low_right.lower())
            den=((1-drop)*row+l).lower()
            assert den>0
            yield x,y,den,near,True
        if right>END:
            yield enclose(END).sqrt(),enclose(right).sqrt(),(1-drop)*row,near,False

def joint_gram(rate,rows,kappa,alpha,centered):
    out=[arb(0) for _ in range(4*AP+1)]
    cross=[arb(0) for _ in range(2*AP+N+1)]
    compact=[arb(0) for _ in range(2*N+1)]
    tilted=[arb(0) for _ in range(2*AP+1)]
    tilted_norm=[arb(0)]
    for left,right,row,near,inside in rows:
        shift=int(not near)
        def merge(array,exponent):
            mm=moments(exponent,left,right,len(array)-1+shift)
            inverse=1/row
            for j in range(len(array)):
                array[j]+=mm[j+shift]*inverse
        merge(out,1-alpha)
        if centered:
            merge(tilted,1-alpha+kappa)
            merge(tilted_norm,1-alpha+2*kappa)
        if inside:
            merge(cross,1-alpha+kappa)
            merge(compact,1-alpha+2*kappa)
    r=enclose(rate)
    B=2*AP+1
    basis=arb_mat(B,B)
    for j in range(AP+1):
        for k in range(j+1):
            basis[j,2*k]=r**j*((-1)**k*comb(j,k))/factorial(k)
    for j in range(AP):
        for k in range(j+1):
            basis[AP+1+j,2*k+1]=r**j*r.sqrt()*((-1)**k*comb(j+1,k+1))/factorial(k)
    A=basis*arb_mat([[out[i+j] for j in range(B)] for i in range(B)])*basis.transpose()
    cross_ab=basis*arb_mat([[cross[i+j] for j in range(1,N+1)] for i in range(B)])
    C=arb_mat([[compact[i+j] for j in range(1,N+1)] for i in range(1,N+1)])
    if not centered:
        return arb_mat([[A[i,j] if i<B and j<B else
                         cross_ab[i,j-B] if i<B else
                         cross_ab[j,i-B] if j<B else C[i-B,j-B]
                         for j in range(B+N)] for i in range(B+N)])
    tilt = basis*arb_mat([[v] for v in tilted])
    upper = arb_mat(B+N+1,B+N+1)
    for i in range(B):
        for j in range(B):
            upper[i,j] = A[i,j]
        for j in range(N):
            upper[i,B+j] = upper[B+j,i] = cross_ab[i,j]
        upper[i,B+N]=upper[B+N,i]=tilt[i,0]
    for i in range(N):
        for j in range(N):
            upper[B+i,B+j] = C[i,j]
        upper[B+i,B+N]=upper[B+N,B+i]=compact[i+1]
    upper[B+N,B+N]=tilted_norm[0]
    return upper


def cholesky(a):
    rows=a.nrows()
    c=arb_mat(rows,rows)
    for i in range(rows):
        p=a[i,i]-sum((c[i,k]**2 for k in range(i)),arb(0))
        assert p>0, (i,p)
        c[i,i]=p.sqrt()
        for j in range(i+1,rows):
            c[j,i]=(a[j,i]-sum((c[j,k]*c[i,k] for k in range(i)),arb(0)))/c[i,i]
    return c.transpose()

def angular_blocks(rate,centered):
    r=enclose(rate)
    terms={0:[],1:[]}
    for m in range(1,ANGLE+1):
        odd=m%2
        w=8*odd-Q(27,4)*(m%3!=0)
        if not w:
            continue
        assert (w>0)==bool(odd)
        for p in range(max(0,(2*AP-m)//2+1)):
            ss=assoc_to_radial(m,p)
            h=m//2
            weight=enclose(Q(factorial(p),factorial(p+m))*2*abs(w)).sqrt()/(arb.pi()*m)
            row=[weight*r**(p+h-j)*val for j,val in enumerate(ss)]
            size=AP+1-odd
            row+=[arb(0)]*(size-len(row))
            terms[odd].append(row)
    matrices=[arb_mat(terms[j]) for j in (0,1)]
    neg,pos=[a.transpose()*a for a in matrices]
    neg[0,0]+=1 if centered else 64
    return cholesky(neg),cholesky(pos)

def verify(rate,upper,mesh,prec,centered):
    delta = Q(".008") if centered else Q(".01")
    ctx.prec=prec
    assert Q(".8919")<rate<=upper<=Q(".920") and upper-rate<=Q(".0005")
    qq,dd,k,small=coefficients(rate,delta)
    r=enclose(rate)
    u=enclose(upper)
    k_upper=u*u/(1-u*u)
    alpha=(1-k/k_upper).upper()
    if rate==upper:
        alpha=arb(0)
    assert 0<=alpha<enclose(Q(".008"))
    dlow,dhigh=1-r*r,1-u*u
    if centered:
        assert 320*dlow/dhigh < 324
    else:
        assert 64*dlow/dhigh < 65
    # In transformed coordinates, the damping is unchanged.
    # The positive compact lower-row coefficients only lose (r/u)^j.
    diag=[dd[j]*(r/u)**j for j in range(len(dd))]
    drop = Q(".006") if centered else Q(".013")
    rows=tuple(rows_at(rate,k,diag,enclose(drop),mesh))
    G=joint_gram(rate,rows,k,alpha,centered)
    print("Gram", rate,upper,len(rows),flush=True)
    Uneg,Uodd=angular_blocks(rate,centered)
    B=2*AP+1
    npos, nneg = B+N+int(centered), AP+1+int(centered)
    Up=arb_mat(npos,npos)
    Un=arb_mat(nneg,npos)
    for i in range(AP+1):
        Up[i,i]=arb(1)
        for j in range(AP+1):
            Un[i,j]=Uneg[i,j]
    for i in range(AP):
        for j in range(AP):
            Up[AP+1+i,AP+1+j]=Uodd[i,j]
    for j in range(1,N+1):
        Up[B+j-1,B+j-1]=qq[j].sqrt()
    if centered:
        # The boundary correction minus 319 m^2, with m = integral f
        # and v = integral exp(-k t)f. An extra -m^2 is in Uneg.
        p=(319-1/dlow).sqrt()
        Up[B+N,B+N]=1/(dlow*p)
        Un[AP+1,0]=p
        Un[AP+1,B+N]=1/(dlow*p)
    # Bound the positive omitted AP energies by the h-rate radial block.
    h=enclose(Q(".975"))
    dh=1-h*h
    p=arb(1)/2
    M=1-(p+alpha)*dh
    assert (p+alpha)*h*h/M <= p
    schur=((1+(arb.pi()*M/dh).sqrt())/(enclose(Q(69,100))*M)).upper()
    geom=r/h
    first=ANGLE+1
    assert first%2==1
    tail_upper=schur*(geom**(2*AP+2)+2*geom**(2*AP+1)
                  +16*geom**first/(arb.pi()**2*first**2*(1-geom*geom)))
    assert tail_upper+100*small < enclose(Q(".001")), (rate,upper,tail_upper)
    neg=Un*G*Un.transpose()
    pos=Up*G*Up.transpose()
    mixed=Up*G*Un.transpose()
    for i in range(nneg):
        neg[i,i]+=1
    positive_pivots(neg)
    test=mixed*neg.inv()*mixed.transpose()-pos
    for i in range(npos):
        test[i,i]+=1
    print("minimum pivot",rate,positive_pivots(test).lower().str(12),flush=True)

def effective_constants(centered):
    ctx.prec=256
    for rate in map(Q,(".892",".920")):
        for left,right,row,near in lower_rows(rate,1):
            if rate==Q(".892"):
                cap=1 if right is None or right>=1 else right
                assert row > enclose(Q(69,100))*(arb(1) if near else enclose(cap).sqrt())
            else:
                cap=min(1,left)
                assert row < enclose(Q(13,10))*(arb(1) if near else enclose(cap).sqrt())
    for _,right,row,near in lower_rows(Q(".892"),4):
        cap=1 if right is None or right>=1 else right
        assert row > enclose(Q(3,4))*(arb(1) if near else enclose(cap).sqrt())
    d=enclose(Q(".15"))
    assert Q(".92")**2 < 1-Q(".15")
    assert (1+enclose(Q(".892"))**2)/(1-enclose(Q(".892"))**2)>7
    assert enclose(Q(3,2))*arb(4).exp()/d*(2*enclose(Q(".92"))/d)*enclose(Q(200,69))**2<60000
    if centered:
        delta=Q(1,125)
        energy=Q("1e-14")
        eta=Q("6e-4")
        wmin=enclose(Q(".69"))
        assert enclose(Q(".92")**2)/(1-enclose(Q(".92")**2)) < 6
        rank_two=2/d**2*(1+arb.pi().sqrt())/wmin*6/wmin**2
        near_moment=2*(enclose(Q(5,64))*(arb.pi()/7).sqrt()+enclose(Q(11,16))/7+
                       enclose(Q(7,4))*arb.pi().sqrt()/(2*arb(7)**(arb(3)/2))+enclose(Q(1,49)))
        assert near_moment < enclose(Q(3,5))
        angular_near=2/d**2*(2*enclose(Q(".92"))/d)**2 * near_moment*enclose(Q(1,16)).exp()/wmin**3
        assert (16*enclose(Q(1,16)).exp()<arb(4).exp())
        angular_far=2/d**2*2*(3*(arb.pi()/7).sqrt()+enclose(Q(1,7)))*arb(4).exp()/wmin**3
        assert max(angular_near.upper(),angular_far.upper())+rank_two<80000
        norm2=enclose(80000*energy/delta**2)
        mass=enclose((2*eta+energy/(Q(".69")*delta**2*eta**2))/Q(".69"))
        assert enclose(Q(".005")-Q(".002")-120000*energy/delta**2)>enclose(Q(".002"))
        assert 1-norm2.sqrt()-324*mass-norm2/enclose(Q(".002"))>enclose(Q(".002"))
        radius=Q("1e-8")
        assert Q(".039")*Q(15,26)-2*radius**2/energy>Q(1,500)
    else:
        assert (arb.pi()/7).sqrt()<enclose(Q(".7"))
        assert 2*enclose(Q(1,7))<enclose(Q(".3"))
        assert enclose(Q(16,9))*enclose(Q("1.7"))/(d*enclose(Q(69,100)))**2<290
        delta=Q(".01")
        energy=Q("1e-22")
        eta=Q("2e-6")
        J=enclose(2*eta+eta**2)+2*arb(1).exp()*enclose(energy/(Q(69,100)*delta**2*eta**2))
        J+=3*arb(4).exp()*enclose(energy/(Q(69,100)*delta**2))
        N2=290*J
        assert enclose(Q(".011")-Q(".005")-120000*energy/delta**2)>enclose(Q(".005"))
        assert 1-N2.sqrt()-enclose(Q(6500,69))*J-N2/enclose(Q(".005"))>enclose(Q(".005"))
        radius=Q("1e-12")
        assert Q(".039")*Q(15,26)-2*radius**2/energy>Q(1,500)
    print("relative energy constants passed",flush=True)

def verify_job(job):
    return verify(*job)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--rate",default=".9195")
    p.add_argument("--upper",default=".920")
    p.add_argument("--origin-centered",action="store_true")
    p.add_argument("--mesh",type=int)
    p.add_argument("--precision",type=int,default=1000)
    p.add_argument("--band",action="store_true")
    p.add_argument("--jobs",type=int,default=1)
    a=p.parse_args()
    effective_constants(a.origin_centered)
    mesh = a.mesh if a.mesh is not None else (120 if a.origin_centered else 90)
    if not a.band:
        verify(Q(a.rate),Q(a.upper),mesh,a.precision,a.origin_centered)
    else:
        rates=[Q(".892")+i*Q(".0005") for i in range(57)]
        assert rates[-1]==Q(".920")
        jobs=[(lo,hi,mesh,a.precision,a.origin_centered) for lo,hi in zip(rates,rates[1:])]
        with ProcessPoolExecutor(max_workers=a.jobs) as pool:
            list(pool.map(verify_job,jobs))
        print("all 56 intervals certified",flush=True)
