from flint import arb, ctx

def check():
    ctx.prec=128
    pi=arb.pi()
    phi0=1/(2*pi).sqrt()
    def cdf(x):
        return (1+(x/arb(2).sqrt()).erf())/2
    a=arb(9)/10
    b=arb(91)/100
    sig_a=(1-a*a).sqrt()
    sig_b=(1-b*b).sqrt()
    pair_lip=2*phi0*b/sig_b
    H=arb(34)/10000
    D=arb(1)/2500
    z_mass=cdf(arb(1))-cdf(arb(1)/2)
    assert 2*z_mass*(cdf(H)-arb(1)/2)>D
    cuts=(2*arb(2).log()).sqrt()
    assert (1+H*H).sqrt()<cuts
    smallest_score_slope = (cdf(2*a*H/sig_a)-arb(1)/2)/(2*H)
    swap_slope = 2*b*phi0*H*H/sig_b**3
    assert smallest_score_slope > arb(82)/100
    assert swap_slope < arb(1)/1000

    subset_fraction=(-arb(1)/8).exp()-(-arb(1)/2).exp()
    lower_score=cdf(a/(4*sig_a))*(2*cdf(a/(4*sig_a))-1)
    panel_loss_over_D=subset_fraction*lower_score
    actual_loss_over_D=pair_lip*H/2
    assert panel_loss_over_D>arb(75)/1000
    assert panel_loss_over_D-actual_loss_over_D>arb(72)/1000
    assert (arb(19988)/10000)*(panel_loss_over_D-actual_loss_over_D)>arb(14)/100
    g_derivative=(a/sig_a)*phi0*(-(2*a*H/sig_a)**2/2).exp()
    assert g_derivative>arb(82)/100
    assert 2*b*phi0*H*H/(sig_b**3)<arb(1)/1000
    sqrt_head=arb(3).sqrt()/(2*(2*pi).sqrt())
    lam=arb(9)/(16*pi)
    gap_bound=sqrt_head*arb(3).sqrt()*H*D
    assert gap_bound<lam

    radial_mean=(pi/2).sqrt()
    tail=cuts*(-cuts*cuts/2).exp()+radial_mean*(cuts/arb(2).sqrt()).erfc()
    m0=2*(radial_mean-tail)
    m1=2*tail
    v=pi/6
    lost=1-(m0*m0+m1*m1)*(v.sin()/v)**2/4
    op=a*lost
    charge=arb(2)/3*op
    assert op>arb(13)/100 and charge>arb(88)/1000
    Hess=b*b/(sig_b*sig_b)*4*phi0*(-arb(1)/2).exp()
    assert pair_lip<arb(1752)/1000
    assert Hess<arb(467)/100
    print("B12 source pure-panel regret over D lower",panel_loss_over_D)
    print("actual strip regret over D upper",actual_loss_over_D)
    print("projection regret inflation over D lower",panel_loss_over_D-actual_loss_over_D)
    print("generic projection operator norm lower",op,"balanced charge",charge)
    print("score contrast Lipschitz bound",pair_lip,"score Hessian bound",Hess)

if __name__=="__main__":
    check()
