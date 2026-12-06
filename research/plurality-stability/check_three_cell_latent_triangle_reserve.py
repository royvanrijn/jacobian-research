'''Directed constants for short latent-angle groups in (LTE).'''
from flint import arb, ctx


def main():
    ctx.prec = 128
    for lower_R, lower_k, upper_k, sigma2, a, cutoff, gaps, denominator in (
        (".847", ".83", "1.142", ".02", "1", ".414", (".30", ".20", ".06"), 48),
        (".924", ".91", "1.08", ".005", "2", "1.81", (".70", ".41", ".13"), 10),
    ):
        lower_R, lower_k, upper_k, sigma2, a, cutoff = map(
            arb, (lower_R, lower_k, upper_k, sigma2, a, cutoff),
        )
        sigma = sigma2.sqrt()
        floor = (1-sigma2).sqrt()-sigma
        assert floor > lower_R
        assert (1-sigma2).sqrt()*floor > lower_k
        assert 1+sigma < upper_k
        assert lower_k*(a*a/2-a**4*sigma2/24) > cutoff
        for j, g in enumerate(gaps, 1):
            assert (-upper_k*a*a*(arb(j)/4)**2/2).exp()-(-cutoff).exp() > arb(g)
        gain = lower_R*(-arb(1)/2).exp()*a/(4*arb.pi())*sum(map(arb,gaps))
        assert gain > arb(1)/denominator
        assert a*sigma/(2*arb.pi()) < arb(".025")
        print("short-mass coefficient exceeds",gain.lower().str(12),flush=True)


if __name__ == "__main__":
    main()
