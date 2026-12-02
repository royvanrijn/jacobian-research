"""Directed scalar margins used in the affine and torque estimates."""

import json

from flint import arb, ctx


def density(x):
    return (-x*x/2).exp()/(2*arb.pi()).sqrt()


def verify():
    ctx.prec = 128
    lower_scale = arb("0.9")
    assert (2/arb.pi()).sqrt()/lower_scale < 1
    assert arb(2).sqrt()/lower_scale**2 < 2
    assert arb(8).sqrt()/lower_scale**2 < 4

    radial = [arb(1), (arb.pi()/2).sqrt(), arb(2)]
    for k in range(3, 6):
        radial.append(k*radial[k-2])
    psi = [2*radial[j]+radial[j+2] for j in range(4)]
    assert psi[0] == 4
    assert psi[0]+psi[1] < 11
    assert psi[0]+2*psi[1]+psi[2] < 30
    assert psi[0]+3*psi[1]+3*psi[2]+psi[3] < arb(260)/3
    assert radial[2]+radial[3] < 6
    sqrt2 = arb(2).sqrt()
    assert 2*sqrt2*(sqrt2+arb(1)/2)*psi[2] < 66

    lip = arb("1e-6")
    depth, radius, obs = arb(20), arb(10**8), arb(5)
    noise = arb("1e-23")
    height = 2*radius*lip
    forcing = (1+lip**2).sqrt()*(noise/8+noise**2*(radius+height/2+arb(3)/4)
                                     +(depth+1)*(-depth**2/2).exp())
    energy = 2*density(arb(0))*lip**2/radius+8*forcing*lip*radius
    fit = (21*obs**3*energy/(density(arb(1)/2)*density(lip/2))).sqrt()
    assert fit < arb("1.4e-8")
    return {"graph_height_allowance": str(height), "derivative_forcing_upper_bound": str(forcing),
            "central_affine_height_error_upper_bound": str(fit)}


if __name__ == "__main__":
    print(json.dumps(verify(), sort_keys=True))
