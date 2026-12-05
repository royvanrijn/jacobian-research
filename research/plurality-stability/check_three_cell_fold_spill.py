
from flint import arb, ctx

ctx.prec=100

def trial(numer_r, denom_r, spill_n, spill_d, rad, target):
    lower,upper=arb(9)/10,arb(91)/100
    min_d,max_d=1-upper**2,1-lower**2
    R=arb(numer_r)/denom_r
    delta=arb(spill_n)/spill_d
    a=arb(rad[0])/rad[1]
    nu=(max_d/arb(1).exp()).sqrt()
    spill_limit=min_d**2*(-5*R**2/2).exp()/(48000*(R/2+nu))
    positive=1-delta/spill_limit
    assert positive>0
    assert R>upper*a and R<=arb(9)/2
    tail=delta*(-(R-upper*a)**2/(2*max_d)).exp()
    error=(144*8000*6*tail*(R**2).exp()/(positive*R*arb.pi()))**(arb(1)/3)
    distance=3*delta+(-R**2/2).exp()+error+(52000*delta).sqrt()
    ceiling=arb(1)/2500 if target=="basin" else arb(3)/100
    assert distance<ceiling
    print(target,"spill limit",spill_limit,"distance",distance)

if __name__=="__main__":
    trial(989,250,27,10**25,(1,1),"basin")
    trial(2664,1000,6,10**15,(3,4),"large defect")
