"""Directed scalar margins for the winner trace estimates. Run with python-flint."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
g, a, b = map(A, ("5e-14", "9e6", "17e6"))
cap, shrink, base = map(A, (".0018", ".56", 15500))
end = shrink*base


def phi(x):
    return f * (-A(x)**2/2).exp()


def trace():
    R = 27*b+1000
    assert R*g < A(".0004")
    assert (A("15.51")*g*R*(1+A(20)/2900)).exp()-1 < 16*g*R
    assert 4*pi*R**2*A(130-512).exp() < A("1e-100")
    assert 4*pi*R**2*A(-200).exp() < A("1e-40")
    assert (2*f*4*pi/3*(1+16*g*R)+A("1.6")*pi*g*R)/(1-16*g*R) < A("3.352")
    # Three-unit shells and accumulated shortfall
    tail = 2*pi*A("1.035")*(A(".002").exp()*A("-4.5").exp()/3+41*A(-100).exp())
    assert (A(".19")-tail)/A("1.035") > A(".15")
    assert 3000*2**18 > 27*b
    block = 2*(3*A("8.05")+9*A("8.54"))/A(".15")
    assert block < 1350
    loss = A(58000)
    assert 9000+2*18*block < loss
    # Three successive fillings
    assert A("4.21")*27-27+loss/b < A("4.9")*(18-A(350)*27/100000)
    def extra(q,T):
        return 80+(2*T+1)/(2*f)+120*g*q*q/(2*f)
    assert extra(27*b,100000)/(27*b) < A(".014")
    assert A("3.664")-A("3")*A("1.8")/9+loss/(9*b) < A("3.92")*(1-A("1.8")/9-200/(9*b)-A(350)/60000)
    assert extra(9*b,100000)/(9*b) < A(".014")
    assert extra(27*b,60000)+loss+120 < A(".92")*(A(".8")*b-200-350*A("1.8")*b/3000)
    # Use shortfall only above a, integrate the angular and radial costs together.
    length = b+20-a
    excess = A(75000)
    assert extra(A("1.8")*b,3000)+120+loss < excess
    assert A(".30")-A(".05") > A(".24")
    free = b-a-excess/A(".24")-block/A(".025")
    assert a*2 >= b
    assert 1-(1-A(".50001"))**2 < A(".751")
    assert A("2.7")*2*A(".751")*A(".249") > 1
    assert A("2.7")*2*A(".751")*A(".249")+3*(A(".751")-A(".65")) > 1
    assert 3*(1-A(".65")) > 1
    shell = (A("2.7")*f*2*f*(3*length+excess)
             +A("1.001")*6/4*(2*excess*(3*length+excess)).sqrt())
    print('Shell cost below',shell/free)
    assert shell < A("3.3")*free
    shortage = (loss+180+8/(2*f))/a+120*g*b/(2*f)
    assert 6*shortage < A(".21")**2
    # Boundary minimizer excluded by comparing angular distances.
    z = 2*A(".21")
    for _ in range(3):
        z = A(".21")/A("1.5")+z**2
    assert z < A(".23")
    assert A(".23")/(1-A(".23")**2).sqrt()*(1+20/a) < A(".25")
    assert A("3.3")+3*A(".25")/4 < A("3.5")


def pinning():
    assert 8*pi*(2*b)**2*(A(-200).exp()+A(130-512).exp()) < A("1e-50")
    assert (A("15.51")*g*4*b).exp() < A("1.001")
    assert 2*b*g < A(".00001")
    assert 2*(A("15.8")*2*f+A(".001")*(pi/2).sqrt())+A("1.6") < A("27.5")
    for H in [a,b]:
        assert (A(".99")-A("27.5")*8800*g*H)*cap**2 > (
            A("27.5")*A("20.2")*g*H*cap+15/H)
    assert A(".225")-A(".001")-81*300*cap**2 > A(".14")
    assert 1/(4*A(".04")) < 11
    assert A(".225")-A(".001")-81*300*A(".0003")**2 > A(".22")
    assert 20*A(2).sqrt()*A(".5625").exp()/phi(".5") < 142
    assert 142*2*phi(".5")*phi(1)*A(".75")**2 > 2
    assert 64*phi(".5")*A(".5")*phi(".25")/4 > 1
    assert 64*2*phi(".5")*phi(1)/8 > 1
    assert 12*142+640+5 < 2400
    assert A(".99")-A("27.5")*8800*A("1.01")*g*b > A(".78")
    k = (A("3.03")/A(".78")).sqrt()
    D = A(".14")
    assert k*((208/D).sqrt()+41700*cap/D+(271/D).sqrt()+20) < 1270
    for d,B in [(".14",33),(".22",28)]:
        D=A(d)
        print('Binary',d,k*((6/D).sqrt()+(A("4.14")/D).sqrt()+A("4.2")))
        assert k*((6/D).sqrt()+(A("4.14")/D).sqrt()+A("4.2")) < B
        assert k*2400/D < 35000


def descent():
    def coeff(H):
        return 565/(A(".99")-A("27.5")*8800*A("1.01")*g*H)
    assert A("27.5")*A("20.2")*A("1.01")**A("1.5")+A("1e-24")/(g*base**A("1.5")) < 565
    assert coeff(b)<725
    n=A(6000)
    assert cap < n*g*a
    for H in [a,b]:
        assert 725*g*H+1270*cap/H.sqrt() < cap*shrink.sqrt()
    assert 725+1270*cap/(g*a**A("1.5")) < n*shrink**A("1.5")
    assert 33/base.sqrt()+35000*n*g*base.sqrt() < A(".28")
    assert (33+35000*cap)/(cap/(n*g)).sqrt() < A(".28")
    assert 725+A(".28")*n < n*shrink**A("1.5")
    t,rad = A("2e-6"),A(".016")
    assert 2*rad*(1/t/end+240)*(n*g*187500)**2+(160000*2*rad).sqrt()*n*g*187500/end < A(".008")*rad**2
    for i in range(6,0,-1):
        H=base/shrink**i
        assert H < a and n*g*H < A(".0003")
        n=(coeff(H)+(28+35000*n*g*H)*n/(shrink*H).sqrt())/shrink**A("1.5")
        print('Terminal N',i,n)
    X=n*g*base**A("1.5")
    print('Terminal X',X)
    B=(2*(20*4*A(33)).sqrt()*X+5920*X**2)*(1+f)+(3200*f).sqrt()*X+16000*X**2
    print('Mismatch',B)
    assert f*B+A(".00001") < A(".024")
    assert 4*A("-.5").exp()*f*B+A(".0001") < A(".057")
    assert 1000*g < A("1e-9")
    assert A(".96")*a > A("8.5e6")


def contact():
    assert A(".6")*(10000*g+A("1e-55")/A("1.9e-15")) < A(".001")
    assert 3*f*(256*g).exp()/(1-10000*g*g-A("1e-55")) < A("1.21")
    assert A(".99")*(2*f*(3*(4000000-40)-58000)-1)>A("9e6")
    assert A(".48")/A("9e6") < A("6e-8")
    eps=A(".005")*g+A("1.21")*A("6e-8")
    assert 200*eps/11 < A("1.4e-6")
    P=3*f/2
    assert 4*(2*P*14*A("1.4e-6")).sqrt() < A(".031")
    assert 2*P-14*A("1.4e-6")-1/A("2.88") > A(".849")
    assert A(".031")*A(-118).exp() < A(".00001")*A("1.9e-15")
    assert 1+(200/A(11)+A(".002"))/A(".849") < 23
    debit=A(42000)/A("8.5e6")+A("5.1e10")*g
    assert 23*A("1.21")*debit < A(".22")
    assert 23*(A(".005")+A("1.21")*A(".161")) < 6*A(".78")
    assert 6*debit+A(".001") < A(".05")
    Y=6*g
    assert (A(".04")-A(".01"))*A(".20")*A(".01")**2*phi("5.01")*f > Y
    t, length, gap = map(A, (".00004", ".4", ".00006"))
    flux = ((2*A(".6")*Y).sqrt()+Y/((gap-t)*length))/(phi(A(".05")+t+length)*f)
    print("Contact feedback below",23*A("1.21")*debit,"strip cost",flux)
    assert flux < A(".26")*t/2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    trace()
    pinning()
    descent()
    contact()
