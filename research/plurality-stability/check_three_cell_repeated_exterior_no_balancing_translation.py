"""A stationary 01020 chart with no balancing translation."""
from check_three_cell_repeated_exterior_0102 import arb, F, ROOT2PI

r=arb(4)/5
sigma=(1-r**2).sqrt()
center=[-arb(106869)/100000,-arb(24684)/100000]
step=arb(1)/100000
box=[(x-step).union(x+step) for x in center]

def phi(x): return (-x*x/2).exp()/ROOT2PI

def calculations(points,wall):
    a,b=points
    source=(b,a,-a,-b)
    weights=(2,-2,1,-1)
    gradients=((0,1),(1,0),(-1,0),(0,-1))
    u=[(t-r*points[wall])/sigma for t in source]
    value=sum(w*F(t) for w,t in zip(weights,u))-1
    row=[sum(w*phi(t)*(dt[k]-r*int(wall==k))/sigma for w,t,dt in zip(weights,u,gradients)) for k in (0,1)]
    derivative=-r*sum(w*phi(t)/sigma for w,t in zip(weights,u))
    return value,row,derivative

def verify():
    res,J,_=zip(*(calculations(center,j) for j in (0,1)))
    _,G,slopes=zip(*(calculations(box,j) for j in (0,1)))
    x,y=J[0];z,w=J[1]
    det=x*w-y*z
    inverse=[(w/det,-y/det),(-z/det,x/det)]
    assert all(abs(sum(inverse[i][j]*res[j] for j in (0,1)))<step*9/10 for i in (0,1))
    for i in (0,1):
        err=sum(abs(int(i==j)-sum(inverse[i][k]*G[k][j] for k in (0,1))) for j in (0,1))
        assert err<arb(1)/10
    assert slopes[0]>0 and slopes[1]<0
    p=F(box[1])-F(box[0])
    assert p < arb(27)/100
    print("Stationary symmetric 01020 exact root enclosed",box,"with p1(0)=p2(0) in",p)

if __name__=="__main__":
    verify()
