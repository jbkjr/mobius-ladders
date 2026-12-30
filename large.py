"""Degree-weighted rung trace test, exact support-line certificates."""
from fractions import Fraction as F
from math import comb
if not __debug__:raise RuntimeError("assertions required")

def certificate(p,L,R,d=0):
    """Check coefficients in (1+y)^n p((L+R y)/(1+y))."""
    n=len(p)-1
    Q=[F(0)]*(n+1)
    for i,u in enumerate(p):
        for k in range(i+1):
            v=comb(i,k)*u*L**(i-k)*R**k
            for j in range(n-i+1):
                Q[j+k]+=v*comb(n-i,j)
    if min(Q)>0:return 1,d
    assert d<16,(L,R)
    A=(L+R)/2
    left=certificate(p,L,A,d+1)
    right=certificate(p,A,R,d+1)
    return left[0]+right[0],max(left[1],right[1])

def poly(m,high):
    a=F(33,32)
    r=F(4,125)
    b=5*a*a/6+r*a
    slope=F(124,25)
    z=[F(0)]*7
    z[0]=slope*a-1-F(1,3200)
    z[1]=-slope-32*b*a*a/9-4*b*b/3
    z[2]=64*a*b/9+8*b*r/3-m*m*r*r/3
    z[3]=-4*b/3+m*m*r/9
    z[4]=-m*m/108
    i,w=(2,m*m) if high else (4,F(1))
    z[i]-=w*r*r
    z[i+1]-=w*7*r/3
    z[i+2]+=w/12
    return z

def at(p,x):return sum(c*x**i for i,c in enumerate(p))
def higher():
    for u,R in [(F(3,2),4),(F(2),6),(F(5),18)]:
        y=[F(0)]*10
        for i,t in enumerate([R-F(2,5),F(1,2)-2*R,F(R)]):
            y[i]+=u*t
            y[i+1]+=t/3
        y[6]-=25*u/243
        y[9]+=F(1,243)
        print('seventh charge',u,R,certificate(y,F(0),F(5)))
    s=F(51,25)
    # h(z)=2 - z(1-z)(s-z)^4
    y=[F(2)]+[F(0)]*6
    for i in range(5):
        t=comb(4,i)*s**(4-i)*(-1)**i
        y[i+1]-=t
        y[i+2]+=t
    assert certificate(y,F(0),F(1))
    # z(5+50/13 (1-z))^4 peaks at z=23/50
    m=F(23,50)*(5+F(50,13)*(1-F(23,50)))**4
    assert m<1154 and (5*1154)**2<27*1120**2
    peak=[F(1154)]+[-comb(4,k)*F(115,13)**(4-k)*F(-50,13)**k for k in range(5)]
    assert certificate(peak,F(0),F(1))[0]==6
    assert F(399,100)*F(1,32)>F(1,10)
    for lo,hi,R in [(F(3,2),F(2),6),(F(2),F(5),18)]:
        gap=[R-F(1,10)-F(104,100),0,-R,0,0,0,0,1]
        assert 7*lo**5>2*R and certificate(gap,lo,hi)[0]==1
    assert at(poly(F(501,100),False),F(33,32))<0
    assert ((1+4*F(421,1000))/3)**2*(2+1120*F(421,1000)**6)<F(699,100)
    print('higher odd powers PASS')
def run():
    higher()
    for high in (False,True):
        p=poly(F(5),high)
        print("T3 upper" if high else "T3 lower",certificate(p,F(0),F(5)))
    # Repeat the ratio-polynomial proof separately.
    print("ratio",certificate([F(17),F(-125),F(267),F(-125)],F(0),F(1)))
    assert at(poly(F(51,10),False),F(33,32))<0
    assert 32*421**4>1000**4
    assert F(51,25)**4/4<F(499,100)
    print("same certificate at cap 5.1 fails as expected")
if __name__=="__main__":run()
