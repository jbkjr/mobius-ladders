"""Exact operator identities, including a signed third-order interaction."""
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:raise RuntimeError('assertions required')

def tr(M):return sum(v[i]for i,v in enumerate(M))
def mat(x,y):
    cols=list(zip(*y))
    return [[sum(a*b for a,b in zip(r,s))for s in cols]for r in x]
def power(m,k):
    t=m
    for _ in range(k-1):t=mat(t,m)
    return t
def add(*xx):
    return [[sum(f*A[i][j]for f,A in xx)for j in range(len(xx[0][1][0]))]for i in range(len(xx[0][1]))]
def square(P,x):
    return sum(h*v for h,v in zip(x,[sum(a*b for a,b in zip(y,x)) for y in P]))

def check(P,modes=None):
    n,m=len(P),len(P[0])
    assert all(sum(t)==m for t in P)
    assert all(sum(t)==n for t in zip(*P))
    E=[(a,b)for a in range(n) for b in range(m)if P[a][b]]
    N=len(E)
    p=[F(P[a][b],n*m)for a,b in E]
    T=[[P[a][d]*P[c][b]*w for (c,d),w in zip(E,p)]for a,b in E]
    h=list(map(sum,T))
    D=[[h[i] if i==j else 0 for j in range(N)]for i in range(N)]
    I=[[F(i==j)for j in range(N)]for i in range(N)]
    r=F(4,125)
    A=add((r,I),(-F(1,6),D))
    S=add((1,T),(F(1,3),D))
    T2=mat(T,T)
    T3=mat(T2,T)
    T4=mat(T3,T)
    T5=mat(T4,T)
    J=add((1,T2),(1,mat(A,T)))
    adj=add((1,T2),(1,mat(T,A)))
    lhs=tr(mat(mat(adj,S),J))
    assert lhs==tr(T5)+tr(mat(mat(T2,A),mat(T,A)))-4*tr(mat(T3,mat(A,A)))+4*r*tr(mat(T3,A))+2*r*tr(T4)+tr(mat(T2,mat(D,mat(A,A))))/3
    assert tr(T4)<=tr(mat(D,T3))
    assert all(h[i]**4*p[i]<=T3[i][i]<=25*h[i]**2*p[i]for i in range(N))
    assert tr(T5)>=1+(sum(a*b for a,b in zip(p,h))-1)/100
    # Integrate over row labels only, without transfer identities.
    if n<=5:
        H={t:sum(prod(P[i][j]for i in t)for j in range(m))/F(m)for t in product(range(n),repeat=3)}
        assert tr(T5)==sum(prod(H[x[j-2],x[j-1],x[j]]for j in range(5))
                           for x in product(range(n),repeat=5))/F(n)**5
    if modes is not None:
        f,g,s,sign=modes
        delta=0
        for i,j,k in [(0,1,2),(1,0,2),(2,1,0)]:
            z=[f[i][a]+g[i][b]for a,b in E]
            ray=sum(w*aa*sum(t*b for t,b in zip(row,z))for w,aa,row in zip(p,z,T))/(2*(1+s[i]))
            exact=s[i]*(1+s[i])+sign*s[j]*s[k]*(s[j]+sign*s[k])**2/(1+s[i])
            assert ray==exact
            assert (ray-s[i]*(1+s[i]))*sign>0
            delta+=abs(ray-s[i]*(1+s[i]))
        print('third moment sign',sign,'absolute correction sum',delta)
    print('kernel',n,m,'fold gap',tr(mat(D,T3))-tr(T4),'trace five',tr(T5))

def main():
    f=[[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]]
    s=[F(3,10),F(1,5),F(1,10)]
    for sign in (-1,1):
        g=[x.copy()for x in f]
        g[-1]=[sign*q for q in g[-1]]
        P=[[1+sum(z*X[a]*Y[b]for z,X,Y in zip(s,f,g))for b in range(4)]for a in range(4)]
        check(P,(f,g,s,sign))
    check([[5*int(i==j)for j in range(5)]for i in range(5)])
    check([[F(1)]*4 for h in range(2)])
    check([[2,1,0,1],[0,1,2,1]])
    print("operator checks passed")
if __name__=='__main__':main()
