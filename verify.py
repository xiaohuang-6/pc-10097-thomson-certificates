"""Certify isolated Thomson minima using Arb and local strong convexity."""
from pathlib import Path
from flint import arb as A, arb_mat, ctx
import numpy as np
import json

ctx.prec=128
def require(condition):
    if not condition:
        raise ArithmeticError('certificate condition failed')

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]

def unit(x):
    d=dot(x,x).sqrt()
    return tuple(t/d for t in x)

def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])

def certify(rows):
    n=len(rows)
    require(3<=n<=83 and all(len(u)==3 and all(type(v)==int for v in u) for u in rows))
    require(rows[0][:2]==[0,0] and rows[0][2]>0 and rows[1][0]>0 and rows[1][1]==0)
    p=[unit(tuple(A(j) for j in x)) for x in rows]
    require(p[1][0]>A("1e-8"))
    basis=[[],[(p[1][2],A(0),-p[1][0])]]
    for i in range(2,n):
        a=min(range(3),key=lambda j:abs(rows[i][j]))
        b=unit(cross(p[i],[A(int(j==a)) for j in range(3)]))
        basis.append([b,cross(p[i],b)])
    d=2*n-3
    start=[0,0]+[2*i-3 for i in range(2,n)]
    g=[A(0) for _ in range(d)]
    H=[[A(0) for _ in range(d)] for _ in range(d)]
    energy=A(0)
    for i in range(n):
        for j in range(i):
            v=tuple(a-b for a,b in zip(p[i],p[j]))
            r2=dot(v,v)
            require(r2>A('0.1225'))
            inv=1/r2.sqrt()
            energy+=inv
            k=inv/r2
            z=3*k/r2
            frames=[]
            for sign,h in ((1,i),(-1,j)):
                for w,u in enumerate(basis[h]):
                    dotv=sign*dot(v,u)
                    idx=start[h]+w
                    g[idx]-=k*dotv
                    H[idx][idx]+=inv/2
                    frames.append((idx,sign,u,dotv))
            for a,(idx,s,u,c) in enumerate(frames):
                for idx2,t,u2,c2 in frames[:a+1]:
                    value=z*c*c2-(s*t)*k*dot(u,u2)
                    H[idx][idx2]+=value
                    if idx!=idx2:
                        H[idx2][idx]+=value
    require(sum(x*x for x in g)<A('1e-24'))
    for i in range(d):H[i][i]-=A('0.004')
    # Only use binary64 to propose a congruence, verified afresh using Arb.
    L=np.linalg.cholesky(np.array([[float(x) for x in y] for y in H]))
    C=arb_mat(np.linalg.inv(L).tolist())
    T=C*arb_mat(H)*C.transpose()
    for i in range(d):
        require(T[i,i]>sum(abs(T[i,j]) for j in range(d) if i!=j))
    return energy+A(0,A('1e-21'))

def main():
    payload=json.loads(Path(__file__).with_name('centers.json').read_text())
    targets={65:3,66:2,67:1,81:8,82:11,83:15}
    require(set(payload)==set(map(str,targets)))
    for n,m in targets.items():
        items=payload[str(n)]
        require(len(items)==m)
        old=None
        for i,item in enumerate(items):
            require(len(item['p'])==n)
            E=certify(item['p'])
            if old is not None: require(E-old>A('0.0005'))
            print(n,i+1,E.str(24))
            old=E
        print('certified lower bound for',n,'is',m)
    print('PASS',sum(targets.values()),'minima')
if __name__=='__main__':main()
