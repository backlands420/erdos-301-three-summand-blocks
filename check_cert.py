# Comprobador independiente, solo aritmética exacta (fractions). No usa nada del generador.
import json, sys
from fractions import Fraction as F
c=json.load(open(sys.argv[1])); M,J=c['M'],c['J']
D=[d for d in range(1,M+1) if M%d==0]; Ds=set(D)
sig=sum(D); delta=F(M,sig)
# comprobar que delta coincide con el producto de Della Pietra
from math import prod
def fac(n):
    f={};p=2
    while p*p<=n:
        while n%p==0: f[p]=f.get(p,0)+1; n//=p
        p+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
assert delta==prod((1-F(1,p))/(1-F(1,p**(e+1))) for p,e in fac(M).items())
# celdas: deben cubrir [1,3) y no contener puntos de corte d/3^k en su interior
cuts=set()
for d in D:
    for k in range(0,40):
        x=F(d,3**k)
        if 1<x<3: cuts.add(x)
prev=F(1);total=F(0)
for cel in c['cells']:
    a,b=F(cel['a']),F(cel['b']); assert a==prev and a<b; prev=b
    assert not any(a<x<b for x in cuts)
    V={(j,d) for j in range(J) for d in D if d<=3**j*a}
    lhs={v:F(0) for v in V}; yb=F(0)
    for row,ys in zip(cel['rows'],cel['y']):
        y=F(ys); assert y>=0
        if row[0]=='cap':
            _,j,d=row; assert (j,d) in V
            lhs[j,d]+=y
            if (j+1,d) in V: lhs[j+1,d]+=y/3
            yb+=y
        else:
            _,j,s=row; s=list(s)
            assert len(set(s))==len(s)>=3 and all(d in Ds and (j,d) in V for d in s)
            assert F(1,s[0])==sum(F(1,d) for d in s[1:]), s   # relacion 1/a = suma de 1/b_i, distintos
            for d in s: lhs[j,d]+=y
            yb+=y*(len(s)-1)
    ub=yb+sum(max(F(0),F(1,3**j)-lhs[j,d]) for (j,d) in V)
    total+=ub*(1/a-1/b)
assert prev==3
tail=len(D)*F(1,3**J)   # niveles j>=J acotados con x<=1: sum_{j>=J}3^-j * (2/3) = 3^-J
C=delta*(total+tail)
print('M',M,'J',J,'C =',float(C)); print('fraccion exacta:',C)
print('menor que 179/240:',C<F(179,240), ' diferencia',float(F(179,240)-C))
