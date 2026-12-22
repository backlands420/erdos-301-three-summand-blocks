# Genera el certificado: por celda, multiplicadores duales racionales.
import numpy as np, sys, json, time
from fractions import Fraction as F
from lp import divs, rels
from lp2 import simplex
def cells(D):
    pts=set([F(1)])
    for d in D:
        x=F(d)
        while x>=3: x/=3
        pts.add(x)
    ms=sorted(pts)+[F(3)]
    return list(zip(ms,ms[1:]))
def run(M,K):
    D=divs(M);R=rels(D,M,K);J=3
    while 3**(J-3)<M: J+=1
    out={'M':M,'K':K,'J':J,'cells':[]}
    for a,b in cells(D):
        V=[(j,d) for j in range(J) for d in D if d<=3**j*a]
        idx={v:i for i,v in enumerate(V)}; n=len(V)
        c=np.array([3.0**-j for j,d in V])
        desc=[];rows=[];rhs=[]
        for (j,d) in V:
            r=np.zeros(n);r[idx[j,d]]=1
            if (j+1,d) in idx: r[idx[j+1,d]]=1/3
            desc.append(['cap',j,d]);rows.append(r);rhs.append(1.0)
        pool=[(j,s) for j in range(J) for s in R if max(s)<=3**j*a]
        used=set()
        while True:
            x,y,_=simplex(np.array(rows),np.array(rhs),c)
            vi=sorted(((sum(x[idx[j,d]] for d in s)-len(s)+1,i) for i,(j,s) in enumerate(pool) if i not in used),reverse=True)
            vi=[i for v,i in vi if v>1e-6][:150]
            if not vi: break
            for i in vi:
                used.add(i);j,s=pool[i];r=np.zeros(n)
                for d in s: r[idx[j,d]]=1
                desc.append(['rel',j,list(s)]);rows.append(r);rhs.append(len(s)-1.0)
        ys=[str(F(float(v)).limit_denominator(10**7)) if v>1e-12 else '0' for v in y]
        keep=[(dd,yy) for dd,yy in zip(desc,ys) if yy!='0']
        out['cells'].append({'a':str(a),'b':str(b),'rows':[k[0] for k in keep],'y':[k[1] for k in keep]})
    return out
if __name__=='__main__':
    M,K=int(sys.argv[1]),int(sys.argv[2]); t=time.time()
    o=run(M,K); json.dump(o,open(f'cert_M{M}_K{K}.json','w'))
    print('hecho',M,K,len(o['cells']),'celdas',round(time.time()-t,1),'s')
