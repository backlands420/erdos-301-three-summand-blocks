import numpy as np, sys, time
from itertools import combinations
def divs(M): return [d for d in range(1,M+1) if M%d==0]
def rels(D,M,K=3,maxd=None):
    w={M//d:d for d in D}; W=sorted(w); S=set(W); out=[]
    for i,x in enumerate(W):
        for y in W[i+1:]:
            if x+y in S: out.append((w[x+y],w[x],w[y]))
            if K>=3:
                for z in W:
                    if z>y and x+y+z in S: out.append((w[x+y+z],w[x],w[y],w[z]))
    return out
def solve(D,R,t,J,iters=4000):
    idx={};c=[]
    for j in range(J):
        for d in D:
            if d<=3**j*t+1e-9: idx[j,d]=len(c); c.append(3.0**-j)
    # filas: indices, coef, rhs ; se escala b_j por 3^-j: z=3^-j b
    rows=[];rhs=[]
    for (j,d),i in idx.items():
        r=[(i,1.0)]
        if j+1<J: r.append((idx[j+1,d],1/3))
        rows.append(r); rhs.append(1.0)
    for j in range(J):
        for s in R:
            if max(s)<=3**j*t+1e-9:
                rows.append([(idx[j,d],1.0) for d in s]); rhs.append(len(s)-1.0)
    m,n=len(rows),len(c)
    ri=np.array([k for k,r in enumerate(rows) for _ in r]); ci=np.array([i for r in rows for i,_ in r]); va=np.array([v for r in rows for _,v in r])
    c=np.array(c); b=np.array(rhs)
    # precondicionado diagonal (Pock-Chambolle)
    tau=1/np.bincount(ci,va,n); sig=1/np.bincount(ri,va,m)
    x=np.zeros(n);y=np.zeros(m);best=1e9;by=None
    xa=np.zeros(n);ya=np.zeros(m);cnt=0
    # variables reescaladas para equilibrar
    om=0.3
    for it in range(1,iters+1):
        g=c-np.bincount(ci,va*y[ri],n)
        xn=np.clip(x+om*tau*g,0,1)
        xb=2*xn-x
        y=np.maximum(0,y+sig/om*(np.bincount(ri,va*xb[ci],m)-b)); x=xn
        xa+=x;ya+=y;cnt+=1
        if it%200==0:
            for yy in (y,ya/cnt):
                u=yy@b+np.maximum(0,c-np.bincount(ci,va*yy[ri],n)).sum()
                if u<best: best=u;by=yy.copy()
            if it in(400,1000,2000): xa[:]=0;ya[:]=0;cnt=0
    return best,by
if __name__=="__main__":
    M=int(sys.argv[1]);K=int(sys.argv[2]);it=int(sys.argv[3])
    D=divs(M);R=rels(D,M,K)
    J=1
    while 3**(J-1)<M: J+=1
    J+=1
    delta=M/sum(D)
    ms=sorted({(d/3**np.floor(np.log(d)/np.log(3)+1e-12)) for d in D}|{1.0})+[3.0]
    ms=[a for k,a in enumerate(ms) if k==0 or a-ms[k-1]>1e-9]
    t0=time.time();tot=0;base=0
    for a,b in zip(ms,ms[1:]):
        v,_=solve(D,R,a,J,it); w=1/a-1/b
        tot+=v*w
    # cola: bloques con y<1/(3^J): masa total <= sum_{j>=J} 3^-j |D| (cruda, se mejora luego)
    tail=sum(len(D)*3.0**-j for j in range(J,J+40))*(2/3)
    print(M,len(D),len(R),'J',J,'celdas',len(ms)-1,'cota',delta*tot,'+cola',delta*tail,'t',round(time.time()-t0,1),flush=True)
