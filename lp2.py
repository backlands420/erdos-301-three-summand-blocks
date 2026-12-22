import numpy as np, sys, time
from lp import divs, rels
rng=np.random.default_rng(1)
def simplex(A,b,c,maxit=20000):
    # max cx, Ax<=b, x>=0, b>0 ; devuelve valor, x, y
    m,n=A.shape
    b0=b+1e-6*rng.random(m)
    T=np.zeros((m+1,n+1)); T[:m,:n]=A; T[:m,n]=b0; T[m,:n]=-c
    B=list(range(n,n+m)); N=list(range(n))
    for it in range(maxit):
        q=int(np.argmin(T[m,:n]))
        if T[m,q]>-1e-9: break
        col=T[:m,q]; pos=col>1e-9
        r=np.full(m,np.inf); r[pos]=T[:m,n][pos]/col[pos]
        p=int(np.argmin(r)); pv=T[p,q]
        colq=T[:,q].copy(); rowp=T[p,:]/pv
        T-=np.outer(colq,rowp)
        T[:,q]=-colq/pv; T[p,:]=rowp; T[p,q]=1/pv
        B[p],N[q]=N[q],B[p]
    y=np.zeros(m);x=np.zeros(n)
    for k,v in enumerate(N):
        if v>=n: y[v-n]=max(0,T[m,k])
    for k,v in enumerate(B):
        if v<n: x[v]=T[k,n]
    return x,y,it
def cell(D,R,t,J,extra=()):
    idx={};c=[]
    for j in range(J):
        for d in D:
            if d<=3**j*t+1e-9: idx[j,d]=len(c); c.append(3.0**-j)
    n=len(c);c=np.array(c)
    rows=[];rhs=[]
    for (j,d),i in idx.items():
        r=np.zeros(n); r[i]=1
        if (j+1,d) in idx: r[idx[j+1,d]]=1/3
        rows.append(r);rhs.append(1.0)
    pool=[]
    for j in range(J):
        for s in R:
            if max(s)<=3**j*t+1e-9: pool.append(([idx[j,d] for d in s],len(s)-1.0))
        for s,k in extra:
            s2=[d for d in s if d<=3**j*t+1e-9]
            if len(s2)>k: pool.append(([idx[j,d] for d in s2],float(k)))
    used=set()
    while True:
        A=np.array(rows);b=np.array(rhs)
        x,y,it=simplex(A,b,c)
        viol=[(x[s].sum()-k,i) for i,(s,k) in enumerate(pool) if i not in used and x[s].sum()>k+1e-5]
        if not viol: break
        viol.sort(reverse=True)
        for _,i in viol[:150]:
            used.add(i); r=np.zeros(n); r[pool[i][0]]=1; rows.append(r); rhs.append(pool[i][1])
    ub=y@b+np.maximum(0,c-A.T@y).sum()
    return ub,x,y,idx
def cells(D):
    ms=sorted({(d/3**np.floor(np.log(d)/np.log(3)+1e-12)) for d in D}|{1.0})+[3.0]
    ms=[a for k,a in enumerate(ms) if k==0 or a-ms[k-1]>1e-9]
    return list(zip(ms,ms[1:]))
def bound(M,K,extra=(),show=False):
    D=divs(M);R=rels(D,M,K);J=3
    while 3**(J-3)<M: J+=1
    tot=0
    for a,b in cells(D):
        v,*_=cell(D,R,a,J,extra); tot+=v*(1/a-1/b)
        if show: print('  t',round(a,4),v)
    de=M/sum(D); return de*tot, de*len(D)*3.0**-J, len(R)
if __name__=="__main__":
    K=int(sys.argv[1])
    for M in map(int,sys.argv[2:]):
        t0=time.time();r=bound(M,K);print(M,K,'cota',round(r[0]+r[1],6),'cola',round(r[1],6),'rel',r[2],'t',round(time.time()-t0,1),flush=True)
