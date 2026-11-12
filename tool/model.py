"""Native numerical kernels and our heteroscedastic mixture clustering."""
import ctypes
import os
import sys
import numpy as np

F=np.ctypeslib.ndpointer(dtype=np.float32,flags='C_CONTIGUOUS')
I=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
_lib=ctypes.CDLL(os.path.join(os.path.dirname(__file__),'cluster.so'))
_lib.seed_clusters_v2.argtypes=[ctypes.c_int]*4+[I,F,F,F,F,F,F,F,I,ctypes.c_int,ctypes.c_double,ctypes.c_int,ctypes.c_int]
_lib.seed_clusters_v2.restype=ctypes.c_int
_lib.assign_clusters.argtypes=[ctypes.c_int]*4+[F]*10+[I,F,F,F,ctypes.c_int,ctypes.c_double,ctypes.c_double,ctypes.c_int]
_lib.assign_clusters.restype=None

_lib.update_clusters.argtypes=[ctypes.c_int]*4+[F]*4+[I]+[F]*7+[ctypes.c_int,ctypes.c_double,ctypes.c_double,ctypes.c_int]
_lib.update_clusters.restype=None

def f32(a): return np.ascontiguousarray(a,dtype=np.float32)

def log(s): print('[binner] '+s,file=sys.stderr,flush=True)

def quantile(a,w,q):
    order=np.argsort(a);acc=np.cumsum(w[order]);return a[order[min(np.searchsorted(acc,q*acc[-1]),len(a)-1)]]

def principal_direction(covariance):
    # Only the leading direction is needed; power iteration avoids a full spectrum.
    direction=np.sin((np.arange(len(covariance))+1)*1.61803398875)
    direction/=np.linalg.norm(direction)
    for _ in range(32):
        nxt=covariance@direction;norm=np.linalg.norm(nxt)
        if norm<1e-15:break
        nxt/=norm
        if np.linalg.norm(nxt-direction)<1e-7:direction=nxt;break
        direction=nxt
    return direction

def two_modes(u,noise,w):
    """Fit one and two scalar Gaussians with known measurement variances."""
    mean=np.average(u,weights=w)
    intrinsic=max(.004**2,float(np.average((u-mean)**2-noise,weights=w)))
    variance=intrinsic+noise
    ll1=float(np.sum(w*(-.5*np.log(variance)-.5*(u-mean)**2/variance)))
    mu=np.array([quantile(u,w,.2),quantile(u,w,.8)])
    vv=np.full(2,max(.004**2,intrinsic*.3));pi=np.full(2,.5)
    for it in range(45):
        vari=noise[:,None]+vv[None,:]
        lp=-.5*np.log(vari)-.5*(u[:,None]-mu[None,:])**2/vari+np.log(pi)[None,:]
        maximum=lp.max(axis=1);prob=np.exp(lp-maximum[:,None]);prob/=prob.sum(axis=1)[:,None]
        ww=w[:,None]*prob;pi=ww.sum(axis=0)/w.sum()
        if pi.min()<.04:return None
        old=mu.copy()
        for j in range(2):
            prec=ww[:,j]/vari[:,j]
            mu[j]=np.sum(prec*u)/prec.sum()
            vv[j]=max(.004**2,float(np.average((u-mu[j])**2-noise,weights=ww[:,j])))
        if np.max(np.abs(mu-old))<1e-5:break
    vari=noise[:,None]+vv[None,:]
    lp=-.5*np.log(vari)-.5*(u[:,None]-mu[None,:])**2/vari+np.log(pi)[None,:]
    maximum=lp.max(axis=1)
    ll2=float(np.sum(w*(maximum+np.log(np.exp(lp-maximum[:,None]).sum(axis=1)))))
    gain=2*(ll2-ll1)-3*np.log(w.sum())
    typical_noise=quantile(noise,w,.35)
    separation=abs(mu[1]-mu[0])/np.sqrt(.5*vv.sum()+typical_noise)
    return gain,separation,lp.argmax(axis=1),pi.min()

class Model:
    def __init__(self,L,T,C,V,threads,transform=None,pairs=None):
        self.L=f32(L);self.Y=f32(np.sqrt(T));self.X=f32(np.log(C+.5));self.threads=threads
        self.transform=transform;self.pairs=pairs
        if transform is not None:
            transform=f32(transform)
            for start in range(0,len(self.Y),8192):self.Y[start:start+8192]=self.Y[start:start+8192]@transform
        # Read spans induce correlations between depths at neighboring bases.
        self.N=f32(np.clip(100*np.maximum(V,C)/(np.maximum(L[:,None],500)*(C+.5)**2),1e-6,.5))
        self.n,self.s=self.X.shape;self.d=self.Y.shape[1]
        self.base_weight=np.minimum(self.L,100000)*(self.L>=2000)
        self.noise_mean=np.mean(self.N,axis=1)
        self.comp_cov=None
        if pairs is not None and len(pairs)>=100:
            difference=f32(pairs['y'][:,0]-pairs['y'][:,1])
            if transform is not None:difference=f32(difference@f32(transform))
            difference*=np.sqrt(pairs['length']/2)[:,None]
            self.comp_cov=f32((difference.T@difference)/len(difference))
        self.labels=np.full(self.n,-1,dtype=np.int32)
        self.score=np.zeros(self.n,dtype=np.float32);self.second=self.score.copy();self.raw=self.score.copy()
        self.compdim=12.;self.compnoise=34.

    def seed(self):
        order=np.argsort(-self.L,kind='stable').astype(np.int32)
        # Include fragmented genomes; long contigs establish centers first.
        cutoff=5000 if np.sum(self.L>=10000)>100 else 2500
        order=np.ascontiguousarray(order[self.L[order]>=cutoff])
        if not len(order): order=np.argsort(-self.L).astype(np.int32)[:max(1,min(100,self.n))].copy()
        cap=min(8192,self.n)
        cx=np.zeros((cap,self.s),dtype=np.float32);cy=np.zeros((cap,self.d),dtype=np.float32);mass=np.zeros(cap,dtype=np.float32)
        k=_lib.seed_clusters_v2(self.n,self.s,self.d,len(order),order,self.L,self.X,self.N,self.Y,cx,cy,mass,self.labels,cap,20.,self.threads,0)
        self.cx=cx[:k].copy();self.cy=cy[:k].copy();self.mass=mass[:k].copy()
        self.vp=np.full(k,.025**2,dtype=np.float32);self.va=np.full(k,.055**2,dtype=np.float32);self.vt=np.full(k,.045**2,dtype=np.float32)
        self.prior=np.zeros(k,dtype=np.float32);self.nc=np.zeros(k,dtype=np.float32);self.nt=np.zeros(k,dtype=np.float32)
        # Look for populations represented only by shorter fragments.
        self.assign()
        novel=np.flatnonzero((self.L>=2000)&(self.L<cutoff)&(self.raw>35))
        if len(novel)>100000:
            sort=np.argsort(-self.L[novel],kind='stable')
            select=np.concatenate((sort[:50000],sort[50000:][np.linspace(0,len(sort)-50001,50000).astype(int)]))
            novel=novel[select]
        if len(novel):
            novel=novel[np.argsort(-self.L[novel],kind='stable')].astype(np.int32)
            k=_lib.seed_clusters_v2(self.n,self.s,self.d,len(novel),novel,self.L,self.X,self.N,self.Y,cx,cy,mass,self.labels,cap,20.,self.threads,k)
            self.cx=cx[:k].copy();self.cy=cy[:k].copy();self.mass=mass[:k].copy()
            self.vp=np.full(k,.025**2,dtype=np.float32);self.va=np.full(k,.055**2,dtype=np.float32);self.vt=np.full(k,.045**2,dtype=np.float32)
            self.prior=np.zeros(k,dtype=np.float32);self.nc=np.zeros(k,dtype=np.float32);self.nt=np.zeros(k,dtype=np.float32)
        log(f'Initialized {k} microclusters from {len(order)+len(novel):,} seed contigs')

    def assign(self,satellite=False):
        self.prior=f32(-.5*np.log(np.maximum(self.mass,10000)/max(float(self.mass.sum()),1)))
        _lib.assign_clusters(self.n,self.s,self.d,len(self.cx),self.L,self.X,self.N,self.Y,self.cx,self.cy,self.vp,self.va,self.vt,self.prior,
                             self.labels,self.score,self.second,self.raw,self.threads,self.compdim,self.compnoise,int(satellite))

    def update(self,robust=True):
        self.mass=np.empty(len(self.cx),dtype=np.float32)
        _lib.update_clusters(self.n,self.s,self.d,len(self.cx),self.L,self.X,self.N,self.Y,self.labels,self.raw,
                             self.cx,self.cy,self.mass,self.vp,self.va,self.vt,self.threads,self.compdim,self.compnoise,int(robust))
        weight=self.base_weight*np.minimum(1.,(self.s+self.compdim+12)/np.maximum(self.raw,1))
        self.nc=f32(np.bincount(self.labels,weights=weight*self.noise_mean,minlength=len(self.cx))/np.maximum(np.bincount(self.labels,weights=weight,minlength=len(self.cx)),1))
        self.nt=f32(np.bincount(self.labels,weights=weight*self.compnoise/np.maximum(self.L,500),minlength=len(self.cx))/np.maximum(np.bincount(self.labels,weights=weight,minlength=len(self.cx)),1))

    def keep(self,mask):
        for name in ('cx','cy','mass','vp','va','vt','prior','nc','nt'):
            setattr(self,name,np.ascontiguousarray(getattr(self,name)[mask]))

    def fit(self,iterations=10):
        for it in range(iterations):
            old=self.labels.copy();self.assign();self.update()
            changed=np.sum(old!=self.labels)
            if it>1 and changed<=max(1,self.n*.0002): break

    def merge(self):
        # Initial conservative merging: overlapping abundance modes and composition.
        k=len(self.cx)
        if k<2:return 0
        candidates=[]
        for a in range(k):
            dx=self.cx[a+1:]-self.cx[a];shift=dx.mean(axis=1);p=np.mean((dx-shift[:,None])**2,axis=1)
            t=np.sum((self.cy[a+1:]-self.cy[a])**2,axis=1)
            pd=p/(np.minimum(self.vp[a],.025**2)+np.minimum(self.vp[a+1:],.025**2)+.5*(np.minimum(self.nc[a],.06**2)+np.minimum(self.nc[a+1:],.06**2))+1e-7)
            ad=shift**2/(np.minimum(self.va[a],.20**2)+np.minimum(self.va[a+1:],.20**2)+(np.minimum(self.nc[a],.06**2)+np.minimum(self.nc[a+1:],.06**2))/self.s+1e-7)
            tight=(pd<.15)&(ad<1)
            intrinsic=np.where(tight,self.vt[a]+self.vt[a+1:],np.minimum(self.vt[a],.075**2)+np.minimum(self.vt[a+1:],.075**2))
            td=t/(intrinsic+.25*(self.nt[a]+self.nt[a+1:])+1e-7)
            distance=pd+ad+2*td
            ratio=np.minimum(self.mass[a],self.mass[a+1:])/np.maximum(np.maximum(self.mass[a],self.mass[a+1:]),1)
            satellite=((ratio<.35)|(np.maximum(self.vt[a],self.vt[a+1:])>.075**2))&(pd<1.5)&(ad<1.5)&(td<5)
            abundance=(pd<1.2)&(ad<40)&(td<1.5)
            for j in np.flatnonzero(((pd<2)&(ad<2)&(td<1.2)&(distance<3))|satellite|abundance):
                b=a+1+j
                if abundance[j] and not (ad[j]<2 and distance[j]<3) and not satellite[j]:
                    ix=np.flatnonzero(((self.labels==a)|(self.labels==b))&(self.L>=5000))
                    if len(ix)>=14:
                        w=np.clip(self.L[ix]/25000,.2,4).astype(float)
                        u=np.mean(self.X[ix],axis=1)
                        noise=np.mean(self.N[ix],axis=1)/self.s
                        trial=two_modes(u,noise,w)
                        if trial is not None and trial[0]>12 and trial[1]>2.5 and trial[3]>.08:continue
                candidates.append((float(distance[j]),a,b))
        if not candidates:return 0
        # Form stars around the largest precise components. Each absorption was
        # checked directly against that center; no single-link transitive closure.
        adjacency=[[] for _ in range(k)]
        for distance,a,b in candidates:
            adjacency[a].append((distance,b));adjacency[b].append((distance,a))
        claimed=np.zeros(k,dtype=bool);removed=set()
        for a in np.argsort(-self.mass,kind='stable'):
            if claimed[a]:continue
            claimed[a]=True;group=[int(a)]
            for distance,b in sorted(adjacency[a]):
                if not claimed[b]:claimed[b]=True;removed.add(b);group.append(b)
            if len(group)==1:continue
            g=np.array(group)
            ix=np.flatnonzero(np.isin(self.labels,g)&(self.L>=5000))
            if len(ix)>=20:
                wc=np.maximum(self.mass[g],1).astype(float)
                cm=self.cx[g]-self.cx[g].mean(axis=1)[:,None]
                cm-=np.average(cm,weights=wc,axis=0)
                ev,vec=np.linalg.eigh((cm*wc[:,None]).T@cm/wc.sum())
                direction=vec[:,-1];direction-=direction.mean();dn=np.linalg.norm(direction)
                if ev[-1]>.00005 and dn>.1:
                    direction/=dn
                    trial=two_modes(self.X[ix]@direction,self.N[ix]@(direction**2),np.clip(self.L[ix]/25000,.2,4).astype(float))
                    if trial is not None and trial[0]>12 and trial[1]>2.4 and trial[3]>.08:
                        for b in group[1:]:claimed[b]=False;removed.remove(b)
                        continue
            weight=self.mass[g].astype(float);weight/=max(weight.sum(),1)
            nx=np.sum(self.cx[g]*weight[:,None],axis=0);ny=np.sum(self.cy[g]*weight[:,None],axis=0)
            dx=self.cx[g]-nx;common=dx.mean(axis=1)
            self.vp[a]=np.sum(weight*(self.vp[g]+np.mean((dx-common[:,None])**2,axis=1)))
            self.va[a]=np.sum(weight*(self.va[g]+common**2))
            self.vt[a]=np.sum(weight*(self.vt[g]+np.sum((self.cy[g]-ny)**2,axis=1)))
            self.nc[a]=np.sum(weight*self.nc[g]);self.nt[a]=np.sum(weight*self.nt[g])
            self.cx[a]=nx;self.cy[a]=ny;self.mass[a]=np.sum(self.mass[g])
        if removed:
            mask=np.ones(k,dtype=bool);mask[list(removed)]=False;self.keep(mask)
            self.assign();self.update()
        return len(removed)

    def split(self):
        """Test coverage modes using a noise-aware two-Gaussian likelihood."""
        additions=[]
        for a in range(len(self.cx)):
            member=np.flatnonzero(self.labels==a)
            long=member[self.L[member]>=5000]
            cutoff=5000 if len(long)>=25 and self.L[long].sum()>.5*self.L[member].sum() else 2000
            ix=member[self.L[member]>=cutoff]
            if len(ix)<14 or self.L[ix].sum()<400000:continue
            if self.vp[a]<.014**2 and self.va[a]<.055**2 and self.vt[a]<.03**2:continue
            x=self.X[ix].astype(float);w=np.clip(self.L[ix]/25000,.2,4).astype(float)
            profile=x-x.mean(axis=1)[:,None]
            pm=np.average(profile,weights=w,axis=0);centered=profile-pm
            scatter=(centered*w[:,None]).T@centered/w.sum()
            eig,vec=np.linalg.eigh(scatter)
            direction=vec[:,-1];direction-=direction.mean();direction/=max(np.linalg.norm(direction),1e-8)
            directions=[direction]
            if self.va[a]>.055**2:directions.append(np.full(self.s,1/np.sqrt(self.s)))
            best=None
            for direction in directions:
                trial=two_modes(x@direction,self.N[ix]@(direction**2),w)
                if trial is None:continue
                gain,separation,sub,minor=trial
                if gain<16 or separation<2.5 or minor<.08:continue
                if min(np.sum(sub==0),np.sum(sub==1))<4:continue
                if min(self.L[ix[sub==0]].sum(),self.L[ix[sub==1]].sum())<150000:continue
                if best is None or gain>best[0]:best=trial
            if self.vt[a]>.03**2 and len(ix)>=30:
                choose=np.linspace(0,len(ix)-1,min(len(ix),4096)).astype(int)
                y=self.Y[ix[choose]].astype(float);wy=w[choose]
                y-=np.average(y,weights=wy,axis=0)
                direction=principal_direction((y*wy[:,None]).T@y/wy.sum())
                projection=np.empty(len(ix))
                for lo in range(0,len(ix),8192):projection[lo:lo+8192]=self.Y[ix[lo:lo+8192]]@direction
                noise_constant=.5 if self.comp_cov is None else np.clip(direction@self.comp_cov@direction,.15,4.)
                trial=two_modes(projection,noise_constant/np.maximum(self.L[ix],500),w)
                if trial is not None:
                    gain,separation,sub,minor=trial
                    if gain>24 and separation>3.5 and minor>.12:
                        if min(np.sum(sub==0),np.sum(sub==1))>=8 and min(self.L[ix[sub==0]].sum(),self.L[ix[sub==1]].sum())>=150000:
                            if best is None or gain>best[0]:best=trial
            if best is None:continue
            gain,separation,sub,minor=best
            centers=[]
            for j in range(2):
                sel=ix[sub==j];sw=np.minimum(self.L[sel],100000)
                centers.append((np.average(self.X[sel],weights=sw,axis=0),np.average(self.Y[sel],weights=sw,axis=0),self.L[sel].sum()))
            additions.append((a,centers,gain,separation))
        for a,centers,gain,separation in additions:
            self.cx[a]=centers[0][0];self.cy[a]=centers[0][1];self.mass[a]=centers[0][2]
            self.cx=np.vstack((self.cx,centers[1][0])).astype(np.float32)
            self.cy=np.vstack((self.cy,centers[1][1])).astype(np.float32)
            self.mass=np.append(self.mass,centers[1][2]).astype(np.float32)
            for name,value in [('vp',.015**2),('va',.04**2),('vt',self.vt[a]),('prior',0),('nc',self.nc[a]),('nt',self.nt[a])]:
                arr=getattr(self,name);arr[a]=value;setattr(self,name,np.append(arr,value).astype(np.float32))
        if additions:log(f'Split {len(additions)} supported coverage/composition modes')
        return len(additions)

    def calibrate_coverage(self):
        # Estimate the length-dependent noise scale from well isolated populations.
        if self.s<2:return False
        estimates=[];support=[]
        counts=np.bincount(self.labels,minlength=len(self.cx))
        for a in np.flatnonzero((self.mass>=500000)&(counts>=30)&(self.vp<.04**2)&(self.vt<.10**2)):
            dx=self.cx-self.cx[a];common=dx.mean(axis=1)
            distance=np.mean((dx-common[:,None])**2,axis=1)/.05**2+common**2/.20**2
            distance[a]=np.inf
            if np.min(distance)<8:continue
            ix=np.flatnonzero((self.labels==a)&(self.L>=2000)&(self.raw<40)&(self.second-self.score>8))
            if len(ix)<30:continue
            noise=self.noise_mean[ix].astype(float)
            if np.quantile(noise,.9)<3*np.quantile(noise,.1):continue
            residual=self.X[ix].astype(float)-self.cx[a]
            residual-=residual.mean(axis=1)[:,None]
            observed=np.sum(residual**2,axis=1)/(self.s-1)
            variance=self.vp[a]+noise
            observed=np.minimum(observed,variance*6)
            weight=1/np.maximum(variance,1e-6)**2
            nx=np.average(noise,weights=weight);ny=np.average(observed,weights=weight)
            denominator=np.sum(weight*(noise-nx)**2)
            if denominator<1e-8:continue
            beta=np.sum(weight*(noise-nx)*(observed-ny))/denominator
            if .25<beta<4:estimates.append(beta);support.append(min(len(ix),200))
        if len(estimates)<8 or sum(support)<500:return False
        scale=float(np.clip(quantile(np.asarray(estimates),np.asarray(support),.5),.5,2.))
        if abs(np.log(scale))<.18:return False
        self.N*=scale;self.noise_mean*=scale
        log(f'Calibrated coverage uncertainty by {scale:.2f} from {len(estimates)} isolated components')
        return True

    def merge_copies(self):
        # A small, composition-compatible component at a near-integral copy number
        # can be part of an otherwise well supported genome.
        removed=set()
        order=np.argsort(-self.mass)
        for b in order[::-1]:
            candidates=[]
            for a in order:
                if a==b or a in removed or self.mass[a]<max(500000,self.mass[b]/.35):continue
                factor=float(np.exp(np.mean(self.cx[b]-self.cx[a])))
                if factor<1.6 or factor>6.5:continue
                if abs(np.log(factor/round(factor)))>.12:continue
                expected=np.log(np.maximum(np.exp(self.cx[a])-.5,0)*factor+.5)
                dx=self.cx[b]-expected;dx-=dx.mean()
                pd=np.mean(dx**2)/(self.vp[a]+self.vp[b])
                td=np.sum((self.cy[a]-self.cy[b])**2)/(self.vt[a]+self.vt[b])
                if pd<1.5 and td<2.0:candidates.append((pd+td,a))
            if candidates:removed.add(int(b))
        if removed:
            mask=np.ones(len(self.cx),dtype=bool);mask[list(removed)]=False;self.keep(mask)
            log(f'Consolidated {len(removed)} small copy-number components')
        return len(removed)

    def resolve_windows(self):
        if self.pairs is None or len(self.pairs)<20:return
        pairs=self.pairs
        ids=np.repeat(pairs['id'].astype(np.intp),2)
        length=f32(np.repeat(pairs['length'],2));x=f32(self.X[ids]);noise=f32(self.N[ids]);y=f32(pairs['y'].reshape(-1,self.d))
        if self.transform is not None:y=f32(y@f32(self.transform))
        n=len(length);k=len(self.cx)
        labels=np.empty(n,dtype=np.int32);score=np.empty(n,dtype=np.float32);second=score.copy();raw=score.copy()
        _lib.assign_clusters(n,self.s,self.d,k,length,x,noise,y,self.cx,self.cy,self.vp,self.va,self.vt,self.prior,
                             labels,score,second,raw,self.threads,self.compdim,self.compnoise,1)
        labels=labels.reshape(-1,2);margin=(second-score).reshape(-1,2);raw=raw.reshape(-1,2)
        exposure=np.bincount(self.labels[pairs['id']],minlength=k)
        evidence={}
        for h,assigned in enumerate(labels):
            if np.min(margin[h])<3 or np.max(raw[h])>45:continue
            source=int(self.labels[pairs['id'][h]])
            for target in set(map(int,assigned)):
                if source==target:continue
                a,b=sorted((source,target));key=(a,b)
                if key not in evidence:evidence[key]=[0,0]
                evidence[key][0 if source==a else 1]+=1
        parent=np.arange(k);mass=np.bincount(self.labels,weights=self.L,minlength=k)
        def root(a):
            while parent[a]!=a:a=int(parent[a])
            return a
        merged=0
        for (a,b),counts in sorted(evidence.items(),key=lambda item:-sum(item[1])):
            if sum(counts)<4:continue
            fractions=[counts[0]/max(exposure[a],1),counts[1]/max(exposure[b],1)]
            if max(fractions)<.20:continue
            if min(counts)==0:
                source,target=(a,b) if counts[0] else (b,a)
                if max(fractions)<.35 or mass[source]>.6*mass[target]:continue
            ra,rb=root(a),root(b)
            if ra==rb:continue
            dx=self.cx[ra]-self.cx[rb];shift=dx.mean()
            pd=np.mean((dx-shift)**2)/(min(self.vp[ra],.025**2)+min(self.vp[rb],.025**2)+min(self.nc[ra],.06**2)+min(self.nc[rb],.06**2));ad=shift**2/(min(self.va[ra],.20**2)+min(self.va[rb],.20**2)+(min(self.nc[ra],.06**2)+min(self.nc[rb],.06**2))/self.s)
            if pd>1.2 or ad>2:continue
            member=np.flatnonzero((self.labels==a)|(self.labels==b))
            ix=member[self.L[member]>=5000]
            if len(ix)<20:ix=member[self.L[member]>=2000]
            direction=dx-shift
            if len(ix)>=20 and np.linalg.norm(direction)>.012:
                direction/=np.linalg.norm(direction)
                trial=two_modes(self.X[ix]@direction,self.N[ix]@(direction**2),np.clip(self.L[ix]/25000,.2,4).astype(float))
                if trial is not None and trial[0]>12 and trial[1]>2.5 and trial[3]>.08:continue
            if mass[ra]<mass[rb]:ra,rb=rb,ra
            parent[rb]=ra;merged+=1
        if merged:
            mapping=np.array([root(a) for a in range(k)],dtype=np.int32);self.labels=mapping[self.labels]
            log(f'Within-contig windows joined {merged} compatible components')

    def resolve_links(self,names,manifest):
        from bamlinks import read_links
        k=len(self.cx)
        if manifest=='-' or names is None or len(names)==0:return self.labels.copy()
        mass=np.bincount(self.labels,weights=self.L,minlength=k)
        target_bins=set()
        for a in range(k):
            if mass[a]>2500000:continue
            dx=self.cx-self.cx[a];shift=dx.mean(axis=1)
            pd=np.mean((dx-shift[:,None])**2,axis=1)/(self.vp+self.vp[a])
            ad=shift**2/(self.va+self.va[a])
            td=np.sum((self.cy-self.cy[a])**2,axis=1)/(self.vt+self.vt[a])
            similar=(pd<3)&(ad<8)&(td<12)&(mass>mass[a]*1.5)
            if similar.any():target_bins.add(a)
        target_mask=np.isin(self.labels,list(target_bins))
        uncertain=(self.second-self.score<5)|(self.raw>45)
        target_mask|=uncertain&(self.L>=1500)&(self.L<=10000)
        targets=np.flatnonzero(target_mask)
        if not len(targets):return self.labels.copy()
        if len(targets)>40000:
            priority=np.isin(self.labels[targets],list(target_bins))*10+np.minimum(self.L[targets]/10000,5)
            targets=targets[np.argsort(-priority,kind='stable')[:40000]]
        links,cost=read_links(manifest,names,targets)
        if not links:return self.labels.copy()
        log(f'Read {len(links):,} mate links from {cost/1e6:.1f} MB of indexed BAM windows')
        between={};within=np.zeros(k);total=np.zeros(k);neighbors={}
        for (i,j),count in links.items():
            if count<2:continue
            a=int(self.labels[i]);b=int(self.labels[j]);v=min(count,20)
            neighbors.setdefault(i,[]).append((j,v));neighbors.setdefault(j,[]).append((i,v))
            total[a]+=v;total[b]+=v
            if a==b:within[a]+=2*v;continue
            key=tuple(sorted((a,b)))
            if key not in between:between[key]=[0,0]
            between[key][0]+=v;between[key][1]+=1
        parent=np.arange(k)
        def root(a):
            while parent[a]!=a:a=int(parent[a])
            return a
        merged=0
        for (a,b),(support,edges) in sorted(between.items(),key=lambda kv:-kv[1][0]):
            if support<12 or edges<2:continue
            small=a if mass[a]<mass[b] else b
            if support/max(total[small],1)<.30:continue
            cross=total[small]-within[small]
            if support/max(cross,1)<.75:continue
            dx=self.cx[a]-self.cx[b];shift=dx.mean()
            pd=np.mean((dx-shift)**2)/(self.vp[a]+self.vp[b])
            ad=shift**2/(self.va[a]+self.va[b])
            td=np.sum((self.cy[a]-self.cy[b])**2)/(self.vt[a]+self.vt[b])
            if pd>2.5 or ad>8 or td>15:continue
            # Read pairs never override a statistically resolved strain profile.
            ix=np.flatnonzero(((self.labels==a)|(self.labels==b))&(self.L>=5000))
            direction=dx-shift
            if len(ix)>=14 and np.linalg.norm(direction)>.012:
                direction=direction/np.linalg.norm(direction)
                trial=two_modes(self.X[ix]@direction,self.N[ix]@(direction**2),np.clip(self.L[ix]/25000,.2,4).astype(float))
                if trial is not None and trial[0]>12 and trial[1]>2.5 and trial[3]>.08:continue
            ra,rb=root(a),root(b)
            if ra!=rb:
                if mass[ra]<mass[rb]:ra,rb=rb,ra
                parent[rb]=ra;merged+=1
        mapping=np.array([root(a) for a in range(k)],dtype=np.int32)
        result=mapping[self.labels]
        moved=0
        for i,adj in neighbors.items():
            if self.L[i]>10000 or (self.second[i]-self.score[i]>8 and self.raw[i]<35):continue
            votes={}
            for j,v in adj:
                lab=int(result[j]);votes[lab]=votes.get(lab,0)+v
            a,support=max(votes.items(),key=lambda kv:kv[1])
            if a==result[i] or support<5 or support/sum(votes.values())<.8:continue
            dx=self.X[i]-self.cx[a];inv=1/(self.N[i]+self.vp[a])
            common=np.sum(dx*inv)/np.sum(inv)
            pd=np.sum((dx-common)**2*inv)
            td=np.sum((self.Y[i]-self.cy[a])**2)/(self.vt[a]+self.compnoise/max(500,self.L[i]))
            if pd<16 and td<12:result[i]=a;moved+=1
        if merged or moved:log(f'Mate links joined {merged} components and resolved {moved} contigs')
        return result

    def prune(self):
        minmass=min(150000,max(50000,self.L.sum()*.001))
        mask=self.mass>=minmass
        # Retain a small population when it has a distinct, supported sample profile.
        major=np.flatnonzero(mask)
        count=np.bincount(self.labels,minlength=len(self.cx))
        for a in np.flatnonzero((~mask)&(self.mass>=60000)&(count>=3)):
            if not len(major):break
            dx=self.cx[major]-self.cx[a];dx-=dx.mean(axis=1)[:,None]
            separation=np.mean(dx**2,axis=1)/(self.vp[a]+self.vp[major]+.5*(self.nc[a]+self.nc[major]))
            if separation.min()>9:mask[a]=True
        if not mask.any():mask[np.argmax(self.mass)]=True
        removed=int((~mask).sum())
        if removed:
            self.keep(mask);self.assign();self.update()
        return removed

    def run(self,names=None,manifest="-"):
        self.seed();self.fit(6)
        self.prune();self.fit(6)
        for _ in range(10):
            merged=self.merge()
            if not merged:break
            log(f'Merged {merged} overlapping components');self.fit(4)
            self.prune()
        if self.calibrate_coverage():
            self.fit(5);self.prune()
            for _ in range(3):
                merged=self.merge()
                if not merged:break
                log(f'Merged {merged} components after uncertainty calibration');self.fit(4);self.prune()
        for _ in range(2):
            if not self.split():break
            self.fit(7)
        self.merge_copies()
        self.assign(satellite=True)
        self.resolve_windows()
        if names is not None and manifest!="-":return self.resolve_links(names,manifest)
        return self.labels.copy()

def cluster(L,T,C,V,threads,names=None,manifest="-",transform=None,pairs=None):
    return Model(L,T,C,V,threads,transform,pairs).run(names,manifest)
