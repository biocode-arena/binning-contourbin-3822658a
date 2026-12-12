"""Numerical features and original clustering operations for ContourBin."""
import ctypes
import mmap
import sys
from pathlib import Path
import numpy as np


def log(message):
    print('ContourBin: '+message,file=sys.stderr,flush=True)


def composition(features, lengths):
    n=len(lengths)
    selection=np.flatnonzero(lengths>=4000)
    if len(selection)<20:
        selection=np.argsort(-lengths)[:min(n,2000)]
    if len(selection)>20000:
        selection=np.random.default_rng(7).choice(selection,20000,replace=False)
    if len(selection)<8:
        # Isotropic transform is well-defined even for a one-contig assembly.
        x=np.sqrt((features[:,0]*lengths[:,None]+.25)/(lengths[:,None]+34)).astype(np.float32)
        return x, np.eye(136,dtype=np.float32), 136.0
    ell=lengths[selection].astype(float)
    leff=1/(1/np.maximum(ell,1)+1/100000)
    left=np.sqrt((features[selection,1]*ell[:,None]/2+.25)/(ell[:,None]/2+34))
    right=np.sqrt((features[selection,2]*ell[:,None]/2+.25)/(ell[:,None]/2+34))
    delta=(left-right)*np.sqrt(leff[:,None]/4)
    magnitude=np.sum(delta*delta,axis=1)
    cutoff=np.quantile(magnitude,.95)
    good=delta[magnitude<=max(cutoff,1e-12)]
    within=good.T@good/max(1,len(good))
    shrink=max(.15,136/(len(good)+136))
    scale=max(float(np.trace(within)/136),.001)
    within=(1-shrink)*within+np.eye(136)*scale*shrink
    value,vector=np.linalg.eigh(within)
    whitening=vector/np.sqrt(np.maximum(value,scale*.01))
    training=np.sqrt((features[selection,0]*ell[:,None]+.25)/(ell[:,None]+34)).astype(np.float32)
    a=training@whitening
    between=np.cov(a,rowvar=False,aweights=np.sqrt(np.maximum(ell,1)))
    value,vector=np.linalg.eigh(between)
    noise=np.median(1/leff)
    dimension=min(48,max(12,int(np.sum(value>noise*1.5))))
    reliability=np.sqrt(np.clip(1-noise/np.maximum(value[-dimension:],noise),.25,1))
    transform=(whitening@vector[:,-dimension:]*reliability).astype(np.float32)
    df=float(np.sum(reliability**2))
    log(f'composition projection: {dimension} coordinates, effective dimension {df:.1f}')
    def release_pages():
        mapping=getattr(features,'_mmap',None)
        if mapping is not None and hasattr(mapping,'madvise') and hasattr(mmap,'MADV_DONTNEED'):
            try:mapping.madvise(mmap.MADV_DONTNEED)
            except (OSError,ValueError):pass
    release_pages()
    projected=np.empty((n,dimension),np.float32)
    for start in range(0,n,16384):
        end=min(n,start+16384)
        length=lengths[start:end,None]
        x=np.sqrt((features[start:end,0]*length+.25)/(length+34)).astype(np.float32)
        projected[start:end]=x@transform
        release_pages()
    return projected,transform,df


class Model:
    def __init__(self,x,depth,variance,lengths,markers,edges,threads,df):
        self.x=np.ascontiguousarray(x,np.float32)
        self.length=np.ascontiguousarray(lengths,np.float64)
        self.c=np.ascontiguousarray(np.log(depth+.2),np.float32)
        noise=100*np.maximum(depth,np.minimum(variance,depth*5))/(np.maximum(lengths[:,None],1)*(depth+.2)**2)
        self.v=np.ascontiguousarray(noise+.0016+.001/(depth+.2),np.float32)
        self.depth=depth
        self.markers=markers
        self.edges=edges
        self.threads=threads
        self.df=df
        self.coverage_precision=100.0
        self.n,self.d=x.shape
        self.s=depth.shape[1]
        self.lib=ctypes.CDLL(str(Path(__file__).with_name('core.so')))
        fp=np.ctypeslib.ndpointer(dtype=np.float32,flags='C_CONTIGUOUS')
        dp=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        ip=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
        self.lib.assign_points.argtypes=[ctypes.c_int]*4+[fp,fp,fp,dp,fp,fp,fp,dp,ctypes.c_float,ctypes.c_float,ctypes.c_int,ip,ctypes.c_int,ip,fp,fp,fp,ctypes.c_int]
        self.lib.assign_points.restype=None
        self.lib.make_seeds.argtypes=[ctypes.c_int]*4+[fp,fp,fp,dp,fp,fp,fp,dp,ctypes.c_float,ctypes.c_float,ctypes.c_float,ctypes.c_int,ip]
        self.lib.make_seeds.restype=ctypes.c_int
        self.anchors=np.empty(0,np.int32)

    def centers_from_seeds(self,seeds):
        seeds=np.asarray(seeds,np.int32)
        self.anchors=seeds.copy()
        self.cx=self.x[seeds].copy()
        self.cc=self.c[seeds].copy()
        self.cv=self.v[seeds].copy()
        self.cl=self.length[seeds].copy()

    def candidates(self,indices):
        k=len(self.cx)
        if k<=256 or len(indices)<100:
            return np.empty((0,0),np.int32)
        from scipy.spatial import cKDTree
        # Two generic spatial indexes supply candidates for the custom likelihood.
        dd=min(16,self.d)
        cx=self.cx[:,-dd:]*50
        x=self.x[indices,-dd:]*50
        cc=self.cc
        c=self.c[indices]
        if self.s>1:
            cm=cc.mean(1,keepdims=True);m=c.mean(1,keepdims=True)
            cc=np.hstack(((cc-cm)*12,cm*6))
            c=np.hstack(((c-m)*12,m*6))
        else:
            cc=cc*8;c=c*8
        joint=cKDTree(np.hstack((cx,cc)))
        _,first=joint.query(np.hstack((x,c)),k=min(48,k),eps=.1,workers=self.threads)
        comp=cKDTree(cx)
        _,second=comp.query(x,k=min(16,k),eps=.1,workers=self.threads)
        coverage=cKDTree(cc)
        _,third=coverage.query(c,k=min(8,k),eps=.05,workers=self.threads)
        return np.ascontiguousarray(np.hstack((first,second,third)),np.int32)

    def assign(self,indices=None,top=4):
        if indices is None:
            indices=np.arange(self.n)
        indices=np.asarray(indices)
        n=len(indices);k=len(self.cx)
        result=np.empty((n,top),np.int32)
        cost=np.empty((n,top),np.float32)
        comp=np.empty((n,top),np.float32)
        cover=np.empty((n,top),np.float32)
        if not k:raise RuntimeError('No cluster centers')
        # Bound candidate-index memory for very fragmented assemblies.
        for start in range(0,n,20000):
            ix=indices[start:start+20000]
            cand=self.candidates(ix)
            self.lib.assign_points(len(ix),k,self.d,self.s,self.x[ix],self.c[ix],self.v[ix],self.length[ix],self.cx,self.cc,self.cv,self.cl,self.df,self.coverage_precision,cand.shape[1],cand,top,result[start:start+len(ix)],cost[start:start+len(ix)],comp[start:start+len(ix)],cover[start:start+len(ix)],self.threads)
        return result,cost,comp,cover

    def extend(self,indices,threshold=3.5,max_new=2000):
        indices=np.asarray(indices)
        if not len(indices):return 0
        k=len(self.cx)
        size=k+min(max_new,len(indices))
        cx=np.empty((size,self.d),np.float32);cx[:k]=self.cx
        cc=np.empty((size,self.s),np.float32);cc[:k]=self.cc
        cv=np.empty_like(cc);cv[:k]=self.cv
        cl=np.empty(size,np.float64);cl[:k]=self.cl
        chosen=np.empty(max_new,np.int32)
        count=self.lib.make_seeds(len(indices),k,self.d,self.s,self.x[indices],self.c[indices],self.v[indices],self.length[indices],cx,cc,cv,cl,self.df,self.coverage_precision,threshold,max_new,chosen)
        self.cx=cx[:k+count].copy();self.cc=cc[:k+count].copy();self.cv=cv[:k+count].copy();self.cl=cl[:k+count].copy()
        self.anchors=np.r_[self.anchors,indices[chosen[:count]]].astype(np.int32)
        return count

    def update(self,labels,fit=None):
        k=len(self.cx)
        use=(labels>=0)&(self.length>=1500)
        weights=np.minimum(self.length,200000)
        if fit is not None:
            weights=weights*np.minimum(1,2.5/np.maximum(fit,.1))
        weights=weights*use
        sums=np.bincount(np.maximum(labels,0),weights=weights,minlength=k)
        sizes=np.bincount(np.maximum(labels,0),weights=self.length*use,minlength=k)
        for j in range(self.d):
            value=np.bincount(np.maximum(labels,0),weights=weights*self.x[:,j],minlength=k)
            self.cx[:,j]=np.where(sums>0,value/np.maximum(sums,1),self.cx[:,j])
        for j in range(self.s):
            value=np.bincount(np.maximum(labels,0),weights=weights*self.c[:,j],minlength=k)
            self.cc[:,j]=np.where(sums>0,value/np.maximum(sums,1),self.cc[:,j])
        self.cl=np.maximum(sizes,1000)
        self.cv[:]=.0016

    def marker_counts(self,labels):
        k=len(self.cx);out=np.zeros((k,self.markers.shape[1]),np.int32)
        rows,fam=np.nonzero(self.markers)
        good=labels[rows]>=0
        np.add.at(out,(labels[rows[good]],fam[good]),1)
        return out

    def repair_markers(self,labels):
        """Resolve weak marker-bearing assignments before interpreting duplicate copies."""
        rows=np.flatnonzero(np.any(self.markers,axis=1)&(labels>=0))
        if len(rows)<2:return labels
        counts=self.marker_counts(labels)
        if not np.any(counts>1):return labels
        near,cost,_,_=self.assign(rows,top=8)
        number=np.sum(self.markers[rows]>0,axis=1)
        order=np.lexsort((-self.length[rows],-number))
        anchors=set(self.anchors[self.anchors>=0].tolist())
        labels=labels.copy()
        for iteration in range(3):
            changes=0
            for r in order:
                i=rows[r];old=int(labels[i]);genes=self.markers[i]>0
                if int(i) in anchors:continue
                where=np.flatnonzero(near[r]==old)
                if not len(where):continue
                oldcost=cost[r,where[0]]
                counts[old,genes]-=1
                overlap=int(np.sum(counts[old,genes]>0))
                best=old;best_score=oldcost+.25*overlap
                for j,c in zip(near[r],cost[r]):
                    if j<0 or c>cost[r,0]+1.5:continue
                    copies=int(np.sum(counts[j,genes]>0))
                    score=c+.25*copies
                    if copies<overlap and score<best_score-.05:
                        best=int(j);best_score=score
                counts[best,genes]+=1
                if best!=old:labels[i]=best;changes+=1
            if not changes:break
        return labels

    def fit(self,rounds=6,indices=None):
        labels=np.full(self.n,-1,np.int32)
        if indices is None:indices=np.flatnonzero(self.length>=1500)
        last=None
        for it in range(rounds):
            near,cost,_,_=self.assign(indices,top=2)
            labels[indices]=near[:,0]
            # Retain the independent marker-containing anchor of each bin.
            valid=self.anchors>=0
            labels[self.anchors[valid]]=np.arange(len(self.cx))[valid]
            fit=np.ones(self.n,np.float32);fit[indices]=cost[:,0]
            self.update(labels,fit)
            if last is not None and np.array_equal(labels,last):break
            last=labels.copy()
        return labels

    def initialize(self):
        counts=np.sum(self.markers>0,axis=0)
        common=np.quantile(counts,.85) if len(counts) else 0
        candidates=np.flatnonzero(counts>=max(2,common))
        if len(candidates):
            family=max(candidates,key=lambda f:np.mean(np.log(np.minimum(self.length[self.markers[:,f]>0],200000))))
            seeds=np.flatnonzero(self.markers[:,family]>0)
            seeds=seeds[np.argsort(-self.length[seeds],kind='stable')]
            self.centers_from_seeds(seeds)
            log(f'{len(seeds)} marker anchors from family {family+1}')
        else:
            long=np.flatnonzero(self.length>=max(2000,min(10000,np.quantile(self.length,.75))))
            if not len(long):long=np.array([np.argmax(self.length)])
            long=long[np.argsort(-self.length[long],kind='stable')]
            self.centers_from_seeds(long[:1])
            self.extend(long[1:],threshold=2.0,max_new=min(5000,len(long)))
            log(f'{len(self.cx)} composition/coverage anchors (sparse marker evidence)')
        labels=self.fit(5)
        reliable=np.flatnonzero((self.length>=10000)&(labels>=0))
        if len(reliable)>=25:
            shift=np.mean(self.c[reliable]-self.cc[labels[reliable]],axis=1)
            scatter=1.4826*np.median(np.abs(shift-np.median(shift)))
            sampling=np.median(np.mean(np.maximum(self.v[reliable]-.0016-.001/(self.depth[reliable]+.2),0),axis=1)/self.s)
            systematic=float(np.clip(scatter*scatter-sampling,.0016,.0144))
            self.coverage_precision=1/systematic
            log(f'calibrated common depth dispersion: {np.sqrt(systematic):.3f}')
            labels=self.fit(3)
        if len(candidates):
            total_markers=max(1,int(np.sum(self.markers>0)))
            counts=self.marker_counts(labels)
            duplicates=int(np.sum(np.maximum(counts-1,0)))
            if duplicates>=max(3,total_markers*.025):
                def objective(lab):
                    _,cost,_,_=self.assign(top=1)
                    dc=np.sum(np.maximum(self.marker_counts(lab)-1,0))/total_markers
                    fit=np.average(np.minimum(cost[:,0],12),weights=np.minimum(self.length,20000))
                    return float(fit+6*dc)
                best_score=objective(labels)
                state=(self.cx.copy(),self.cc.copy(),self.cv.copy(),self.cl.copy(),self.anchors.copy(),labels.copy())
                used=set(seeds.tolist())
                choices=[int(g) for g in candidates if g!=family and abs(int(np.sum(self.markers[:,g]>0))-len(seeds))<=max(1,len(seeds)*.05)]
                for trial in range(min(3,len(choices))):
                    alternate=max(choices,key=lambda g:sum(int(i) not in used for i in np.flatnonzero(self.markers[:,g]))+.05*np.mean(np.log(np.minimum(self.length[self.markers[:,g]>0],200000))))
                    choices.remove(alternate)
                    other=np.flatnonzero(self.markers[:,alternate]>0)
                    used.update(other.tolist())
                    self.centers_from_seeds(other)
                    alt_labels=self.fit(8)
                    score=objective(alt_labels)
                    if score<best_score:
                        best_score=score
                        state=(self.cx.copy(),self.cc.copy(),self.cv.copy(),self.cl.copy(),self.anchors.copy(),alt_labels.copy())
                self.cx,self.cc,self.cv,self.cl,self.anchors,labels=state
                log(f'checked alternate marker anchors after {duplicates} duplicate marker assignments')
        # Genomes lacking the selected marker can still establish their own bins.
        core_length=min(12000,max(2000,float(np.quantile(self.length,.9))))
        eligible=np.flatnonzero(self.length>=core_length)
        near,cost,comp,cover=self.assign(eligible,top=1)
        # A compositionally atypical island with the expected abundance is not
        # sufficient evidence for another organism. Require an independent
        # abundance discrepancy, a very large composition gap, or marker copies.
        counts=self.marker_counts(labels)
        duplication=np.sum((self.markers[eligible]>0)&(counts[near[:,0]]>1),axis=1)
        independent=(cover[:,0]>max(8,3*self.s))|(comp[:,0]>12)|(duplication>=2)
        outliers=eligible[(cost[:,0]>3.5)&independent]
        outliers=outliers[np.argsort(-self.length[outliers],kind='stable')]
        original=len(self.cx)
        added=self.extend(outliers,3.5,max_new=min(4000,len(outliers))) if len(outliers) else 0
        if added:
            # Short isolated repeats must not attract a sizeable genome merely
            # because their provisional composition estimate is uncertain.
            # Evaluate new-center support among the outliers themselves first.
            closest,_,_,_=self.assign(outliers,top=1)
            bp=np.bincount(closest[:,0],weights=self.length[outliers],minlength=len(self.cx))
            number=np.bincount(closest[:,0],minlength=len(self.cx))
            new=np.arange(original,len(self.cx))
            anchor=self.anchors[new]
            support=(self.length[anchor]>=12000)|((bp[new]>=50000)&(number[new]>=4))|(np.sum(self.markers[anchor]>0,axis=1)>=2)
            keep=np.r_[np.ones(original,bool),support]
            self.cx=self.cx[keep].copy();self.cc=self.cc[keep].copy();self.cv=self.cv[keep].copy();self.cl=self.cl[keep].copy();self.anchors=self.anchors[keep].copy()
            added=int(np.sum(support))
        if added:log(f'added {added} distant composition/coverage anchors')
        return self.fit(7)

    def split(self,labels):
        counts=self.marker_counts(labels)
        candidates=np.flatnonzero(np.sum(counts>1,axis=1)>=3)
        splits=0
        for k in candidates:
            counts_k=counts[k]
            present=counts_k[counts_k>0]
            multiplicity=int(np.median(np.sort(present)[-min(12,len(present)):]))
            multiplicity=min(multiplicity,12)
            if multiplicity<2:continue
            members=np.flatnonzero((labels==k)&(self.length>=1500))
            if len(members)<multiplicity*3:continue
            families=np.flatnonzero(counts_k>=multiplicity)
            family=max(families,key=lambda f:np.mean(np.log(np.minimum(self.length[members[self.markers[members,f]>0]],200000))))
            seed=members[self.markers[members,family]>0]
            seed=seed[np.argsort(-self.length[seed])][:multiplicity]
            local=Model(self.x[members],self.depth[members],np.zeros_like(self.depth[members]),self.length[members],self.markers[members],np.empty((0,3),np.int32),self.threads,self.df)
            local.c=self.c[members].copy();local.v=self.v[members].copy()
            local.coverage_precision=self.coverage_precision
            local.centers_from_seeds(np.searchsorted(members,seed))
            ll=local.fit(10)
            lc=local.marker_counts(ll)
            sizes=np.bincount(ll,weights=self.length[members],minlength=multiplicity)
            if np.min(sizes)<max(40000,.025*sizes.sum()):continue
            if np.min(np.sum(lc>0,axis=1))<3:continue
            before=np.sum(np.maximum(counts_k-1,0))
            after=np.sum(np.maximum(lc-1,0))
            if after>before*.55:continue
            separation=[]
            for a in range(multiplicity):
                for b in range(a):
                    dc=np.sum((local.cx[a]-local.cx[b])**2)/(self.df*(1/50000+4/min(sizes[a],sizes[b])))
                    dv=np.mean((local.cc[a]-local.cc[b])**2)/.01
                    separation.append(dc+dv*.3)
            if min(separation)<.6:continue
            new=len(self.cx)
            mapping=np.r_[k,np.arange(new,new+multiplicity-1)]
            labels[members]=mapping[ll]
            self.cx[k]=local.cx[0];self.cc[k]=local.cc[0];self.cv[k]=local.cv[0];self.cl[k]=local.cl[0]
            self.anchors[k]=seed[0]
            self.cx=np.r_[self.cx,local.cx[1:]];self.cc=np.r_[self.cc,local.cc[1:]]
            self.cv=np.r_[self.cv,local.cv[1:]];self.cl=np.r_[self.cl,local.cl[1:]]
            self.anchors=np.r_[self.anchors,seed[1:]].astype(np.int32)
            splits+=multiplicity-1
        if splits:log(f'marker duplication supported {splits} additional bins')
        return self.fit(5) if splits else labels

    def merge(self,labels):
        k=len(self.cx)
        if k<2:return labels
        counts=self.marker_counts(labels)
        memberships=counts>0
        # Candidate neighboring centers, evaluated with a stricter merge criterion.
        joint=np.hstack((self.cx[:,-min(16,self.d):]*50,self.cc*8))
        if k<=256:
            distances=np.sum((joint[:,None]-joint[None,:,:])**2,axis=2)
            neighbors=np.argsort(distances,axis=1)[:,:min(10,k)]
        else:
            from scipy.spatial import cKDTree
            _,neighbors=cKDTree(joint).query(joint,k=min(10,k),workers=self.threads)
        pairs=[]
        for a in range(k):
            for b in np.atleast_1d(neighbors[a]):
                b=int(b)
                if a>=b:continue
                common=int(np.sum(memberships[a]&memberships[b]))
                small=min(np.sum(memberships[a]),np.sum(memberships[b]))
                if common>max(1,int(small*.1)):continue
                dc=np.sum((self.cx[a]-self.cx[b])**2)/(self.df*(1/50000+4/min(self.cl[a],self.cl[b])))
                delta=self.cc[a]-self.cc[b]
                w=1/(self.cv[a]+self.cv[b]+.0009)
                qc=np.sum(w*delta**2)-np.sum(w*delta)**2/(self.coverage_precision+np.sum(w))
                distance=dc+2*qc/self.df
                if distance<.8 and qc<max(4,self.s*2):pairs.append((distance,a,b))
        root=np.arange(k)
        def find(a):
            while root[a]!=a:root[a]=root[root[a]];a=root[a]
            return a
        merged=0
        for dist,a,b in sorted(pairs):
            a,b=find(a),find(b)
            if a==b:continue
            common=int(np.sum(memberships[a]&memberships[b]))
            if common>max(1,int(min(np.sum(memberships[a]),np.sum(memberships[b]))*.1)):continue
            root[b]=a;memberships[a]|=memberships[b];merged+=1
        if not merged:return labels
        mapping=np.array([find(a) for a in range(k)])
        unique,remap=np.unique(mapping,return_inverse=True)
        good=labels>=0;labels[good]=remap[labels[good]]
        self.cx=self.cx[unique].copy();self.cc=self.cc[unique].copy();self.cv=self.cv[unique].copy();self.cl=self.cl[unique].copy()
        self.anchors=self.anchors[unique]
        self.update(labels)
        log(f'merged {merged} nearby bins with complementary markers')
        return self.fit(4)

    def finish(self,labels):
        near,cost,comp,cover=self.assign(top=4)
        labels=near[:,0].copy()
        assigned_cost=cost[:,0].copy()
        size=np.bincount(labels,weights=self.length,minlength=len(self.cx))
        # A small provisional cluster needs sequence or marker support to stand alone.
        supported=size>=50000
        counts=self.marker_counts(labels)
        supported|=np.sum(counts>0,axis=1)>=2
        if not np.any(supported):supported[np.argmax(size)]=True
        for col in range(1,4):
            bad=~supported[labels]
            candidate=near[:,col]
            take=bad&(candidate>=0)&supported[np.maximum(candidate,0)]&(cost[:,col]<5)
            labels[take]=candidate[take]
            assigned_cost[take]=cost[take,col]
        # Weak or extreme matches are left unbinned; isolated small satellites likewise.
        uncertain_short=(self.length<2000)&((assigned_cost>3)|((cost[:,1]-cost[:,0])<.5))
        labels[(assigned_cost>12)|(~supported[labels])|(self.length<1000)|uncertain_short]=-1
        # Exact end overlaps can resolve noisy short fragments and copy-number repeats.
        if len(self.edges):
            edges=self.edges
            a,b,ov=edges.T
            for iteration in range(3):
                votes={}
                for source,target,overlap in zip(np.r_[a,b],np.r_[b,a],np.r_[ov,ov]):
                    group=labels[source]
                    if group<0 or self.length[source]<4000 or self.length[target]>50000:continue
                    if assigned_cost[source]>4:continue
                    weight=min(3,self.length[source]/10000)*min(1,overlap/100)
                    v=votes.setdefault(int(target),{})
                    old=v.get(int(group),(0,0,0))
                    v[int(group)]=(old[0]+weight,old[1]+1,max(old[2],overlap))
                changed=0
                new=labels.copy()
                for i,v in votes.items():
                    best=max(v,key=lambda k:v[k][0]);weight,count,span=v[best]
                    total=sum(item[0] for item in v.values())
                    if weight<1 or weight<.8*total:continue
                    if count<2 and (span<100 or weight<2):continue
                    delta=self.c[i]-self.cc[best]
                    shift=float(np.mean(delta))
                    shape=float(np.mean((delta-shift)**2/(self.v[i]+self.cv[best]+.0025)))
                    if shape>6 or shift<-.9 or shift>2.5:continue
                    if self.length[i]>10000 and count<2:continue
                    if labels[i]!=best:new[i]=best;changed+=1
                labels=new
                if not changed:break
        return self.repair_markers(labels)

    def run(self):
        labels=self.initialize()
        labels=self.repair_markers(labels)
        self.update(labels)
        labels=self.split(labels)
        labels=self.merge(labels)
        return self.finish(labels)
