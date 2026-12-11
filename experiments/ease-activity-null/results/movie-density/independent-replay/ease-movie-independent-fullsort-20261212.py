import sys,json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.stats import t
sys.path.insert(0,'experiments/ease-activity-null')
from ranking import Scorer,Fold
from scoring import rank_block,library
p=Path('artifacts/ease-activity-null'); arch=p/'movie-density';rd=Path('experiments/ease-activity-null/results/movie-density');m=p/'movie-32m'
lock=json.loads((rd/'frozen.json').read_text()); B=sparse.load_npz(m/'empirical.npz').tocsr();X=sparse.load_npz(m/'train.npz').tocsr();H=sparse.load_npz(arch/'reserve/history.npz').tocsr();Y=sparse.load_npz(arch/'reserve/targets.npz').tocsr()
freq=np.bincount(X.indices,minlength=X.shape[1]);warm=np.flatnonzero(freq); f=freq[warm]; ncat=len(freq);n=H.shape[0]
deg,classes=np.unique(f,return_inverse=True);octs=np.floor(np.log2(f)).astype(int);ng=octs.max()+1; sg=sparse.csr_matrix((f.astype(float),(octs,warm)),shape=(ng,ncat));den=np.tile(np.bincount(octs,weights=f)[:,None],(1,ncat));den[octs,warm]-=f
P=B.maximum(0);P.eliminate_zeros();hd=np.zeros((n,len(deg)),np.float32);ho=np.zeros((n,ng),np.float32)
for u in range(n):
 ii=H.indices[H.indptr[u]:H.indptr[u+1]];vv=freq[ii];vv=vv[vv>0];hd[u]=np.bincount(np.searchsorted(deg,vv),minlength=len(deg));ho[u]=np.bincount(np.floor(np.log2(vv)).astype(int),minlength=ng)
ks=np.array([20,100,500],np.int32);dc=1/np.log2(np.arange(500)+2);idcg=np.r_[0,dc.cumsum()];cuts=[19,99,499];native={};cases=0
for level,K in [('yelp',107774),('movie',3144885)]:
 mag=np.sort(-B.data[B.data<0]);tau=mag[-K]
 D=B.copy();D.data=np.where(D.data<=-tau,-D.data,0);D.eliminate_zeros();mix=B.copy();mix.data[(mix.data<0)&(mix.data>-tau)]=0;mix.eliminate_zeros()
 tmp=(sg@D).toarray();E=np.divide(tmp,den,out=np.zeros_like(tmp),where=den>0).astype(np.float32)
 tables=[]
 for i in range(4):
  with np.load(arch/'references'/f'chain-{i}-128.npz') as f0:tables.append(f0[level])
 T=np.mean(tables,axis=0);fscale=lock['levels'][level]['scale'];sp=lock['levels'][level]
 a,c,_=sp['choices']['degree_null'];bbe=sp['choices']['plus_observed_residual'][2];chn=sp['choices']['nonzero_challenger']
 nr=lambda aa,gg,bb:('n',float(aa),float(gg),float(bb));lr=lambda rr:('l',*map(float,rr));off=nr(a,c*fscale,0)
 req={'native_selected':(off,nr(a,c*fscale,bbe)),'fixed175':(off,nr(a,c*fscale,1.75)),'nominated_nonzero_beta':(off,nr(a,c*fscale,chn[2])),'direct_native_beta':(off,nr(a,c*fscale,sp['direct_native']['beta'])),'full_minus_degree':(lr(sp['choices']['degree_null']),lr(sp['choices']['plus_observed_residual'])),'nominated_nonzero_rule_minus_degree':(lr(sp['choices']['degree_null']),lr(chn))}
 for dn in ('yelp','movie'):
  zz=lock['levels'][dn];aa,cc,_=zz['choices']['degree_null'];bb=zz['choices']['plus_observed_residual'][2];req['native_calibration_from_'+dn]=(nr(aa,cc*zz['scale'],0),nr(aa,cc*zz['scale'],bb))
 uniq=list(dict.fromkeys(v for tw in req.values() for v in tw));sc=Scorer(X,mix)
 assert np.array_equal(P.data,sc.positive.data) and np.array_equal(D.data,sc.negative.data) and np.array_equal(E,sc.mean)
 assert np.isclose(sc.scale(T),fscale,atol=1e-12,rtol=0)
 print('bank/background equality, rules',level,len(uniq),flush=True)
 def features(lo,hi):
  h=H[lo:hi];x=(h@P).toarray();z=(h@D).toarray();e=ho[lo:hi]@E;nn=np.zeros_like(x);fit=np.zeros_like(x);nn[:,warm]=(hd[lo:hi]@T.astype(np.float32))[:,classes];fit[:,warm]=(hd[lo:hi]@(fscale*T).astype(np.float32))[:,classes];return x,z,e,nn,fit
 out={ru:np.empty((n,3)) for ru in uniq}
 for lo in range(0,n,32):
  hi=min(lo+32,n);pos,magb,eb,nn,zs=features(lo,hi)
  for j,u in enumerate(range(lo,hi)):
   hist=H.indices[H.indptr[u]:H.indptr[u+1]];tar=Y.indices[Y.indptr[u]:Y.indptr[u+1]];truth=np.zeros(ncat,dtype=bool);truth[tar]=1;ideal=idcg[np.minimum(ks,len(tar))]
   for ru in uniq:
    kind,aa,cc,bb=ru;ref=nn[j] if kind=='n' else zs[j];delta=magb[j]-(nn[j] if kind=='n' else eb[j])
    s=pos[j]+np.float32(aa)*eb[j]+np.float32(cc)*ref+np.float32(bb)*delta;s[hist]=-np.inf
    it=np.argsort(-s,kind='stable')[:500];out[ru][u]=np.cumsum(truth[it]*dc)[cuts]/ideal
 with np.load(arch/'reserve-events.npz') as ar:
  for name,tw in req.items():
   our=np.stack([out[v] for v in tw]);saved=ar[level+'_'+name];delta=abs(our-saved)
   cases+=1;assert np.max(abs(our.mean(1)-saved.mean(1)))<2e-6
   maxes=delta.max(axis=(0,1));changed=np.sum(delta>1e-12,axis=(0,1));err=abs(our.mean(1)-saved.mean(1)).max()
   print(level,name,'per-user max',maxes,'change>1e-12',changed,'mean-max',err)
   if name in ('native_selected','fixed175') and maxes.max()>1e-12:
    cut=1 if maxes[1]>1e-12 else int(np.argmax(maxes));side,u=np.unravel_index(np.argmax(delta[:,:,cut]),(2,n));lo=u//32*32;hi=min(lo+32,n);kind,aa,cc,bb=tw[side]
    h=H[lo:hi];y=Y[lo:hi];em=sparse.csr_matrix(h.shape,dtype=np.float32);fold=Fold(h,y,em,em,np.arange(hi-lo))
    oo=out[tw[side]][lo:hi];old=saved[side,lo:hi]
    same=sc.evaluate(fold,T,1. if kind=='n' else fscale,[(aa,cc,bb)],ks,degree_centered=kind=='n')[:,0,:]
    pp,mm,ee,nt,zz=features(lo,hi);base=np.ascontiguousarray(pp+np.float32(aa)*ee);ref=nt if kind=='n' else zz;rr=np.ascontiguousarray(mm-(nt if kind=='n' else ee));lab=fold.labels(0,hi-lo)
    manual=rank_block(library(),base,ref,rr,lab,np.array([[cc,bb]],np.float32),ks)[:,0,:,0]
    print('same-thread check',level,name,'u',u,'cut',ks[cut],'sort-vs-kernel-on-identical-features',abs(oo-manual).max(),'sort-vs-ordinary-same-thread',abs(oo-same).max(),'same-thread-ordinary-vs-archive',abs(same-old).max())
  aa,bb=req['native_selected'];native[level]=out[bb]-out[aa]
I=native['yelp']-native['movie'];j=1;mean=I[:,j].mean();w=t.isf(.025,n-1)*I[:,j].std(ddof=1)/np.sqrt(n)
print('all end-to-end primary method total',n,cases,'independent I@100 CI',mean,mean-w,mean+w,flush=True)
