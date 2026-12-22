import sys,json,time; sys.dont_write_bytecode=True
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent; V=D.parents[1]/'extreme_tail_20m'
sys.path.insert(0,str(V)); import etv,alt_nulls,fixedk
etv.LIB=D/'build'/'libscan.so'
K0=etv.K_REF; KG=etv.K_GRID
IONS={'Fe_II':('Fe',2),'Fe_I':('Fe',1),'Fe_III':('Fe',3),'Cr_I':('Cr',1),'Ti_I':('Ti',1)}
def lines(el,sp): return etv.canon.clean_lines(etv.canon.read_nist_csv(V.parents[1]/'data'/f'{el}_lines.csv'),ion=type(etv.ION)(sp))
def stats(Y,B,ell,k):
    m0,m1=fixedk.fit(Y,B,ell,k)[2:]; n=Y.shape[1]
    r=(Y-m1)/np.sqrt(np.maximum(m1,1e-9)); r=r-r.mean(1,keepdims=True)
    return np.stack([Y.sum(1),((Y-m0)**2/np.maximum(m0,1e-9)).sum(1)/(n-2),((Y-m1)**2/np.maximum(m1,1e-9)).sum(1)/(n-4),(r[:,1:]*r[:,:-1]).sum(1)/(r**2).sum(1)])
def main(name,N=100000,T=1000):
    i=list(IONS).index(name); L=lines(*IONS[name]); etv.load_lines=lambda:L
    S=alt_nulls.Setup(); sc=[etv.Scanner(r.ell) for r in S.res]
    obs=[s.scan(r.y,r.baseline,double=True) for s,r in zip(sc,S.res)]
    mx=np.array([o[0][0] for o in obs]); kb=np.array([KG[o[1][0]] for o in obs]); fx=np.array([o[2][0] for o in obs])
    out=dict(ion=name,lines=len(L),range=[float(L.wavenumber_cm.min()),float(L.wavenumber_cm.max())],best_k=kb.tolist(),max_dD=mx.tolist(),fixed_dD=fx.tolist())
    r=S.res[1]; be=fixedk.fit(r.y[None],r.baseline,r.ell,K0)[1][0]; out['amp_at_k0']=float(np.hypot(be[2],be[3]))
    be=fixedk.fit(r.y[None],r.baseline,r.ell,kb[1])[1][0]; out['amp_at_best']=float(np.hypot(be[2],be[3]))
    q=L[(L.wavenumber_cm>=5722)&(L.wavenumber_cm<=49970)]; out['common_range_k']=[]
    for b in etv.BINS:
        rr=etv.Resolution(q,b); o=etv.Scanner(rr.ell).scan(rr.y,rr.baseline,double=True); out['common_range_k'].append(float(KG[o[1][0]]))
    etv.K_REF=float(kb[1]); f=alt_nulls.fit_lgcp(S); etv.K_REF=K0; f.pop('grid'); out['cox']=f
    J=etv.JointPoisson(S.res)
    for m,model in enumerate(('poisson','cox')):
        e=np.zeros((2,3)); hi=np.zeros(3); fk=[]
        for bt in range(N//T):
            g=etv.rng_for(9000+10*i+m,bt)
            Y=J.draw(g,T) if m==0 else alt_nulls.cox_counts(S,g,T,f['s'],f['L'])
            for b in range(3):
                M,_,F=sc[b].scan(Y[b],S.res[b].baseline if m==0 else etv.baseline_of(Y[b]))
                e[0,b]+=(F>=fx[b]).sum(); e[1,b]+=(M>=mx[b]).sum(); hi[b]=max(hi[b],M.max())
                if b==1: fk.append(F)
        out[model]=dict(N=N,p_fixed=((e[0]+1)/(N+1)).tolist(),p_any=((e[1]+1)/(N+1)).tolist(),largest=hi.tolist())
        crit=float(np.quantile(np.concatenate(fk),1-.00625)); out[model]['crit_fixed_160']=crit
    g=etv.rng_for(9000+10*i+5,0); T2=2000; w=S.cell; c=S.lo+w*(np.arange(alt_nulls.FINE)+.5)
    lam=S.envelope*np.exp(alt_nulls.ou_field(g,T2,f['s'],f['L'],w)-.5*f['s']**2)
    h=np.exp(.2613*np.cos(K0*c[None]-g.uniform(0,2*np.pi,(T2,1)))); lam=lam*h/h.mean(1,keepdims=True)
    Y=alt_nulls.fine_to_bins(g.poisson(lam))[1]; F=sc[1].scan(Y,etv.baseline_of(Y))[2]; out['power_cox']=float((F>=out['cox_' if 0 else 'cox']['crit_fixed_160'] if 'crit_fixed_160' in out['cox'] else 0).mean())
    ok=0; g=etv.rng_for(9000+10*i+6,0); Y=alt_nulls.cox_counts(S,g,2000,f['s'],f['L']); bad=[]
    for b,r in enumerate(S.res):
        s=stats(Y[b],etv.baseline_of(Y[b]),r.ell,kb[1]); o=stats(r.y[None],r.baseline,r.ell,kb[1])[:,0]
        lo,hi=np.quantile(s,[.025,.975],axis=1); t=(o>=lo)&(o<=hi); ok+=int(t.sum()); bad+=[f'{r.bins}:{n}' for n,z in zip(('lines','disp0','disp1','acf1'),t) if not z]
    out['adequacy_of_12']=ok; out['adequacy_fail']=bad
    out['cox_fit']={k:f[k] for k in('s','L','loss')}
    np.savez(D/f'{name}.npz',curve=np.array([s.scan(r.y,r.baseline,double=True,curves=True)[3][0] for s,r in zip(sc,S.res)]),k=KG)
    (D/f'{name}.json').write_text(json.dumps(out,indent=1)); print(name,'done',flush=True)
if __name__=='__main__':
    (D/'build').mkdir(exist_ok=True)
    if sys.argv[1]=='build': etv.build_kernel()
    else: main(sys.argv[1])
