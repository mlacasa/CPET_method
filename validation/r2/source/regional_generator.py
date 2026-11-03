"""Frozen regional generator; exact manuscript replay requires restricted templates."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from core import *
CFG=json.loads((Path(__file__).resolve().parents[1]/"design/regional_specification.json").read_text(encoding="utf-8"))

def baseline(x,phase,scale,levels,amps,taus):
    x=np.asarray(x);u=x/PHASES[phase][0]
    if phase=='ramp':
        shape=.6*u+.4*np.maximum(u-.55,0)/.45
        return scale*(.25+levels[:,None]+amps[:,None]*shape[None,:])
    return scale*(.20+levels[:,None]+amps[:,None]*np.exp(-x[None,:]/taus[:,None]))


def bump(x,left,right):
    t=(np.asarray(x)-left)/(right-left)
    return np.where((t>0)&(t<1),.5-.5*np.cos(2*np.pi*t),0.)


def feature(x,phase,scale,kind,levels,amps,taus):
    hi=PHASES[phase][0];u=np.asarray(x)/hi
    if kind=='null':return np.zeros_like(u)
    if kind=='localized':return .30*scale*bump(u,.35,.65)
    if kind=='brief':return .30*scale*bump(u,.45,.55)
    if kind=='sustained':return .20*scale*np.ones_like(u)
    if kind=='high':return 1.2*scale*bump(u,.25,.75)
    if kind=='reversal':return .3*scale*(bump(u,.15,.45)-bump(u,.55,.85))
    if kind=='tau':
        return np.mean(baseline(x,phase,scale,levels,amps,taus*1.3)-baseline(x,phase,scale,levels,amps,taus),axis=0)
    raise ValueError(kind)


def simulate_one(phase,scenario,rep,stage,ts):
    grid=grid_for(phase); scale=CFG['scale'][phase];threshold=scale*CFG['threshold_fraction'];minlen=CFG['phases'][phase]['min_region_length']
    si=next(i for i,s in enumerate(CFG['scenarios']) if s['name']==scenario['name'])
    rng=np.random.default_rng(np.random.SeedSequence([CFG['seed'],0 if stage=='pilot' else 1,0 if phase=='ramp' else 1,si,rep]))
    pools={dg:[t for (pid,p),t in ts.items() if p==phase and t['diagnosis']==dg and len(t['x'])>=2 and np.ptp(t['x'])>0] for dg in ['CFS','LC']}
    n=CFG['synthetic_reference_n'];levels=rng.normal(0,.035,n);amps=rng.lognormal(-.5*.15**2,.15,n);taus=rng.lognormal(np.log(55)-.5*.10**2,.10,n)
    kind=scenario['feature'];truth_fn=lambda x:feature(x,phase,scale,kind,levels,amps,taus)
    predicted={m:[] for m in METHODS};event_aligned={m:[] for m in METHODS}
    reference_indices=rng.integers(len(pools['CFS']),size=n);individual_index=int(rng.integers(len(pools['LC'])))
    rejected=0;genuine_high_rejected=0;artifacts=0
    for j in range(n+1):
        is_ref=j<n;tp=pools['CFS'][reference_indices[j]] if is_ref else pools['LC'][individual_index]
        x=tp['x'].copy();native_mask=np.isfinite(tp['y']);delay=(2. if is_ref else 6.) if scenario.get('anchor_delay') and phase=='recovery' else 0.
        truex=x+delay
        if is_ref:y=baseline(truex,phase,scale,levels[j:j+1],amps[j:j+1],taus[j:j+1])[0]
        else:y=baseline(truex,phase,scale,levels,amps,taus).mean(axis=0)+truth_fn(truex)
        clean=y.copy();y+=rng.normal(0,scenario['noise']*scale,len(x));y[~native_mask]=np.nan
        if scenario.get('gap'):y[(x>=.43*PHASES[phase][0])&(x<=.57*PHASES[phase][0])]=np.nan
        if scenario.get('negative_artifacts') or scenario.get('positive_artifacts'):
            ix=np.flatnonzero(np.isfinite(y));ix=rng.choice(ix,max(1,int(.03*len(ix))),replace=False) if len(ix) else ix
            y[ix]=-scale if scenario.get('negative_artifacts') else y[ix]+2*scale;artifacts+=len(ix)
        rejected+=int((y<0).sum());genuine_high_rejected+=int(((clean>scale)&(y<0)).sum()) if kind=='high' else 0
        for method in METHODS:
            predicted[method].append(reconstruct(x,y,grid,method)[0])
            if scenario.get('anchor_delay'):event_aligned[method].append(reconstruct(truex,y,grid,method)[0])
    deltas={};own_coverage={};refcounts={}
    for m in METHODS:
        mu,counts=mean_reference(np.array(predicted[m][:-1]),24);deltas[m]=predicted[m][-1]-mu;refcounts[m]=counts
        if scenario.get('anchor_delay'):
            mu,_=mean_reference(np.array(event_aligned[m][:-1]),24);deltas[m+'-event']=event_aligned[m][-1]-mu
    common=np.logical_and.reduce([np.isfinite(deltas[m]) for m in METHODS])
    if scenario.get('anchor_delay'):common=np.logical_and.reduce([np.isfinite(v) for v in deltas.values()])
    rows=[];sens=[]
    for method,pred in deltas.items():
        own=np.isfinite(pred);own_cov=float(np.mean(own[:-1]&own[1:]))
        result=assess(grid,pred,truth_fn,common,threshold,minlen,scale)
        rows.append(dict(phase=phase,scenario=scenario['name'],replicate=rep,method=method,own_coverage=own_cov,qc_rejected=rejected,inserted_artifacts=artifacts,genuine_high_rejected=genuine_high_rejected,**result))
        if scenario['name'] in ['localized_noise','brief_feature','null_noise']:
            for fraction in [.025,.10]:
                for factor in [.5,1.,2.]:
                    z=assess(grid,pred,truth_fn,common,fraction*scale,minlen*factor,scale)
                    sens.append(dict(phase=phase,scenario=scenario['name'],replicate=rep,method=method,threshold_fraction=fraction,min_length_factor=factor,**z))
    example=[]
    if rep==0:
        fine=np.linspace(grid[0],grid[-1],(len(grid)-1)*10+1)
        truth=truth_fn(fine)
        for m,v in deltas.items():
            vv=expand(grid,v,fine)
            for k,x in enumerate(fine):example.append(dict(phase=phase,scenario=scenario['name'],method=m,x=x,truth=truth[k],estimate=vv[k],threshold=threshold))
    return rows,sens,example


def summaries(frame,keys,metrics):
    rows=[]
    for key,g in frame.groupby(keys,sort=False):
        if not isinstance(key,tuple):key=(key,)
        for metric in metrics:
            y=g[metric].dropna().to_numpy();n=len(y);sd=float(np.std(y,ddof=1)) if n>1 else np.nan
            mean=float(np.mean(y)) if n else np.nan;se=sd/np.sqrt(n) if n else np.nan
            rows.append(dict(zip(keys,key),metric=metric,n_evaluable=n,n_total=len(g),mean=mean,sd=sd,mcse=se,mc_low=mean-1.96*se,mc_high=mean+1.96*se))
    return pd.DataFrame(rows)
