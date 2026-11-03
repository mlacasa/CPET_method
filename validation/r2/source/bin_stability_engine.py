"""Repeated-observation bin identification, with independent latent clusters."""
import numpy as np
from core import smooth, reconstruct, mean_reference, regions, region_mask, expand, interval_overlap

SEED=2026102504
METHODS=['JMBE','Direct-linear']
PATTERNS=['no_change','broad','brief','near_tolerance','nearby_regions','sign_reversal']
PROFILES=['same_duration','variable_duration','dense_sampling','sparse_sampling','high_noise','internal_gap','plateau']
CASES=[(p,o) for p in PATTERNS for o in PROFILES]
GRID=np.arange(101.)
DOMAIN=np.arange(20.,96.)
SCALE=1000.
THRESHOLD=50.
MINLEN=5.
REPEATS=12


def fast_reconstruct(x,y,method):
    """Same operator as core.reconstruct, vectorized exact group medians."""
    y=np.array(y,float,copy=True);y[y<0]=np.nan
    z=smooth(y);x=np.asarray(x,float)
    ok=np.isfinite(x)&np.isfinite(z)&(x>=0)&(x<=100)
    xx=x[ok];yy=z[ok]
    if method=='JMBE':xx=np.round(xx)
    elif method!='Direct-linear':raise ValueError(method)
    out=np.full(101,np.nan)
    if len(xx)==0:return out
    order=np.argsort(xx,kind='stable');xx=xx[order];yy=yy[order]
    coords,starts,counts=np.unique(xx,return_index=True,return_counts=True)
    if np.any(counts>1):
        group=np.repeat(np.arange(len(counts)),counts)
        within=yy[np.lexsort((yy,group))]
        vals=(within[starts+(counts-1)//2]+within[starts+counts//2])/2
    else:vals=yy
    if len(coords)>=2:
        inside=(GRID>=coords[0])&(GRID<=coords[-1])
        out[inside]=np.interp(GRID[inside],coords,vals)
    return out


def bump(x,a,b):
    z=(np.asarray(x)-a)/(b-a)
    return np.where((z>0)&(z<1),.5*(1-np.cos(2*np.pi*z)),0.)


def feature(x,pattern,shift):
    x=np.asarray(x)-shift
    if pattern=='no_change':return np.zeros_like(x)
    if pattern=='broad':return 300*bump(x,40,70)
    if pattern=='brief':return 300*bump(x,50.5,59.5)
    if pattern=='near_tolerance':return 60*bump(x,40,70)
    if pattern=='nearby_regions':return 300*(bump(x,42,53)+bump(x,56,67))
    if pattern=='sign_reversal':return 300*(bump(x,40,55)-bump(x,60,75))
    raise ValueError(pattern)


def baseline(x,level,amp):
    u=np.asarray(x)/100
    return SCALE*(.3+level+amp*(.6*u+.4*np.maximum(u-.55,0)/.45))


def latent(case,unit,stage):
    rng=np.random.default_rng(np.random.SeedSequence([SEED,stage,case,unit,0]))
    levels=rng.normal(0,.02,30);amps=rng.lognormal(-.5*.12**2,.12,30)
    return np.r_[levels,levels.mean()],np.r_[amps,amps.mean()],rng.uniform(-2.5,2.5)


def observe(case,unit,repeat,stage,levels,amps,shift):
    pattern,profile=CASES[case]
    rng=np.random.default_rng(np.random.SeedSequence([SEED,stage,case,unit,repeat+1]))
    duration=np.full(31,600.) if profile=='same_duration' else rng.uniform(300,900,31)
    cadence=1. if profile=='dense_sampling' else 6. if profile=='sparse_sampling' else 3.
    noise=150. if profile=='high_noise' else 50.
    curves={m:[] for m in METHODS};density=[];occupied=[];holds=[]
    for j,T in enumerate(duration):
        time=np.arange(cadence,T-cadence*.25,cadence)
        time=time+rng.uniform(-.35,.35,len(time))*cadence
        time=np.r_[0.,time[(time>0)&(time<T)],T]
        z=time/T
        hold=rng.uniform(.05,.2) if profile=='plateau' else 0.
        x=np.interp(z,[0,.45,.45+hold,1],[15,55,55,100]) if hold else 15+85*z
        y=baseline(x,levels[j],amps[j])
        if j==30:y=y+feature(x,pattern,shift)
        y=y+rng.normal(0,noise,len(y))
        if profile=='internal_gap':y[(x>=48)&(x<=56)]=np.nan
        density.append(np.isfinite(y).sum()/85)
        occupied.append(np.isin(DOMAIN,np.unique(np.round(x[np.isfinite(y)]))).mean())
        holds.append(hold*T)
        for method in METHODS:curves[method].append(fast_reconstruct(x,y,method))
    result={}
    for method in METHODS:
        ref,n=mean_reference(curves[method][:30],24)
        result[method]=np.array(curves[method][30])-ref
    return result,dict(mean_duration_s=float(duration.mean()),individual_duration_s=float(duration[-1]),mean_native_per_pp=float(np.mean(density)),individual_occupied_bin_fraction=float(occupied[-1]),mean_hold_s=float(np.mean(holds)))


def match_boundary_error(truth,pred):
    pairs=sorted([(interval_overlap(a,b),i,j) for i,a in enumerate(truth) for j,b in enumerate(pred)],reverse=True)
    useda=set();usedb=set();errors=[]
    for ov,i,j in pairs:
        if ov<=0 or i in useda or j in usedb:continue
        useda.add(i);usedb.add(j);a=truth[i];b=pred[j]
        for edge,censored in [('start','left_censored'),('end','right_censored')]:
            if not(a[censored] or b[censored]):errors.append(abs(a[edge]-b[edge]))
    return (float(np.mean(errors)) if errors else np.nan,len(errors),len(truth)-len(useda))


def signed_jaccard(a,b):
    avail=(a!=-9)&(b!=-9)
    a=a[avail];b=b[avail]
    correct=np.sum((a==b)&(a!=0))
    union=np.sum(a!=0)+np.sum(b!=0)-correct
    return correct/union if union else np.nan


def summarize_repeats(labels,true_labels):
    labels=np.asarray(labels);R=len(labels);nonzero=true_labels!=0
    correct=(labels==true_labels)&nonzero[None,:]
    count=correct.sum(axis=0)
    repeatability=float(np.mean(count[nonzero]*(count[nonzero]-1)/(R*(R-1)))) if nonzero.any() else np.nan
    pairs=[signed_jaccard(labels[i],labels[j]) for i in range(R) for j in range(i+1,R)]
    pair_values=np.array(pairs)
    empty=np.array([np.sum((labels[i]!=0)&(labels[i]!=-9))==0 and np.sum((labels[j]!=0)&(labels[j]!=-9))==0 for i in range(R) for j in range(i+1,R)])
    return dict(correct_bin_repeatability=repeatability,selection_jaccard=float(np.nanmean(pair_values)) if np.isfinite(pair_values).any() else np.nan,empty_pair_fraction=float(empty.mean()),jaccard_evaluable_pairs=int(np.isfinite(pair_values).sum()))


def cluster(case,unit,stage,repeats=REPEATS,capture=False):
    pattern,profile=CASES[case];levels,amps,shift=latent(case,unit,stage)
    fine=np.linspace(20,95,7501)
    true_values=feature(fine,pattern,shift)
    true_regs=regions(fine,true_values,THRESHOLD,MINLEN)
    true_labels=region_mask(DOMAIN,true_regs);true_count=np.sum(true_labels!=0)
    # Fixed known regions for magnitude estimation, not detected-region bounds.
    windows=[np.linspace(r['start'],r['end'],101) for r in true_regs]
    truth_windows=[feature(w,pattern,shift) for w in windows]
    obs=[];labels={m:[] for m in METHODS};example=[]
    for repeat in range(repeats):
        predictions,design=observe(case,unit,repeat,stage,levels,amps,shift)
        native={m:predictions[m][20:96] for m in METHODS}
        common=np.logical_and.reduce([np.isfinite(v) for v in native.values()])
        for method in METHODS:
            pred=np.where(common,native[method],np.nan)
            regs=regions(DOMAIN,pred,THRESHOLD,MINLEN)
            label=region_mask(DOMAIN,regs);label[~common]=-9;labels[method].append(label)
            correct=(label==true_labels)&(true_labels!=0)&common
            false=(label!=0)&(label!=true_labels)&common
            boundary,bc,missed=match_boundary_error(true_regs,regs)
            area_errors=[];mean_bias=[];peak_errors=[];lens=[]
            for w,truth in zip(windows,truth_windows):
                p=expand(DOMAIN,pred,w)
                if np.isfinite(p).all():
                    error=np.trapezoid(p-truth,w)
                    length=w[-1]-w[0]
                    area_errors.append(abs(error));mean_bias.append(error);lens.append(length)
                    sign=1 if np.trapezoid(truth,w)>0 else -1
                    peak_errors.append((np.max(sign*p)-np.max(sign*truth))/SCALE)
            magnitude=sum(area_errors)/(SCALE*sum(lens)) if lens else np.nan
            row=dict(case=case,pattern=pattern,profile=profile,unit=unit,repeat=repeat,method=method,
                recall_bins=float(correct.sum()/np.sum((true_labels!=0)&common)) if np.any((true_labels!=0)&common) else np.nan,
                full_true_bin_recall=float(correct.sum()/true_count) if true_count else np.nan,
                false_selection_fraction=float(false.sum()/common.sum()) if common.any() else np.nan,
                true_signed_jaccard=signed_jaccard(label,true_labels),selected_bins=int(np.sum((label!=0)&common)),
                available_bins=int(common.sum()),own_available_bins=int(np.isfinite(native[method]).sum()),true_bins=int(true_count),
                coverage=float(common.mean()),magnitude_error_scaled=magnitude,
                true_interval_mean_bias_scaled=sum(mean_bias)/(SCALE*sum(lens)) if lens else np.nan,
                peak_bias_scaled=float(np.mean(peak_errors)) if peak_errors else np.nan,
                magnitude_windows=len(lens),boundary_error_pp=boundary,boundary_count=bc,missed_regions=missed,
                any_false_selection=int(false.any()),**design)
            obs.append(row)
            if capture and repeat==0:
                for j,x in enumerate(DOMAIN):example.append(dict(case=case,pattern=pattern,profile=profile,unit=unit,method=method,x=x,truth=feature(np.array([x]),pattern,shift)[0],estimate=pred[j],true_label=int(true_labels[j]),selected_label=int(label[j])))
    summaries=[];freq=[]
    import pandas as pd
    df=pd.DataFrame(obs)
    for method in METHODS:
        q=df[df.method==method];row=dict(case=case,pattern=pattern,profile=profile,unit=unit,method=method,shift_pp=shift,repeats=repeats,**summarize_repeats(labels[method],true_labels))
        for metric in ['recall_bins','full_true_bin_recall','false_selection_fraction','true_signed_jaccard','magnitude_error_scaled','true_interval_mean_bias_scaled','peak_bias_scaled','boundary_error_pp','missed_regions','any_false_selection','coverage','own_available_bins','selected_bins','mean_native_per_pp','individual_occupied_bin_fraction','mean_duration_s','mean_hold_s']:
            row[metric]=float(q[metric].mean()) if q[metric].notna().any() else np.nan
        summaries.append(row)
        arr=np.array(labels[method])
        if capture:
            for j,x in enumerate(DOMAIN):
                n=int(np.sum(arr[:,j]!=-9));freq.append(dict(case=case,pattern=pattern,profile=profile,unit=unit,method=method,x=x,true_label=int(true_labels[j]),available_repeats=n,positive_count=int(np.sum(arr[:,j]==1)),negative_count=int(np.sum(arr[:,j]==-1)),positive_frequency=float(np.sum(arr[:,j]==1)/n) if n else np.nan,negative_frequency=float(np.sum(arr[:,j]==-1)/n) if n else np.nan))
    return obs,summaries,freq,example


def checks():
    passed=[]
    rng=np.random.default_rng(54321)
    for case in range(30):
        x=np.sort(rng.uniform(0,100,250));x[80:110]=x[80];y=rng.normal(500,200,250);y[rng.random(250)<.1]=np.nan;y[0]=-1
        if case%2:x=np.round(x,1)
        for method in METHODS:
            np.testing.assert_allclose(fast_reconstruct(x,y,method),reconstruct(x,y,GRID,method)[0],atol=1e-10,rtol=1e-12,equal_nan=True)
    passed.append('fast_group_medians_match_original_operator_60_cases')
    truth=np.array([0,1,1,0,-1,0])
    exact=np.tile(truth,(4,1));m=summarize_repeats(exact,truth)
    assert m['correct_bin_repeatability']==1 and m['selection_jaccard']==1
    passed.append('perfect_identification_and_repeatability')
    wrong=np.zeros_like(exact);m=summarize_repeats(wrong,truth)
    assert m['correct_bin_repeatability']==0 and np.isnan(m['selection_jaccard']) and m['empty_pair_fraction']==1
    passed.append('stable_empty_selection_not_success')
    opposite=-exact;m=summarize_repeats(opposite,truth)
    assert m['correct_bin_repeatability']==0 and m['selection_jaccard']==1
    passed.append('stable_wrong_sign_not_correct_repeatability')
    assert np.isnan(summarize_repeats(wrong,np.zeros(6,int))['correct_bin_repeatability'])
    passed.append('null_control_not_scored_as_pattern_recovery')
    return passed
