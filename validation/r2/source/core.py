"""Frozen R2 numerical operators. Historical results are not recalculated with later fixes."""
import numpy as np
import pandas as pd
METHODS=["JMBE","Direct-linear"]
PHASES={"ramp":(100.,1.),"recovery":(180.,5.)}

def grid_for(phase):
    hi, step = PHASES[phase]
    return np.arange(0, hi+step/2, step)


def smooth(y):
    """Centred five-observation mean; NaN mask restored; finite values only."""
    y=np.asarray(y,float)
    if not len(y): return y.copy()
    good=np.isfinite(y)
    cs=np.r_[0.,np.cumsum(np.where(good,y,0.))]
    ns=np.r_[0,np.cumsum(good)]
    j=np.arange(len(y)); lo=np.maximum(0,j-2); hi=np.minimum(len(y),j+3)
    out=(cs[hi]-cs[lo])/np.maximum(ns[hi]-ns[lo],1)
    return np.where(good,out,np.nan)


def reconstruct(x,y,grid,method,window=True):
    """Both procedures share QC, smoothing and no endpoint extrapolation.
    JMBE rounds to grid centres before median aggregation. Direct-linear
    aggregates only exact repeated coordinates and interpolates directly.
    """
    y=np.array(y,float,copy=True); y[y<0]=np.nan
    z=smooth(y) if window else y
    x=np.asarray(x,float); ok=np.isfinite(x)&np.isfinite(z)&(x>=grid[0])&(x<=grid[-1])
    xx=x[ok]; yy=z[ok]
    if method=='JMBE': xx=np.round(xx/(grid[1]-grid[0]))*(grid[1]-grid[0])
    elif method!='Direct-linear': raise ValueError(method)
    out=np.full(len(grid),np.nan); occupied=np.zeros(len(grid),bool)
    if not len(xx): return out,occupied
    order=np.argsort(xx,kind='stable'); xx=xx[order]; yy=yy[order]
    coords,starts,counts=np.unique(xx,return_index=True,return_counts=True)
    values=yy[starts].copy()
    for k in np.flatnonzero(counts>1):
        a,n=starts[k],counts[k]; values[k]=np.median(yy[a:a+n])
    occupied=np.isin(grid,coords)
    if len(coords)>=2:
        inside=(grid>=coords[0])&(grid<=coords[-1])
        out[inside]=np.interp(grid[inside],coords,values)
    return out,occupied


def mean_reference(curves, minimum):
    a=np.asarray(curves); n=np.isfinite(a).sum(axis=0)
    out=np.nansum(a,axis=0)/np.maximum(n,1)
    out[n<minimum]=np.nan
    return out,n


def expand(grid, y, fine):
    """Piecewise-linear evaluation only on edges with finite endpoints."""
    index=np.clip(np.searchsorted(grid,fine,side='right')-1,0,len(grid)-2)
    a=y[index]; b=y[index+1]; f=(fine-grid[index])/(grid[index+1]-grid[index])
    out=np.where(np.isfinite(a)&np.isfinite(b),a+(b-a)*f,np.nan)
    # A finite knot is available even when the edge immediately to its right
    # is missing. Do not shorten a supported edge by one evaluation substep.
    knot=np.searchsorted(grid,fine)
    ix=np.minimum(knot,len(grid)-1)
    exact=(knot<len(grid))&np.isclose(fine,grid[ix],rtol=0,atol=1e-10)
    out[exact]=y[ix[exact]]
    return out


def regions(x,y,threshold,min_length):
    """Exact threshold crossings on finite affine edges; gaps always split runs."""
    x=np.asarray(x); y=np.asarray(y); found=[]
    for sign in [1,-1]:
        a,b=sign*y[:-1],sign*y[1:]
        ix=np.flatnonzero(np.isfinite(a)&np.isfinite(b)&(np.maximum(a,b)>threshold))
        if not len(ix): continue
        left=x[ix].astype(float).copy();right=x[ix+1].astype(float).copy()
        low=a[ix]<=threshold;high=b[ix]<=threshold
        left[low]=x[ix[low]]+(threshold-a[ix[low]])/(b[ix[low]]-a[ix[low]])*(x[ix[low]+1]-x[ix[low]])
        right[high]=x[ix[high]]+(threshold-a[ix[high]])/(b[ix[high]]-a[ix[high]])*(x[ix[high]+1]-x[ix[high]])
        keep=right-left>1e-10;left=left[keep];right=right[keep]
        if not len(left):continue
        starts=np.r_[0,np.flatnonzero(abs(left[1:]-right[:-1])>=1e-8)+1]
        ends=np.r_[starts[1:]-1,len(left)-1]
        pieces=zip(left[starts],right[ends])
        for left,right in pieces:
            if right-left+1e-9<min_length: continue
            inside=(x>left)&(x<right); xx=np.r_[left,x[inside],right]
            yy=np.interp(xx,x,y)
            integral=np.trapezoid(yy,xx)
            eps=1e-7
            li=max(0,np.searchsorted(x,left-eps)-1); ri=min(len(x)-1,np.searchsorted(x,right+eps))
            left_censored=left<=x[0]+eps or not np.isfinite(y[li])
            right_censored=right>=x[-1]-eps or not np.isfinite(y[ri])
            found.append(dict(sign=sign,start=float(left),end=float(right),length=float(right-left),mean_difference=float(integral/(right-left)),area=float(integral),left_censored=bool(left_censored),right_censored=bool(right_censored)))
    return sorted(found,key=lambda r:r['start'])


def region_mask(x, regs):
    out=np.zeros(len(x),int)
    for r in regs: out[(x>=r['start'])&(x<=r['end'])]=r['sign']
    return out


def interval_overlap(a,b):
    return max(0.,min(a['end'],b['end'])-max(a['start'],b['start'])) if a['sign']==b['sign'] else 0.


def assess(grid,pred,truth_fn,common,threshold,minlen,scale,fine_factor=10):
    fine=np.linspace(grid[0],grid[-1],(len(grid)-1)*fine_factor+1)
    p=expand(grid,pred,fine); truth=truth_fn(fine)
    support=expand(grid,np.where(common,1.,np.nan),fine)
    good=np.isfinite(p)&np.isfinite(support); p=np.where(good,p,np.nan)
    t=np.where(good,truth,np.nan)
    edge=good[:-1]&good[1:]; h=np.diff(fine)
    length=float(h[edge].sum())
    a=regions(fine,t,threshold,minlen); b=regions(fine,p,threshold,minlen)
    full=regions(fine,truth,threshold,minlen)
    true_length=sum(r['length'] for r in a); pred_length=sum(r['length'] for r in b)
    overlap=sum(interval_overlap(r,s) for r in a for s in b)
    pairs=sorted([(interval_overlap(r,s),i,j) for i,r in enumerate(a) for j,s in enumerate(b)],reverse=True)
    used_a=set(); used_b=set(); bounds=[]; amplitudes=[]
    for ov,i,j in pairs:
        if ov<=0 or i in used_a or j in used_b: continue
        used_a.add(i);used_b.add(j); r,s=a[i],b[j]
        if not(r['left_censored'] or s['left_censored']): bounds.append(abs(r['start']-s['start']))
        if not(r['right_censored'] or s['right_censored']): bounds.append(abs(r['end']-s['end']))
        amplitudes.append(abs(r['mean_difference']-s['mean_difference'])/scale)
    err=p-t
    mse=np.sum((err[:-1][edge]**2+err[:-1][edge]*err[1:][edge]+err[1:][edge]**2)*h[edge]/3)/length if length else np.nan
    return dict(rmse_scaled=float(np.sqrt(mse)/scale),coverage=length/(grid[-1]-grid[0]),true_regions=len(a),predicted_regions=len(b),full_true_regions=len(full),matched_regions=len(used_a),missed_regions=len(a)-len(used_a),boundary_error=float(np.mean(bounds)) if bounds else np.nan,boundary_count=len(bounds),amplitude_error_scaled=float(np.mean(amplitudes)) if amplitudes else np.nan,amplitude_count=len(amplitudes),true_length=true_length,predicted_length=pred_length,recovered_fraction=overlap/true_length if true_length else np.nan,false_length=max(0.,pred_length-overlap),false_fraction=max(0.,pred_length-overlap)/length if length else np.nan,any_false_region=int(pred_length>0) if not len(full) else np.nan)


def numerical_checks():
    checks=[]
    y=np.array([2.,np.nan,4.,8.,3.,5.,1.])
    np.testing.assert_allclose(smooth(y),pd.Series(y).rolling(5,center=True,min_periods=1).mean().where(np.isfinite(y)),equal_nan=True,atol=1e-12);checks.append('mean5_original_mask')
    g=np.arange(11,dtype=float)
    for m in METHODS:
        z,_=reconstruct(np.array([2.,4.,8.]),np.array([7.,7.,7.]),g,m)
        assert np.isnan(z[:2]).all() and np.isnan(z[9:]).all() and np.allclose(z[2:9],7);checks.append(m+'_constant_no_extrapolation')
    rr=regions(np.array([0.,1.,2.,3.,4.]),np.array([0.,2.,2.,2.,0.]),1.,1.)
    assert len(rr)==1 and rr[0]['start']==.5 and rr[0]['end']==3.5;checks.append('threshold_crossings_exact')
    rr=regions(np.arange(5.),np.array([2.,2.,np.nan,2.,2.]),1.,.5)
    assert len(rr)==2 and rr[0]['right_censored'] and rr[1]['left_censored'];checks.append('gaps_split_censor')
    a=assess(g,np.ones(11)*3,lambda x:np.ones_like(x)*3,np.ones(11,bool),1,2,1)
    assert a['rmse_scaled']==0 and a['false_length']==0 and a['recovered_fraction']==1;checks.append('known_difference_perfect')
    a=assess(g,np.zeros(11),lambda x:np.zeros_like(x),np.ones(11,bool),1,2,1)
    assert np.isnan(a['recovered_fraction']) and a['any_false_region']==0;checks.append('null_not_zero_denominator')
    e=expand(np.array([0.,1.,2.]),np.array([2.,2.,np.nan]),np.array([0.,.5,1.,1.5,2.]))
    np.testing.assert_allclose(e,[2.,2.,2.,np.nan,np.nan],equal_nan=True);checks.append('supported_terminal_knot_retained')
    return checks
