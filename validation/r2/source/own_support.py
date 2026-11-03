"""Full-truth/own-support metrics extracted from the November replay."""
import numpy as np
import core

def full_truth_metrics(grid,pred,truth_fn,threshold,minimum,scale):
    c=vars(core)
    own=np.isfinite(pred)
    result=core.assess(grid,pred,truth_fn,own,threshold,minimum,scale)
    fine=np.linspace(grid[0],grid[-1],(len(grid)-1)*10+1);t=truth_fn(fine);p=c['expand'](grid,pred,fine);good=np.isfinite(p)
    truth_regs=c['regions'](fine,t,threshold,minimum);pred_regs=c['regions'](fine,p,threshold,minimum)
    full=sum(r['length'] for r in truth_regs);available=0.
    for r in truth_regs:
        left=np.maximum(fine[:-1],r['start']);right=np.minimum(fine[1:],r['end'])
        available+=float(np.maximum(0,right-left)[good[:-1]&good[1:]].sum())
    recovered=sum(c['interval_overlap'](a,b) for a in truth_regs for b in pred_regs)
    predicted=sum(r['length'] for r in pred_regs);false=max(0.,predicted-recovered);domain=grid[-1]-grid[0]
    assert -1e-7<=recovered<=available+1e-7 and available<=full+1e-7
    extra=dict(full_true_length=full,full_true_available_length=available,recovered_full_length=recovered,
               full_recovered_fraction=recovered/full if full else np.nan,full_available_missed_fraction=max(0.,available-recovered)/full if full else np.nan,
               full_unavailable_fraction=max(0.,full-available)/full if full else np.nan,
               recovered_of_available_fulltruth=recovered/available if available else np.nan,
               false_full_length=false,false_full_fraction_domain=false/domain,
               amplitude_error_mL_min=result['amplitude_error_scaled']*scale,
               any_false_region_full=int(predicted>0) if not full else np.nan)
    return dict(**result,**extra)
