"""Synthetic paired and individual/reference regional comparisons; no clinical data."""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
from cpet_skeleton import transform_record,build_reference,compare_regions
from unequal_duration_example import synthetic_record


def bump(x,left,right):
    u=(np.asarray(x)-left)/(right-left)
    return np.where((u>0)&(u<1),.5-.5*np.cos(2*np.pi*u),0.)


def changed_record(duration,peak,seed):
    frame,markers=synthetic_record(duration,peak,151,91,seed)
    ramp=frame.time_s<=markers.peak_time_s
    x=100*frame.loc[ramp,'workload_w'].to_numpy()/peak
    frame.loc[ramp,'VCO2']+=240*bump(x,30,55)-180*bump(x,65,90)
    t=frame.loc[~ramp,'time_s'].to_numpy()-markers.recovery_anchor_s
    frame.loc[~ramp,'VCO2']+=240*bump(t,20,70)-180*bump(t,90,150)
    return frame,markers


def run(output_dir):
    out=Path(output_dir);out.mkdir(parents=True,exist_ok=True)
    first=synthetic_record(360,140,111,81,701);second=changed_record(540,180,702)
    individual=changed_record(420,160,703)
    represented=[transform_record(f,m,channels=['VCO2']) for f,m in [first,second,individual]]
    cohort=[]
    for j in range(30):
        f,m=synthetic_record(300+10*j,110+2*j,101+j,61+j,800+j)
        f['VCO2']+=float(j-14.5)*2
        cohort.append(transform_record(f,m,channels=['VCO2']))
    rows=[];curves=[];cases={}
    for phase,tolerance,minimum in [('ramp',43.925,5.),('recovery',46.155,10.)]:
        a,b,ind=[getattr(r,phase)['VCO2'] for r in represented]
        ref=build_reference([getattr(r,phase)['VCO2'] for r in cohort],minimum_contributors=24)
        for name,base,target in [('paired',a,b),('reference',ref,ind)]:
            result=compare_regions(base,target,tolerance=tolerance,minimum_extent=minimum)
            cases[name,phase]=(base,target,result,tolerance)
            for i,r in enumerate(result.regions):rows.append(dict(comparison=name,phase=phase,region=i+1,**r))
            for i,x in enumerate(result.grid):
                curves.append(dict(comparison=name,phase=phase,x=x,first=base.values[i],second=target.values[i],
                    difference=result.difference[i],available=bool(result.jointly_defined[i]),
                    contributors=int(ref.contributors[i]) if name=='reference' else None,
                    q25=ref.q25[i] if name=='reference' else np.nan,q75=ref.q75[i] if name=='reference' else np.nan))
    pd.DataFrame(rows).to_csv(out/'regions.csv',index=False)
    pd.DataFrame(curves).to_csv(out/'curves.csv',index=False)
    metadata={'data':'invented synthetic observations; not manuscript patient examples or validation rerun',
        'reference_n':30,'minimum_contributors':24,'units':{'channel':'mL/min','ramp':'percentage points of attained Wpeak','recovery':'seconds from recorded anchor'},
        'thresholds':'descriptive manuscript conventions, not clinical cutoffs',
        'paired_ramp_duration_s':[360,540],
        'comparisons':[dict(comparison=n,phase=p,coverage=c[2].coverage,regions=len(c[2].regions)) for (n,p),c in cases.items()]}
    (out/'summary.json').write_text(json.dumps(metadata,indent=2)+'\n',encoding='utf-8')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    for name in ['paired','reference']:
        fig,axes=plt.subplots(2,2,figsize=(9,6),layout='constrained')
        for col,phase in enumerate(['ramp','recovery']):
            base,target,result,tolerance=cases[name,phase];x=result.grid
            axes[0,col].plot(x,base.values,label='CPET1' if name=='paired' else 'Reference mean',color='#555555')
            axes[0,col].plot(x,target.values,label='CPET2' if name=='paired' else 'Individual',color='#0072B2')
            if name=='reference':axes[0,col].fill_between(x,base.q25,base.q75,color='#555555',alpha=.15,label='Cohort IQR')
            axes[0,col].set(title=phase.capitalize(),ylabel='Carbon dioxide output (mL/min)');axes[0,col].legend(fontsize=8)
            axes[1,col].plot(x,result.difference,color='black');axes[1,col].axhspan(-tolerance,tolerance,color='gray',alpha=.1)
            for r in result.regions:
                axes[1,col].axvspan(r['start'],r['end'],color='#009E73' if r['sign']>0 else '#CC79A7',alpha=.22)
            axes[1,col].axhline(0,color='gray',lw=.6)
            axes[1,col].set(ylabel='Second minus first (mL/min)',xlabel='Attained peak workload (%)' if phase=='ramp' else 'Time from recorded recovery anchor (s)')
        fig.savefig(out/(name+'.pdf'));fig.savefig(out/(name+'.png'),dpi=180);plt.close(fig)
    print(json.dumps(metadata,indent=2))
    return metadata


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=Path('regional_output'))
    run(parser.parse_args().output_dir)
