"""Descriptive regional comparisons on independently represented trajectories.

Thresholds and minimum extents are researcher-supplied analytical conventions,
not significance tests or diagnostic cutoffs. Regions use finite adjacent edges;
an internal NaN splits a region. Representation interpolation remains available.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence
import numpy as np
from .representation import SupportedTrajectory


@dataclass(frozen=True)
class CohortReference:
    grid: np.ndarray
    values: np.ndarray
    defined: np.ndarray
    contributors: np.ndarray
    q25: np.ndarray
    q75: np.ndarray
    minimum_contributors: int


@dataclass(frozen=True)
class RegionalComparison:
    grid: np.ndarray
    difference: np.ndarray
    jointly_defined: np.ndarray
    supported_length: float
    coverage: float
    regions: list[dict]


def _grid(grid):
    x=np.asarray(grid,dtype=float)
    if x.ndim!=1 or len(x)<2 or not np.isfinite(x).all() or not (np.diff(x)>0).all():
        raise ValueError('A finite, strictly increasing one-dimensional grid is required.')
    return x


def _values(curve,grid):
    if not np.array_equal(curve.grid,grid):
        raise ValueError('All trajectories must use exactly the same grid.')
    y=np.asarray(curve.values,dtype=float);mask=np.asarray(curve.defined,dtype=bool)
    if y.shape!=grid.shape or mask.shape!=grid.shape:
        raise ValueError('Values and availability must match the grid shape.')
    return np.where(mask & np.isfinite(y),y,np.nan)


def build_reference(curves: Sequence[SupportedTrajectory], *, minimum_contributors: int) -> CohortReference:
    """Pointwise arithmetic mean and cohort IQR; never interpolate a missing mean.

    Contributor counts include represented/interpolated member values. Membership
    may change with position. IQR denotes cohort dispersion, not uncertainty of
    the mean or a healthy range. Use a disjoint reference or leave the evaluated
    participant out when that is required by the study design.
    """
    curves=list(curves)
    if not curves:raise ValueError('At least one reference member is required.')
    if (isinstance(minimum_contributors,bool) or not isinstance(minimum_contributors,(int,np.integer))
            or not 1<=minimum_contributors<=len(curves)):
        raise ValueError('minimum_contributors must be an integer between 1 and cohort size.')
    x=_grid(curves[0].grid);a=np.array([_values(c,x) for c in curves])
    counts=np.isfinite(a).sum(axis=0);defined=counts>=minimum_contributors
    mu=np.full(x.shape,np.nan);q25=mu.copy();q75=mu.copy()
    mu[defined]=np.nansum(a[:,defined],axis=0)/counts[defined]
    for j in np.flatnonzero(defined):
        q25[j],q75[j]=np.quantile(a[np.isfinite(a[:,j]),j],[.25,.75])
    return CohortReference(x.copy(),mu,defined,counts,q25,q75,int(minimum_contributors))


def find_regions(grid, difference, *, tolerance: float, minimum_extent: float) -> list[dict]:
    """Exact affine threshold crossings with signed means, extent and censoring.

    This ports the R2 region operator, retaining its numerical merge conventions.
    Strict exceedance of +tolerance or -tolerance is required. Extent uses the
    coordinate's units (percentage points or seconds); mean_difference is signed
    integral / extent, in the original channel units. Censoring flags identify
    boundaries imposed by the available domain, rather than threshold crossings.
    """
    x=_grid(grid);y=np.asarray(difference,dtype=float)
    if y.shape!=x.shape:raise ValueError('difference must match the grid shape.')
    if not np.isfinite(tolerance) or tolerance<0:raise ValueError('tolerance must be finite and nonnegative.')
    if not np.isfinite(minimum_extent) or minimum_extent<=0:raise ValueError('minimum_extent must be positive and finite.')
    y=np.where(np.isfinite(y),y,np.nan);found=[]
    for sign in [1,-1]:
        a,b=sign*y[:-1],sign*y[1:]
        ix=np.flatnonzero(np.isfinite(a)&np.isfinite(b)&(np.maximum(a,b)>tolerance))
        if not len(ix):continue
        left=x[ix].copy();right=x[ix+1].copy()
        low=a[ix]<=tolerance;high=b[ix]<=tolerance
        left[low]=x[ix[low]]+(tolerance-a[ix[low]])/(b[ix[low]]-a[ix[low]])*(x[ix[low]+1]-x[ix[low]])
        right[high]=x[ix[high]]+(tolerance-a[ix[high]])/(b[ix[high]]-a[ix[high]])*(x[ix[high]+1]-x[ix[high]])
        keep=right-left>1e-10;left=left[keep];right=right[keep]
        if not len(left):continue
        starts=np.r_[0,np.flatnonzero(abs(left[1:]-right[:-1])>=1e-8)+1]
        ends=np.r_[starts[1:]-1,len(left)-1]
        for left,right in zip(left[starts],right[ends]):
            if right-left+1e-9<minimum_extent:continue
            inside=(x>left)&(x<right);xx=np.r_[left,x[inside],right];yy=np.interp(xx,x,y)
            integral=float(np.sum(np.diff(xx)*(yy[:-1]+yy[1:])/2))
            eps=1e-7
            li=max(0,np.searchsorted(x,left-eps)-1);ri=min(len(x)-1,np.searchsorted(x,right+eps))
            found.append(dict(sign=sign,start=float(left),end=float(right),length=float(right-left),
                mean_difference=integral/(right-left),area=integral,
                left_censored=bool(left<=x[0]+eps or not np.isfinite(y[li])),
                right_censored=bool(right>=x[-1]-eps or not np.isfinite(y[ri]))))
    return sorted(found,key=lambda r:r['start'])


def compare_regions(first: SupportedTrajectory | CohortReference, second: SupportedTrajectory,
                    *, tolerance: float, minimum_extent: float) -> RegionalComparison:
    """Second minus first on joint support, with no additional interpolation.

    Pass CPET1 then CPET2, or reference then individual. Coverage is the length of
    finite adjacent edges divided by full grid extent, not the fraction of nodes.
    A valid result with zero regions is distinct from an unavailable comparison.
    """
    x=_grid(first.grid);a=_values(first,x);b=_values(second,x)
    joint=np.isfinite(a)&np.isfinite(b);d=np.where(joint,b-a,np.nan)
    length=float(np.diff(x)[joint[:-1]&joint[1:]].sum())
    regs=find_regions(x,d,tolerance=tolerance,minimum_extent=minimum_extent)
    return RegionalComparison(x.copy(),d,joint,length,length/(x[-1]-x[0]),regs)
