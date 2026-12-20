"""Exact Python port of judgeaudit R formulas (judge_design/audit/adjust)."""
import math
from statistics import NormalDist
def zval(conf): return NormalDist().inv_cdf(1-(1-conf)/2)
def design(se,sp,prev,hw_se,hw_sp,conf=0.95):
    z=zval(conf); np_=math.ceil(z*z*se*(1-se)/hw_se**2); nn=math.ceil(z*z*sp*(1-sp)/hw_sp**2)
    total=max(math.ceil(np_/prev),math.ceil(nn/(1-prev)))
    return dict(n_pos=np_,n_neg=nn,total_n=total,expected_pos=math.ceil(total*prev),expected_neg=total-math.ceil(total*prev))
def wilson(s,t,z):
    if t==0: return (float('nan'),)*3
    p=s/t; den=1+z*z/t; c=(p+z*z/(2*t))/den; h=(z/den)*math.sqrt(p*(1-p)/t+z*z/(4*t*t))
    return p,max(0,c-h),min(1,c+h)
def audit(tp,fn,fp,tn,conf=0.95):
    n=tp+fn+fp+tn; z=zval(conf); po=(tp+tn)/n; ph=(tp+fn)/n; pj=(tp+fp)/n
    pe=ph*pj+(1-ph)*(1-pj); k=(po-pe)/(1-pe) if pe<1 else float('nan')
    kse=math.sqrt(po*(1-po)/(n*(1-pe)**2)) if pe<1 else float('nan')
    return dict(n=n,agreement=po,kappa=k,kappa_lo=max(-1,k-z*kse),kappa_hi=min(1,k+z*kse),
      sens=wilson(tp,tp+fn,z),spec=wilson(tn,tn+fp,z),prev_human=ph,prev_judge=pj,
      paradox=bool(po>=0.8 and (ph<0.1 or ph>0.9 or pj<0.1 or pj>0.9) and po-k>0.2))
def adjust(apparent,se,sp,n_main,n_pos,n_neg,conf=0.95):
    z=zval(conf); J=se+sp-1
    if J<=0: return dict(valid=False)
    raw=(apparent+sp-1)/J; d_p=1/J; d_se=-raw/J; d_sp=(se-apparent)/J**2
    var=d_p**2*apparent*(1-apparent)/n_main+d_se**2*se*(1-se)/n_pos+d_sp**2*sp*(1-sp)/n_neg
    s=math.sqrt(var); cl=lambda v:min(1,max(0,v))
    return dict(valid=True,adjusted=cl(raw),raw=raw,se=s,lower=cl(raw-z*s),upper=cl(raw+z*s))
