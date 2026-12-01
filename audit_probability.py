#!/usr/bin/env python3
"""Numerical checks of the universal constants in the elementary Stein lemma."""
import json,math
import numpy as np
from scipy.integrate import quad
from scipy.stats import poisson

integral,error=quad(lambda p:p/math.sqrt(1-p),0,1)
assert abs(integral-4/3)<1e-10
assert 8/3<3
rows=[]
for lam in [.01,.1,1.,4.,10.,100.]:
    kmax=int(lam+15*math.sqrt(lam)+50)
    kk=np.arange(kmax+1)
    pk=poisson.pmf(kk,lam)
    shift=np.r_[0,pk[:-1]]
    tv=.5*float(np.sum(np.abs(pk-shift)))
    assert tv<=1/(2*math.sqrt(lam))+1e-12
    maxdiff=0.
    for r in range(kmax//2+1):
        f=np.zeros(kmax+1)
        for k in range(1,kmax+1):
            t=k-1
            if t<=r: value=poisson.cdf(t,lam)*poisson.sf(r,lam)
            else: value=poisson.cdf(r,lam)*poisson.sf(t,lam)
            f[k]=value/(lam*pk[t])
        f[0]=f[1]
        maxdiff=max(maxdiff,float(np.max(np.abs(np.diff(f)))))
    bound=min(1,3/math.sqrt(lam))
    assert maxdiff<=bound+1e-10
    rows.append({'lambda':lam,'poisson_shift_tv':tv,'shift_bound':1/(2*math.sqrt(lam)),
                 'threshold_stein_max_difference':maxdiff,'stein_bound':bound})
output={'integral_p_over_sqrt_1_minus_p':integral,'quadrature_error_estimate':error,
        'integral_exact':'4/3','twice_integral_exact':'8/3','rounding_bound':3,'cases':rows}
open('audit_probability.json','w').write(json.dumps(output,indent=2))
print(json.dumps(output,indent=2))
