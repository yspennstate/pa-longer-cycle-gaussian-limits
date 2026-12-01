#!/usr/bin/env python3
"""Additional independent checks; imports exact enumeration primitives only."""
import json, math
from fractions import Fraction as F
from collections import Counter
import explore as e


def exact_mean_scan(ell,m,delta,ns):
    # Scan every beta variable, choosing or skipping it. This integrates the
    # actual finite monomial, rather than replacing it by a power kernel.
    totals={n:0.0 for n in ns}; a=m+delta; D=2*m+delta
    for edges in e.cycle_patterns(ell):
        inc=Counter(i for i,j in edges); out=Counter(j for i,j in edges)
        cuts=[sum(i<=r<j for i,j in edges) for r in range(ell+1)]
        slot_count=math.prod(math.prod(range(m-out[v]+1,m+1)) for v in range(1,ell+1))
        dp=[1.]+[0.]*ell
        for t in range(1,max(ns)+1):
            def moment(r,s):
                if t==1: return float(s==0)
                b=D*(t-1)-m; ab=a+b
                return math.prod(a+k for k in range(r))*math.prod(b+k for k in range(s))/math.prod(ab+k for k in range(r+s))
            nxt=[dp[r]*moment(0,cuts[r]) for r in range(ell+1)]
            for r in range(1,ell+1):
                nxt[r]+=dp[r-1]*moment(inc[r],cuts[r-1]-out[r])
            dp=nxt
            if t in totals: totals[t]+=slot_count*dp[ell]
    return totals


def triangle_recurrence(m,delta,ns):
    a,D=m+delta,2*m+delta; h=1.;g=0.;mu=0.;ans={}
    for k in range(2,max(ns)+1):
        mu+=m*m*(m-1)*g
        if k in ns: ans[k]=mu
        b=D*(k-1)-m; s=a+b
        r=b*(b+1)/(s*(s+1));u=a*(a+1)/(s*(s+1));v=a*b/(s*(s+1))
        g,h=r*g+v*h,r*h+u
    return ans


def main():
    output={}
    output['extra_exact']=[e.exact_audit(4,4,3,F(2)),e.exact_audit(4,4,2,F(1,10)),
                           e.exact_audit(3,4,2,F(1)),e.exact_audit(4,4,1,F(1))]
    output['finite_mean_scan']=[]
    for ell in (3,4,5):
        for delta in (1.,4.,20.):
            ns=[5,1000,10000,100000]
            values=exact_mean_scan(ell,2,delta,ns)
            exact=e.exact_audit(5,ell)['mean'] if delta==1 else None
            if exact: assert abs(values[5]-float(F(exact)))<1e-12
            if ell==3:
                recurrence=triangle_recurrence(2,delta,ns)
                for n in ns: assert abs(values[n]-recurrence[n])<1e-9
            output['finite_mean_scan'].append({'ell':ell,'m':2,'delta':delta,
              'kappa':float(e.coefficient(ell,2,delta)[0]),'exact_means':values,
              'last_log_slope':(values[100000]-values[10000])/math.log(10)})
    # Exact covariance counterexample to unconditional independence of disjoint cycles.
    ee=((1,3),(3,5),(5,7),(1,7));ff=((2,4),(4,6),(6,8),(2,8))
    cov=e.exact_moment(ee+ff,8,2,F(1))-e.exact_moment(ee,8,2,F(1))*e.exact_moment(ff,8,2,F(1))
    assert cov!=0
    output['disjoint_cycle_covariance']={'edges_left':ee,'edges_right':ff,'covariance':str(cov)}
    # Same slot, different target => joint probability zero, both positive separately.
    cc=((1,2),(2,3),(3,7),(1,7));dd=((4,5),(5,6),(6,7),(4,7))
    pp=e.exact_moment(cc+dd,7,2,F(1));assert pp>0
    output['categorical_conflict']={'cycles':(cc,dd),'shared_slot':'(7,0)',
       'targets':(1,4),'joint_probability':'0','expected_product_of_conditional_probabilities':str(pp)}
    # Uniform-attachment limit is elementary and checks the powers of a and D.
    output['uniform_limit']=[]
    for ell in (3,4,5,6):
        expected=0
        for ed in e.cycle_patterns(ell):
            inc=Counter(i for i,j in ed);out=Counter(j for i,j in ed)
            cuts=[sum(i<=r<j for i,j in ed) for r in range(1,ell)]
            expected+=F(math.prod(math.prod(range(2-out[v]+1,3)) for v in range(1,ell+1)))*F(2**(ell-1),math.prod(cuts))
        approx=e.coefficient(ell,2,F(10**9))[0]
        assert abs(float(approx/expected)-1)<1e-7
        output['uniform_limit'].append({'ell':ell,'coefficient':str(expected)})
    open('audit_extra.json','w').write(json.dumps(output,indent=2))
    print(json.dumps(output,indent=2))

if __name__=='__main__':main()
