#!/usr/bin/env python3
"""Reproducible exact and numerical audit for pa-cycle-clt. No fitted data."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from collections import Counter, defaultdict
from functools import lru_cache
import math, json, argparse, random, time
import numpy as np
from scipy.special import gammaln


def rising(a, r):
    ans = F(1)
    for k in range(r): ans *= a+k
    return ans


def cycles(vertices):
    """Each unoriented Hamilton cycle exactly once: minimum first, reversal removed."""
    vertices = tuple(vertices)
    first = min(vertices)
    for tail in permutations(v for v in vertices if v != first):
        if tail[0] < tail[-1]:
            walk = (first,)+tail
            yield tuple(sorted(tuple(sorted((walk[k],walk[(k+1)%len(walk)])))
                               for k in range(len(walk))))


def cycle_patterns(ell): return list(cycles(range(1,ell+1)))


def coefficient(ell, m, delta):
    D, a = 2*m+delta, m+delta
    eta = delta/D
    total = 0
    rows = []
    for edges in cycle_patterns(ell):
        inc = Counter(i for i,j in edges)
        out = Counter(j for i,j in edges)
        A = math.prod(rising(a,inc[v])*math.prod(range(m-out[v]+1,m+1))/D**inc[v]
                      for v in range(1,ell+1))
        cuts = [sum(i<=r<j for i,j in edges) for r in range(1,ell)]
        term = A/math.prod(eta*b/2 for b in cuts)
        total += term
        rows.append((edges, cuts, sum(inc[v]==2 for v in inc), term))
    return total, rows


def theta_monomial(edges, n):
    aa, bb = [0]*(n+1), [0]*(n+1)
    for i,j in edges:
        if i>=2: aa[i] += 1
        for t in range(i+1,j): bb[t] += 1
    return aa,bb


def exact_moment(edges, n, m, delta):
    aa,bb = theta_monomial(edges,n)
    a, D = m+delta, 2*m+delta
    ans = F(1)
    for t in range(2,n+1):
        b = D*(t-1)-m
        ans *= rising(a,aa[t])*rising(b,bb[t])/rising(a+b,aa[t]+bb[t])
    return ans


def configurations(n, ell, m):
    ans=[]
    for vs in combinations(range(1,n+1),ell):
        for edges in cycles(vs):
            outgoing=defaultdict(list)
            for i,j in edges: outgoing[j].append(i)
            vv=sorted(outgoing)
            options=[list(permutations(range(m),len(outgoing[v]))) for v in vv]
            for choices in product(*options):
                slots={}
                for v, ss in zip(vv,choices):
                    for i,s in zip(outgoing[v],ss): slots[(v,s)]=i
                ans.append((edges,slots))
    return ans


def direct_distribution(n, ell, m, delta):
    """Independent sequential construction, without beta variables or motif formula."""
    patterns=[e for vs in combinations(range(1,n+1),ell) for e in cycles(vs)]
    distribution=defaultdict(F)
    edges=Counter({(1,2):m}); degrees=[0,m,m]+[0]*(n-2)
    states=0
    def step(v,slot,p):
        nonlocal states
        if v>n:
            count=sum(math.prod(edges[e] for e in cyc) for cyc in patterns)
            distribution[count]+=p; states+=1
            return
        den=sum(degrees[1:v])+delta*(v-1)
        for i in range(1,v):
            q=(degrees[i]+delta)/den
            edges[(i,v)]+=1; degrees[i]+=1; degrees[v]+=1
            if slot+1==m: step(v+1,0,p*q)
            else: step(v,slot+1,p*q)
            edges[(i,v)]-=1; degrees[i]-=1; degrees[v]-=1
    step(3,0,F(1))
    assert sum(distribution.values())==1
    mean=sum(x*p for x,p in distribution.items())
    var=sum(x*x*p for x,p in distribution.items())-mean*mean
    return distribution,mean,var,states


def exact_audit(n, ell, m=2, delta=F(1)):
    cfg=configurations(n,ell,m)
    @lru_cache(None)
    def moment(edges): return exact_moment(edges,n,m,delta)
    means=[moment(e) for e,s in cfg]
    mu=sum(means,F(0)); second=F(0); lambda2=F(0)
    b1=F(0); b2=F(0)
    for ix,(e,s) in enumerate(cfg):
        for iy,(f,t) in enumerate(cfg):
            pp=moment(tuple(sorted(e+f)))
            lambda2+=pp
            adjacent=bool(s.keys() & t.keys())
            if adjacent: b1+=pp
            consistent=all(t[k]==s[k] for k in s.keys() & t.keys())
            if not consistent: continue
            merged=dict(s); merged.update(t)
            union=tuple(sorted((i,v) for (v,slot),i in merged.items()))
            joint=moment(union)
            second+=joint
            if adjacent and ix!=iy: b2+=joint
    var=second-mu*mu
    varlambda=lambda2-mu*mu
    evcond=var-varlambda
    dist,mean_direct,var_direct,states=direct_distribution(n,ell,m,delta)
    assert mu==mean_direct and var==var_direct
    assert varlambda>=0 and abs(evcond-mu)<=b1+b2
    return dict(n=n,ell=ell,m=m,delta=str(delta),configurations=len(cfg),
        histories=states,mean=str(mu),variance=str(var),
        conditional_mean_variance=str(varlambda),
        expected_conditional_variance=str(evcond),b1=str(b1),b2=str(b2),
        distribution={str(x):str(p) for x,p in sorted(dist.items())})


def log_moment(edges,m,delta):
    n=max(j for i,j in edges)
    aa,bb=theta_monomial(edges,n)
    a,D=m+delta,2*m+delta
    ans=0.0
    for t in range(2,n+1):
        r,s=aa[t],bb[t]
        if r+s:
            b=D*(t-1)-m
            # Small integer rising products avoid large-gamma cancellation.
            ans+=sum(math.log(a+k) for k in range(r))
            ans+=sum(math.log(b+k) for k in range(s))
            ans-=sum(math.log(a+b+k) for k in range(r+s))
    return ans


def moment_and_cut_audit(seed=20261201):
    rng=random.Random(seed)
    maxima={}; suffix_checks=0
    for ell in range(3,8):
        pats=cycle_patterns(ell)
        assert len(pats)==math.factorial(ell-1)//2
        for e in pats:
            cuts=[sum(i<=r<j for i,j in e) for r in range(1,ell)]
            assert all(b>=2 and b%2==0 for b in cuts)
        for m,delta in [(2,.02),(2,1.),(3,5.),(2,1000.)]:
            beta=(m+delta)/(2*m+delta); eta=2*beta-1
            for e in rng.sample(pats,min(10,len(pats))):
                inc=Counter(i for i,j in e); out=Counter(j for i,j in e)
                q=[(1-beta)*inc[v]+beta*out[v] for v in range(1,ell+1)]
                for r in range(1,ell):
                    cut=sum(i<=r<j for i,j in e)
                    assert abs(r-sum(q[:r])-eta*cut/2)<1e-12
                for scale in (2,5,20,100):
                    labels=sorted(rng.sample(range(scale,scale*10),2*ell))
                    left=labels[::2]; right=labels[1::2]
                    ee=tuple((left[i-1],left[j-1]) for i,j in e)
                    ff=tuple((right[i-1],right[j-1]) for i,j in e)
                    lr=log_moment(ee+ff,m,delta)-log_moment(ee,m,delta)-log_moment(ff,m,delta)
                    ratio=abs(math.expm1(lr))*max(min(left),min(right))
                    key=f'ell={ell},m={m},delta={delta}'
                    maxima[key]=max(maxima.get(key,0),ratio)
                # Two cycles sharing a vertex: all suffix exponents strictly positive.
                e1=e
                e2=tuple((i if i==1 else i+ell-1,j+ell-1) for i,j in e)
                union=e1+e2
                incu=Counter(i for i,j in union); outu=Counter(j for i,j in union)
                vcount=2*ell-1
                for r in range(vcount):
                    suffix=sum((1-beta)*incu[v]+beta*outu[v]-1 for v in range(r+1,vcount+1))
                    cut=sum(i<=r<j for i,j in union)
                    rhs=sum((incu[v]+outu[v]-2)/2 for v in range(r+1,vcount+1))+(beta-.5)*cut
                    assert abs(suffix-rhs)<1e-11 and suffix>0
                    suffix_checks+=1
    return {'random_seed':seed,'scaled_disjoint_covariance_maxima':maxima,
            'suffix_identity_checks':suffix_checks}


def ordered_kernel_sums(ell,m,delta,ns=(100,1000,10000,100000)):
    """O(n*ell*number_of_patterns), independent from moment enumeration."""
    beta=(m+delta)/(2*m+delta); D=2*m+delta; a=m+delta
    result={n:0.0 for n in ns}
    nmax=max(ns)
    for e in cycle_patterns(ell):
        inc=Counter(i for i,j in e); out=Counter(j for i,j in e)
        A=math.prod(math.prod(range(m-out[v]+1,m+1))*rising(a,inc[v])/D**inc[v]
                    for v in range(1,ell+1))
        q=[(1-beta)*inc[v]+beta*out[v] for v in range(1,ell+1)]
        # dp[r] sums partial embeddings; descending updates enforce strict labels.
        dp=np.zeros(ell+1); dp[0]=1
        for j in range(1,nmax+1):
            for r in range(ell,0,-1): dp[r]+=dp[r-1]*j**(-q[r-1])
            if j in result: result[j]+=A*dp[ell]
    kappa,_=coefficient(ell,m,delta)
    return {'ell':ell,'m':m,'delta':delta,'kappa':float(kappa),
            'kernel_sum_over_log_n':{n:result[n]/math.log(n) for n in ns},
            'last_log_slope':(result[ns[-1]]-result[ns[-2]])/math.log(ns[-1]/ns[-2])}


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--quick',action='store_true')
    args=parser.parse_args(); start=time.time()
    output={'exact':[], 'coefficients':[], 'kernel_sums':[]}
    for n,ell in [(4,4),(5,4),(6,4),(5,5),(4,3)]:
        output['exact'].append(exact_audit(n,ell))
    for m,delta in [(2,F(1)),(2,F(4)),(3,F(2)),(2,F(1,10)),(2,F(1000))]:
        for ell in (3,4,5,6):
            k,_=coefficient(ell,m,delta)
            if ell==3:
                known=F(m*m*(m-1))*(m+delta)**2*(m+delta+1)/((2*m+delta)*delta**2)
                assert k==known
            if ell==4:
                a,D=m+delta,2*m+delta; eta=delta/D
                A1=F(m**3*(m-1))*a**3*(a+1)/D**4
                A2=F(m*m*(m-1)**2)*a*a*(a+1)**2/D**4
                assert k==(2*A1+A2/2)/eta**3
            output['coefficients'].append(dict(ell=ell,m=m,delta=str(delta),kappa=str(k)))
    output['moment_audit']=moment_and_cut_audit()
    if not args.quick:
        for ell in (3,4,5):
            for delta in (1.,4.,20.):
                output['kernel_sums'].append(ordered_kernel_sums(ell,2,delta))
    output['elapsed_seconds']=time.time()-start
    with open('checks.json','w') as f: json.dump(output,f,indent=2)
    print(json.dumps({'exact':output['exact'],'kernel_sums':output['kernel_sums'],
                      'suffix_checks':output['moment_audit']['suffix_identity_checks'],
                      'elapsed_seconds':output['elapsed_seconds']},indent=2))

if __name__=='__main__': main()
