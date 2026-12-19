"""A two-counter certificate for the sign of an unreported third moment.

All decision comparisons and reported power calculations use integer ratios.
Market laws can differ. Markets are iid draws of a law and then n iid rows.
"""
from argparse import ArgumentParser
import csv
from fractions import Fraction as F
from functools import cache
from math import ceil, comb, lcm, log1p, sqrt
from operator import index
from pathlib import Path


def tails(j, threshold):
    """Upper plus lower tail for a simple symmetric walk."""
    i=(j-threshold)//2
    if i<0:
        return F(0)
    assert threshold>0
    return F(sum(comb(j,k) for k in range(i+1)),2**(j-1))


@cache
def hull(n, threshold):
    """Lower convex envelope on the integer count of nonzero rows."""
    corners=[]
    val=F(0)
    for j in range(n+1):
        if j>=threshold:
            # After another step, a walk can enter or exit a tail only at
            # its boundary. Symmetry combines the two factors of 1/2.
            h=j-1
            boundary=threshold-1 if (j-threshold)%2==0 else threshold
            weight=F(comb(h,(h+boundary)//2),2**h)
            val+=weight if boundary==threshold-1 else -weight
        while len(corners)>1:
            i,low=corners[-2]
            k,mid=corners[-1]
            if (mid-low)*(j-k) < (val-mid)*(k-i):
                break
            corners.pop()
        corners.append((j,val))
    assert corners[0]==(0,0) and corners[-1][0]==n
    assert all(b>=a for (_,a),(_,b) in zip(corners,corners[1:]))
    return tuple(corners)


def lower(n,threshold,r=F(1,2)):
    r=F(r)
    assert 0<=r<=1
    c=hull(n,threshold)
    x=r*n
    for (i,a),(j,b) in zip(c,c[1:]):
        if i<=x<=j:
            return a+(b-a)*(x-i)/(j-i)
    raise AssertionError


def masses(n,plus,minus):
    """Coefficients of (negative + neutral*x + positive*x**2)**n."""
    assert plus>=0 and minus>=0 and plus+minus<=1
    den=lcm(plus.denominator,minus.denominator)
    a,c=int(minus*den),int(plus*den)
    b=den-a-c
    if a==0:
        vals=[0]*n+[comb(n,i)*c**i*b**(n-i) for i in range(n+1)]
    else:
        vals=[a**n]
        for i in range(2*n):
            t=b*(n-i)*vals[-1]
            if i:
                t+=c*(2*n-i+1)*vals[-2]
            x,rem=divmod(t,a*(i+1))
            assert not rem and x>=0
            vals.append(x)
    assert sum(vals)==den**n
    return vals,den**n


def trial(n,threshold,rate,mean):
    assert abs(mean)<=rate<=1
    nums,den=masses(n,(rate+mean)/2,(rate-mean)/2)
    return F(sum(nums[:n-threshold+1])+sum(nums[n+threshold:]),den)


def binomial_cdf(trials,p,k):
    if k<0:
        return F(0)
    if k>=trials or p==0:
        return F(1)
    if p==1:
        return F(0)
    a,b=p.numerator,p.denominator-p.numerator
    term=b**trials
    total=term
    for i in range(k):
        term,rem=divmod(term*a*(trials-i),b*(i+1))
        assert rem==0
        total+=term
    return F(total,p.denominator**trials)


def cdf_bounds(B,p,k,places=24):
    """Outward rational brackets by monotonicity, even in very small tails."""
    unit=10**places
    hi=F(-(-p.numerator*unit//p.denominator),unit)
    lo=F(p.numerator*unit//p.denominator,unit)
    return binomial_cdf(B,hi,k),binomial_cdf(B,lo,k)


def certified(B,p,k,level):
    p,level=F(p),F(level)
    assert 0<=p<=1 and 0<level<1
    mean=B*p
    if k<0:
        return True
    if k>=B or p==0:
        return False
    if 1-mean/(k+1)>level:
        return False
    if k<mean and mean*(1-p)*(1-level)<=level*(mean-k)**2:
        return True
    # Relative to a binomial mode, all outward ratios are <=1. Directed
    # integer truncation costs less than one unit per step, hence at most
    # (B+1)^2 in either unnormalized sum. An exact comparison breaks ties.
    a,c=p.numerator,p.denominator-p.numerator
    mode=min(B,(B+1)*a//(a+c))
    unit=1 << (48+2*B.bit_length()+level.denominator.bit_length())
    total=unit
    left=unit if mode<=k else 0
    w=unit
    for j in range(mode,0,-1):
        w=(w*j*c)//((B-j+1)*a)
        if not w:
            break
        total+=w
        if j-1<=k:
            left+=w
    w=unit
    for j in range(mode,B):
        w=(w*(B-j)*a)//((j+1)*c)
        if not w:
            break
        total+=w
        if j+1<=k:
            left+=w
    err=(B+1)**2
    if (left+err)*level.denominator<=level.numerator*total:
        return True
    if left*level.denominator>level.numerator*(total+err):
        return False
    return binomial_cdf(B,p,k)<=level


def cutoff(trials,p,alpha):
    """Largest k such that Pr(Bin(trials,p)<=k) <= alpha."""
    assert trials>0 and 0<alpha<1
    lo,hi=-1,trials
    while hi-lo>1:
        mid=(hi+lo)//2
        if certified(trials,p,mid,alpha):
            lo=mid
        else:
            hi=mid
    return lo


def classify(count_minus,count_plus,markets,n,threshold,alpha=F(1,20),price=F(0)):
    """Decide sign(T-price), where T=E[XYZ]. Return 0 when inconclusive."""
    assert 1<=threshold<=n and markets>0 and -1<=price<=1
    assert min(count_minus,count_plus)>=0 and max(count_minus,count_plus)<=markets
    price=F(price)
    positive=certified(markets,lower(n,threshold,(1-price)/2),count_minus,alpha/2)
    negative=certified(markets,lower(n,threshold,(1+price)/2),count_plus,alpha/2)
    return int(positive)-int(negative)


def count(pairs,threshold):
    """Stream aggregate pairs (sum X, sum YZ), returning two counts plus sample size."""
    neg=pos=B=0
    for x,yz in pairs:
        x,yz=index(x),index(yz)
        assert (x-yz)%2==0
        neg+=abs(x-yz)>=2*threshold
        pos+=abs(x+yz)>=2*threshold
        B+=1
    return neg,pos,B


def common_threshold(n,B):
    if n<=0 or B<=0:
        raise ValueError("positive sample sizes required")
    return min(n,ceil(max(1.6,log1p(min(n,B))**.25)*sqrt(n)))


def interaction_interval(count_minus,count_plus,markets,n,threshold,alpha=F(1,20),bits=24):
    """Outward dyadic bounds on the mean latent interaction, for later prices."""
    assert 0<alpha<1 and min(count_minus,count_plus)>=0 and max(count_minus,count_plus)<=markets
    assert 1<=threshold<=n and markets>0 and bits>=1

    def upper(number):
        lo,hi=F(0),F(1)
        for _ in range(bits):
            mid=(lo+hi)/2
            if certified(markets,lower(n,threshold,mid),number,alpha/2):
                hi=mid
            else:
                lo=mid
        return hi

    left,right=1-2*upper(count_minus),2*upper(count_plus)-1
    return (left,right) if left<=right else (F(-1),F(1))


def scenario(n,offset,threshold,B,alpha=F(1,20)):
    """Exact power bounds against the two symmetric constructed sources."""
    t=(n-1)*offset**2
    r=(1-t)/2
    assert 0<=offset<r
    floor=lower(n,threshold)
    k=cutoff(B,floor,alpha/2)
    win=trial(n,threshold,r,offset)
    other=trial(n,threshold,1-r,F(0))
    right=cdf_bounds(B,win,k)[0]
    wrong=cdf_bounds(B,other,k)[1]
    size=cdf_bounds(B,floor,k)[1]
    assert wrong<=alpha/2
    assert size<=alpha/2<cdf_bounds(B,floor,k+1)[0]
    bound=max(F(0),right-wrong)
    return dict(n=n,offset=str(offset),theta=str(t),threshold=threshold,B=B,alpha=float(alpha),
                null_lower=float(floor),cutoff=k,true_tail=float(win),opposite_tail=float(other),
                one_direction_size_upper=float(size),correct_event_lower=float(right),
                wrong_event_upper=float(wrong),resolved_correct_lower=float(bound))


SETTINGS=((101,F(1,20),19),(321,F(1,20),32),(811,F(1,30),46))
BUDGETS=(64,128,256,512,1024)
if __name__=="__main__":
    cli=ArgumentParser()
    cli.add_argument("--out",type=Path)
    args=cli.parse_args()
    rows=[scenario(n,d,k,B) for n,d,special in SETTINGS for B in BUDGETS
          for k in sorted({special,common_threshold(n,B)})]
    for row in rows:
        print(row["theta"],row["B"],row["null_lower"],row["cutoff"],row["true_tail"],
              row["resolved_correct_lower"],flush=True)
    if args.out:
        with args.out.open("w") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            for r in rows:
                writer.writerow({k:format(v,".14g") if isinstance(v,float) else v for k,v in r.items()})
