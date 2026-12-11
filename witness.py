"""A posteriori two-electron witnesses for the OSC 6x6 periodic square.

The certificate uses exact rational arithmetic; independent numerical checks
assemble literal Fock-space operators without using this implementation.
"""
from fractions import Fraction as F


def certificate():
    n=36; halfcos=(2,1,-1,-2,-1,1)  # exactly 2*cos(2*pi*n/6)
    ek=[-halfcos[k%6]-halfcos[k//6] for k in range(n)]
    f=[halfcos[k%6]-halfcos[k//6] for k in range(n)]
    def secular(x):
        return 1+F(8,n)*sum(1/(F(2*e)-x) for e in ek)
    lo,hi=F(-799,100),F(-701,100)
    assert secular(lo)<0<secular(hi)
    for _ in range(72):
        mid=(lo+hi)/2
        if secular(mid)<0: lo=mid
        else: hi=mid
    lam=[]; alpha=[]; witness=[]
    for K in range(n):
        if (K%6+K//6)%2: continue  # negative semidefinite O_K
        d=[(K%6-k%6)%6+6*((K//6-k//6)%6) for k in range(n)]
        v=[F(f[k]+f[c],2*n) for k,c in enumerate(d)]
        ld=sum(x*x for x in v)
        lam.append((ld,K))
        inv=[1/(F(ek[k]+ek[c])-hi) for k,c in enumerate(d)]
        top=sum(x*i for x,i in zip(v,inv))
        if K==0:
            assert top==0  # B1g, hence also orthogonal to the contact interaction
            z=[i*x for i,x in zip(inv,v)]
        else:
            assert min(inv)>0
            shift=top/(F(n,8)+sum(inv))
            z=[i*(x-shift) for i,x in zip(inv,v)]
        ad=sum(x*y for x,y in zip(v,z))
        alpha.append((ad,K))
        if ad:
            witness.append((K,float(ad*ad/sum(y*y for y in z))))
    L,kL=max(lam); A,kA=max(alpha)
    # Using hi >= E0 makes A an upper bound by monotonicity on the
    # relevant positive subspaces. Truncated decimals would not certify it.
    p=F(283,100000); p_lo=p-F(5,1000000)
    return dict(ground_energy_bracket_exact=[str(lo),str(hi)],lambda_exact=str(L),
        generalized_upper_exact=str(A),lambda_max=float(L),generalized_upper=float(A),
        lambda_K=kL,alpha_K=kA,positive_blocks=len(lam),
        positive_witness_p=dict(witness).get(kA),printed_p=float(p),
        min_excited_weight=float(p/L),min_energy_above_ground_in_t=float(p/A),
        rounded_low_p=float(p_lo),rounded_low_min_excited_weight=float(p_lo/L),
        rounded_low_min_energy_t=float(p_lo/A))
