"""Three-particle Hubbard ED. All energies in nearest-neighbor hopping units.

Two independent representations: spin-separated site Fock states, and fixed
total momentum. The measured pair includes the organizer normalization.
"""
from itertools import combinations
from math import pi
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import eigsh
from threadpoolctl import threadpool_limits


def mask_basis(m, n):
    return [sum(1 << a for a in c) for c in combinations(range(m), n)]


def site(x, y, l):
    return x % l + l * (y % l)


def move(i, dx, dy, l):
    return site(i % l + dx, i // l + dy, l)


def hops(masks, l):
    order = {b: i for i, b in enumerate(masks)}
    row, col, val = [], [], []
    for c, b in enumerate(masks):
        for i in range(l*l):
            if not (b >> i) & 1:
                continue
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                j = move(i, dx, dy, l)
                if (b >> j) & 1:
                    continue
                lo, hi = sorted((i, j))
                between = ((1 << hi) - 1) ^ ((1 << (lo+1)) - 1)
                row.append(order[b ^ (1 << i) ^ (1 << j)])
                col.append(c)
                val.append(-(-1)**((b & between).bit_count()))
    return sp.coo_matrix((val, (row, col)), shape=(len(masks),len(masks))).tocsr()


def site_hamiltonian(l, u, a=2, b=1):
    m = l*l
    up, dn = mask_basis(m, a), mask_basis(m, b)
    inter = np.array([(x & y).bit_count() * u for x in up for y in dn], dtype=float)
    h = (sp.kron(hops(up, l), sp.eye(len(dn)), format='csr') +
         sp.kron(sp.eye(len(up)), hops(dn, l), format='csr') + sp.diags(inter))
    return h, up, dn


def low(h, seed=7, k=9):
    if h.shape[0] < 80 or h.shape[0] <= k+1:
        return np.linalg.eigh(h.toarray())
    rng = np.random.default_rng(seed)
    w, v = eigsh(h, k=k, which='SA', tol=4e-13, v0=rng.normal(size=h.shape[0]), ncv=max(35, 4*k+3))
    ix = np.argsort(w)
    return w[ix], v[:, ix]


def annihilate(bitstring, orb):
    bit = 1 << orb
    if not (bitstring & bit):
        return None
    return bitstring ^ bit, (-1)**((bitstring & (bit-1)).bit_count())


def pair_vectors(psi, up, dn, l, a=2, b=1, form='d'):
    """Apply sqrt(2)*Delta(i) by literal ordered Fock annihilators to every anchor."""
    m = l*l
    ru, rd = mask_basis(m, a-1), mask_basis(m, b-1)
    rindex = {x | (y << m): i*len(rd)+j for i,x in enumerate(ru) for j,y in enumerate(rd)}
    # Output basis = residual Slater determinant, site anchor, degenerate state.
    out = np.zeros((len(rindex), m, psi.shape[1]))
    terms = ((1,0,1),(-1,0,1),(0,1,1 if form=='s' else -1),(0,-1,1 if form=='s' else -1))
    for ui, x in enumerate(up):
        for di, y in enumerate(dn):
            state = x | (y << m)
            for j in range(m):
                if not (y >> j) & 1: continue
                z, s0 = annihilate(state, m+j)
                for dx, dy, g in terms:
                    i = move(j, dx, dy, l)
                    if not (x >> i) & 1: continue
                    z1, s1 = annihilate(z, i)
                    w = (0.5*g*s0*s1)*psi[ui*len(dn)+di]
                    out[rindex[z1], i] += w
                    out[rindex[z1], j] += w
    return out


def measured(psi, up, dn, l, a=2, b=1, form='d'):
    out = pair_vectors(psi,up,dn,l,a,b,form)
    tgt = [move(i, l//2, l//2, l) for i in range(l*l)]
    return float(np.sum(out * out[:,tgt,:]) / ((l*l)*psi.shape[1]))


def momentum_scan(l, u):
    """Independent momentum-conserving up/down scattering with amplitude U/L^2.

    States are sorted (k1_up,k2_up); the single down momentum is K-k1-k2.
    A periodic square has C4v, but the scan explicitly keeps every K.
    """
    m = l*l
    pairs = list(combinations(range(m), 2))
    idx = {p:i for i,p in enumerate(pairs)}
    row,col,val = [],[],[]
    for c,(a,b) in enumerate(pairs):
        for src,other,sgn in ((a,b,1),(b,a,-1)):
            for dst in range(m):
                if dst == other: continue
                p = (dst,other) if dst<other else (other,dst)
                row.append(idx[p]); col.append(c)
                val.append(sgn*(1 if dst<other else -1)*u/m)
    v=sp.coo_matrix((val,(row,col)),shape=(len(pairs),len(pairs))).tocsr()
    e = np.array([-2*(np.cos(2*pi*(a%l)/l)+np.cos(2*pi*(a//l)/l)) for a in range(m)])
    result=[]
    for K in range(m):
        d=np.array([site(K%l-a%l-b%l,K//l-a//l-b//l,l) for a,b in pairs])
        kinetic=np.array([e[a]+e[b]+e[c] for (a,b),c in zip(pairs,d)])
        h=v+sp.diags(kinetic)
        w,vec=low(h,seed=57+K,k=5)
        # Independent Fourier-space matrix element for sqrt(2)*Delta(0).
        # Pairing (a,d) leaves b; pairing (b,d) leaves a with opposite sign.
        # Both orientations contribute f(k_up)+f(k_down), divided by 2M.
        f=np.array([2*(np.cos(2*pi*(q%l)/l)-np.cos(2*pi*(q//l)/l)) for q in range(m)])
        amp=np.zeros((m,vec.shape[1]))
        for k,((a,b),c) in enumerate(zip(pairs,d)):
            amp[b,:] += (f[a]+f[c])*vec[k,:]/(2*m)
            amp[a,:] -= (f[b]+f[c])*vec[k,:]/(2*m)
        phase=np.array([np.cos(2*pi*((K%l-q%l)+(K//l-q//l))*(l//2)/l) for q in range(m)])
        obs=np.einsum('q,qi,qi->i',phase,amp,amp)
        for j in range(len(w)):
            result.append((float(w[j]),float(obs[j]),int(K),float(np.linalg.norm(h@vec[:,j]-w[j]*vec[:,j]))))
    result.sort()
    return result


def even_floor_four(l=6, u=8, seed=932):
    """Independent four-electron energy check via two vector-sized spin matrices.

    No full 396900-square matrix is constructed. This run checks an existing
    published reference, and is not a claim of a new four-electron result.
    """
    from scipy.sparse.linalg import LinearOperator
    b=mask_basis(l*l,2)
    h=hops(b,l).astype(float)
    udiag=np.array([[(x&y).bit_count()*u for y in b] for x in b], dtype=float)
    def mv(v):
        x=v.reshape(len(b),len(b))
        return (h@x+(h@x.T).T+udiag*x).ravel()
    n=len(b)**2
    op=LinearOperator((n,n),matvec=mv,dtype=float)
    w,v=eigsh(op, k=1, which='SA', ncv=14, tol=3e-11, v0=np.random.default_rng(seed).normal(size=n))
    return float(w[0]), float(np.linalg.norm(mv(v[:,0])-w[0]*v[:,0]))
