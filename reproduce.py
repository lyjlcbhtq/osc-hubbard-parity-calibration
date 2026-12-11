"""Offline reproducibility harness for the OSC contribution."""
import json, os, sys
from pathlib import Path
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
from osc_ed import site_hamiltonian, low, measured, pair_vectors, momentum_scan, even_floor_four, move
from witness import certificate

root=Path(__file__).resolve().parent


def near(got, want, tol, msg):
    if not abs(got-want)<=tol: raise AssertionError(f'{msg}: {got!r} != {want!r}')


def witness_real():
    """Non-Fourier assembly; complete 1296-dimensional eigensystem."""
    h,up,dn=site_hamiltonian(6,8,1,1)
    w,V=eigh(h.toarray(),driver='evd')
    B=pair_vectors(np.eye(len(w)),up,dn,6,1,1)[0]
    P=np.eye(36)[[move(i,3,3,6) for i in range(36)]]
    def highest(C):
        s,z=eigh(C@C.T)
        sq=(z*np.sqrt(np.maximum(s,0)))@z.T
        return float(eigh(sq@P@sq/36,eigvals_only=True)[-1])
    return dict(E=float(w[0]),gap=float(w[1]-w[0]),annihilation_norm=float(np.linalg.norm(B@V[:,0])),
                lambda_max=highest(B),generalized_upper=highest((B@V[:,1:])/np.sqrt(w[1:]-w[0])))


def site_sector(l,u,a,b,seed,k=10):
    h,up,dn=site_hamiltonian(l,u,a,b)
    w,v=low(h,seed,k)
    mask=w<w[0]+1e-8
    if all(mask): raise AssertionError('unresolved degeneracy')
    residual=max(np.linalg.norm(h@v[:,j]-w[j]*v[:,j]) for j in np.where(mask)[0])
    return dict(E=float(w[0]),multiplicity=int(mask.sum()),gap=float(w[sum(mask)]-w[0]),
                pairing=measured(v[:,mask],up,dn,l,a,b),residual=float(residual))


def run():
    ref=json.loads((root/'inputs/material.json').read_text())
    assert ref['osc_id']=='OSC-01614' and ref['material_id']=='2BrGaY-1'
    nef,t,U=map(float,[ref['nef'],ref['t_ev'],ref['U_ev']])
    near(U/t,8,1e-9,'effective ratio')
    density=float(ref['n_band'])
    pre=round(density*36)
    assert pre==3 and pre-pre%2==2 and ref['solver_delta']=='0.9444'
    cert=certificate()
    alt=witness_real()
    near(alt['lambda_max'],cert['lambda_max'],2e-13,'ordinary witness')
    near(alt['generalized_upper'],cert['generalized_upper'],2e-13,'energy witness')
    near(alt['E'],-7.906146146983354,9e-12,'published two-carrier E')
    assert alt['annihilation_norm']<1e-12
    data=momentum_scan(6,8)
    ground=[r for r in data if r[0]<data[0][0]+1e-8]
    assert len(ground)==4 and {r[2] for r in ground}=={1,5,6,30}
    kP=float(np.mean([r[1] for r in ground]))
    kE=float(np.mean([r[0] for r in ground]))
    assert max(r[3] for r in ground)<2e-10
    runs={}
    for seed in (7,31,91):
        x=site_sector(6,8,2,1,seed,11)
        near(x['E'],kE,2e-10,'real vs momentum energy')
        near(x['pairing'],kP,2e-12,'real vs momentum pairing')
        assert x['multiplicity']==4 and x['residual']<2e-10
        runs[str(seed)]=x
    free=site_sector(6,0,2,1,23,11)
    near(free['E'],-11,1e-10,'free spectrum')
    near(free['pairing'],-1/5184,1e-13,'free Slater observable')
    assert free['multiplicity']==4
    control=site_sector(4,8,2,2,12,10)
    near(control['E'],-11.32149713,5e-8,'ku-ku four-electron E')
    near(control['pairing'],0.0120940,6e-8,'ku-ku observable')
    assert control['multiplicity']==3
    e4,r4=even_floor_four()
    near(e4,-13.726749905245,2e-10,'WiktorMatuszek four-electron E')
    assert r4<2e-9
    penalty=kE-(alt['E']+e4)/2
    assert penalty>0
    return dict(material=ref['osc_id'],source_density=density,unrounded_N=density*36,
                official_even_N=2,official_printed_A=float(ref['A_dwave']),
                official_unrounded_index=float(ref['A_dwave'])*nef*300,
                two_electron_certificate=cert,numerical_two_electron_crosscheck=alt,
                material_model_min_energy_eV=cert['min_energy_above_ground_in_t']*t,
                three_electron={'momentum_sector_ground':ground,'ground_energy_t':kE,'pairing':kP,
                                'real_space_repeats':runs,'free_control':free},
                four_by_four_independent_public_control=control,
                four_electron_energy_t=e4,four_electron_residual=r4,
                odd_above_even_chord_t=penalty,delta_pair_2E3_minus_E2_minus_E4_t=2*penalty)


if __name__=='__main__':
    with threadpool_limits(limits=1):
        result=run()
    out=json.dumps(result,indent=2,allow_nan=False)+'\n'
    if len(sys.argv)==2: Path(sys.argv[1]).write_text(out,encoding='utf-8')
    else: print(out,end='')
