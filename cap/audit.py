"""Verify proof provenance, exact decimal inequalities, and frozen verifier output."""
from constants import *
from fractions import Fraction as F
import subprocess
VER=ROOT.parents[1]/'ROUND_0/verify_chebyshev_cap.py'
VER_DIGEST='3c6175d076b5f9dc38b75ed1b6e6ff6718120f1b1029f147c97b3ceacd195a1d'
BRANCHES=['b'+str(i) for i in range(3,9)]
JOBS=BRANCHES+['hopf']

def paths(b):
    eigen=b=='hopf'
    key='b8_hopf_eigen' if eigen else b
    file=ROOT/b/(key+'_cap.json')
    log=ROOT/b/('verifier.log' if eigen else b+'_verifier.log')
    return file,log,'--eigen-cap' if eigen else '--branch-cap'

def checked_log(path):
    # The verifier prints a complex ball as two bracketed Arb strings and a j.
    def complex_fields(d):
        if 'lambda_acb' in d:
            real,imag=d['lambda_acb'].removesuffix('j').split(' + ')
            assert d['lambda_acb'].endswith('j')
            d['lambda_acb']=check(acb(R(real),R(imag)))
        return d
    return check(json.loads(path.read_text(),object_hook=complex_fields))

def verify(b):
    file,log,mode=paths(b)
    cert=load(file)
    assert sha(VER)==VER_DIGEST==cert['verifier_sha256']
    manifest=raw(file.parent/'manifest.json')
    assert manifest=={k:cert[k] for k in ('target','inputs_sha256','sources_sha256')}
    hashes=manifest['inputs_sha256']
    assert cert['branch']==('B8' if b=='hopf' else b.upper())
    common=['center','finite']
    needed=(['pair','smooth','origin','variations','grouped'] if b=='hopf'
            else ['panels','sharp','margins','dual','bounds','envelopes'])
    for key in common+needed:
        path=file.parent/(key+'.json')
        assert hashes[rel(path)]==sha(path) and hashes[rel(path.with_suffix('.sha256'))]==sha(path.with_suffix('.sha256'))
    inv=file.parent/'inv.npy'
    for key in ('finite','grouped' if b=='hopf' else 'dual'):
        assert load(file.parent/(key+'.json'))['inputs_sha256'][rel(inv)]==hashes[rel(inv)]==sha(inv)
    if b=='hopf':
        for key,n in [('profile','b8_cap'),('profile_center','center'),('profile_panels','panels')]:
            name='b8/'+n+'.json'
            assert cert[key+'_sha256']==hashes[name]==sha(ROOT/name), 'B8 link mismatch '+name
        profile=load(ROOT/'b8/b8_cap.json')
        assert F(profile['r0'])<=F(cert['profile_r0']) and profile['c_enclosure']==cert['c_enclosure']
    y,z0,z,z2=map(lambda k:F(cert[k]),('Y0','Z0','Z1_total','Z2'))
    assert z0==0 and z>=sum(map(F,cert['Z1_components'].values()))
    for k0 in ('r0','r_star'):
        r=F(cert[k0])
        assert y+(z-1)*r+z2*r*r<0 and z+z2*r<1
    result=subprocess.run([sys.executable,str(VER),mode,str(file)],text=True,capture_output=True,check=True)
    assert result.stdout+result.stderr==log.read_text() and checked_log(log)['passed']
    print(b,'PASS',mode,sha(file), 'manifest',sha(file.parent/'manifest.json'),flush=True)
if __name__=='__main__':
    for b in (sys.argv[1:] or JOBS): verify(b)
