"""Replay the referee's F1-F7 and complex negative controls on disposable copies."""
from audit import ROOT, VER, VER_DIGEST, raw, sha, encoded, paths
from constants import safe_max,safe_min,R
from flint import acb
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil,subprocess,sys

if not __debug__: raise RuntimeError('Proof requires assertions')
assert sha(VER)==VER_DIGEST
rejections=[]

def rejected(label,reason):
    rejections.append(label)
    print(label+' | REJECTED | '+reason,flush=True)

def run(b,args,expect=None):
    p=subprocess.run([sys.executable,*args],cwd=work/b,capture_output=True,text=True)
    if expect is None:
        assert p.returncode==0,p.stdout+p.stderr
    else:
        label,required=expect
        assert p.returncode!=0 and required in p.stderr,(label,p.stdout,p.stderr)
        rejected(label,p.stderr.strip().splitlines()[-1])

def inject(b,name,transform):
    path=work/b/(name+'.json')
    doc=raw(path)
    transform(doc)
    # Deliberately damage serialized data after checked encoding, never production data.
    path.write_text(encoded(doc).replace('"POISON"','"nan"'))

def poison(d):
    count=0
    for i,p in enumerate(d['ed'][:-1]):
        if -.70*12800<=p<-.40*12800:
            for r in range(3*i+1,3*i+4):
                d['rows'][r][:8]=['POISON']*8
                count+=1
    assert count>0

def move(d): d['ed'][5]+=4

def reset(b,names):
    for name in names:
        for suffix in ['.json','.sha256']:
            shutil.copy2(ROOT/b/(name+suffix),work/b)

def verifier(label,doc,reason):
    result=subprocess.run([sys.executable,str(VER),'--eigen-cap','/dev/stdin'],
            text=True,input=encoded(doc),capture_output=True)
    assert result.returncode and reason in result.stdout,(label,result.stdout,result.stderr)
    rejected(label,'frozen eigen verifier ('+reason+')')

with TemporaryDirectory(dir=ROOT,prefix='.faults.') as tmp:
    root=Path(tmp)
    (root/'ROUND_0').symlink_to(VER.parent)
    work=root/'stage/prod'
    work.mkdir(parents=True)
    for src in ROOT.glob('*.py'): shutil.copy2(src,work)
    for folder in ['seeds','adaptive','b4','b5','b8','hopf']:
        shutil.copytree(ROOT/folder,work/folder)
    replay=['../adaptive/second.py','--replay']
    for b in ['b8','b5']:
        run(b,replay)
        run(b,['../adaptive/export.py'])
        assert sha(work/b/(b+'_cap.json'))==sha(paths(b)[0])
        print('control',b,'PASS',flush=True)
    run('hopf',['export.py'])
    cap=paths('hopf')[0]
    assert sha(work/'hopf'/cap.name)==sha(cap)
    print('control hopf PASS',flush=True)
    for label,key,func in [
        ('F1 zero envelopes','envelopes',lambda d:d.update(envs=[['0','0','1']]*len(d['envs']))),
        ('F2 zero defect','finite',lambda d:d.update(rows=['0']*len(d['rows']))),
        ('F3 zero adjoint','dual',lambda d:d.update(rows=[['0']*8]*len(d['rows']))),
        ('F4 B4 adjoint and defect in B5','swap',None),
        ('F5 spoof center residual','sharp',lambda d:d.update(F='1e-60')),
        ('F6 moved mesh knot','envelopes',move),
        ('F7 NaN B8 adjoint core rows','dual',poison)]:
        if key=='swap':
            for name in ['finite','dual']:
                for ext in ['.json','.sha256']: shutil.copy2(ROOT/'b4'/(name+ext),work/'b5')
            run('b5',replay,(label,'wrong target'))
            reset('b5',['finite','dual'])
        else:
            inject('b8',key,func)
            run('b8',replay,(label,'nonfinite' if key=='dual' and func==poison else 'SHA-256'))
            reset('b8',[key])
    inject('hopf','grouped',poison)
    run('hopf',['export.py'],('H1 NaN Hopf adjoint','nonfinite'))
    reset('hopf',['grouped'])
    inject('hopf',cap.stem,lambda d:d.update(profile_sha256=sha(ROOT/'b4/b4_cap.json')))
    # Even a replacement receipt cannot legitimize the false direct linkage.
    altered=work/'hopf'/cap.name
    altered.with_suffix('.sha256').write_text(sha(altered)+'\n')
    run('hopf',['../audit.py','hopf'],('H2 swapped profile hash','B8 link mismatch'))
    reset('hopf',[cap.stem])
    d=raw(cap)
    verifier('H3 nonpositive imaginary part',dict(d,lambda_imag_enclosure=['-0.01','0']),'Im(lambda)')
    verifier('H4 symmetry overlap',dict(d,lambda_imag_enclosure=['-0.001','0.001'],
             lambda_real_enclosure=['0.09044','0.09045']),'overlaps symmetry mode')
    for label,k,v,reason in [('H5 real endpoint one','lambda_real_enclosure',['0.9','1'],'Re(lambda)'),
                            ('H6 undersized radius','r0','1e-40','r0'),
                            ('H7 inflated curvature','Z2','1e40','Z2'),
                            ('H8 no contraction','Z1_total','1','Z1')]:
        verifier(label,dict(d,**{k:v}),reason)
    for i,key in enumerate(('Z1_profile_perturbation','Z1_nonlocal_hilbert','Z1_exterior_or_weight_tail'),9):
        copy=raw(cap)
        del copy['Z1_components'][key]
        verifier('H'+str(i)+' omit '+key,copy,key)
    for b,args in [('b8',replay),('hopf',['export.py'])]:
        f=work/b/'inv.npy'
        with f.open('r+b') as out:
            out.seek(-1,2)
            last=out.read(1)
            out.seek(-1,2)
            out.write(bytes([last[0]^1]))
        run(b,args,('inverse bit flip '+b,'SHA-256 mismatch '+b+'/inv.npy'))
        shutil.copy2(ROOT/b/'inv.npy',f)
        run(b,['-O',*args],('optimized Python '+b,'Proof requires assertions'))
    p=work/'adaptive/matrix.py'
    p.write_text(p.read_text()+'\n# source corruption\n')
    run('b8',replay,('stale matrix source','SHA-256 mismatch adaptive/matrix.py'))
for func in [safe_min,safe_max]:
    for x in (R('nan'),acb(R(0),R('nan'))):
        try: func([R(1),x,R(2)])
        except AssertionError as exc:
            assert 'nonfinite ball' in str(exc)
            rejected(func.__name__+' '+type(x).__name__,'nonfinite ball')
        else: raise AssertionError('invalid ball escaped')
assert len(rejections)==27
print(f'PASS {len(rejections)}/{len(rejections)} faults strictly rejected, 3/3 clean controls accepted')
