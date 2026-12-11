"""Rebuild the archive deterministically from an explicit file allowlist."""
import hashlib
from pathlib import Path
from zipfile import ZipInfo, ZipFile, ZIP_DEFLATED

root=Path(__file__).resolve().parent
files=sorted(('LICENSE','METHOD.md','QA.md','README.md','SOURCES.md',
              'inputs/material.json','osc_ed.py','reproduce.py','requirements.txt',
              'results.json','run_method.sh','witness.py'))
sha=lambda b:hashlib.sha256(b).hexdigest()
manifest=''.join(f'{sha((root/f).read_bytes())}  {f}\n' for f in files)
(root/'SHA256SUMS').write_bytes(manifest.encode())
dst=root/'osc-method-calibration.zip'
with ZipFile(dst,'w') as out:
    for f in sorted(files+['SHA256SUMS']):
        i=ZipInfo(f,(2026,12,11,0,0,0)); i.create_system=3
        i.external_attr=(0o100755 if f.endswith('.sh') else 0o100644)<<16
        out.writestr(i,(root/f).read_bytes(),compress_type=ZIP_DEFLATED,compresslevel=9)
with ZipFile(dst) as z:
    assert z.testzip() is None and set(z.namelist())==set(files+['SHA256SUMS'])
    for line in z.read('SHA256SUMS').decode().splitlines():
        digest,f=line.split('  ',1)
        assert sha(z.read(f))==digest
print(f'{sha(dst.read_bytes())}  {dst.name} ({dst.stat().st_size} bytes)')
