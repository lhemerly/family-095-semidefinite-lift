from pathlib import Path
import hashlib,tempfile,subprocess,sys,shutil
root=Path(__file__).resolve().parent
for line in (root/'SHA256SUMS').read_text().splitlines():
    h,p=line.split('  ',1)
    if hashlib.sha256((root/p).read_bytes()).hexdigest()!=h:raise ValueError(p)
with tempfile.TemporaryDirectory() as tmp:
    work=Path(tmp)
    for p in ['pencil.py','algebra95.py','check95.py','boundary.py','exact.py']:shutil.copy(root/p,work/p)
    def run(p):subprocess.run([sys.executable,'-B',p],cwd=work,check=True)
    run('pencil.py')
    for p in ['original.json','reduced.json','projection.json']:
        if (work/p).read_bytes()!=(root/p).read_bytes():raise ValueError(p)
    run('check95.py');run('boundary.py')
    print('PASS byte-for-byte reproduction and independent checks')
