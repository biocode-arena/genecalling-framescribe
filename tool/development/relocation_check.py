from pathlib import Path
import sys,shutil,subprocess,json
sys.path.insert(0,'..');import score
base=Path('relocation_check');dest=base/'directory with spaces'/'genecaller'
if dest.exists():shutil.rmtree(dest)
shutil.copytree('genecaller',dest,ignore=shutil.ignore_patterns('caller','caller_asan','*.bak','__pycache__'))
subprocess.run([str(dest/'build.sh')],check=True)
out=base/'validation';out.mkdir(parents=True,exist_ok=True)
values=[]
for src in sorted(Path('../dev/mini').iterdir()):
 d=out/src.name;d.mkdir(exist_ok=True)
 subprocess.run([str((dest/'run.sh').resolve()),str((src/'genome.fna').resolve()),str((d/'out.gff3').resolve()),'8'],cwd=base,check=True,stderr=subprocess.DEVNULL)
 sc=score.score_one(Path('../dev/mini'),out,Path('../dev/mini'),src.name);values.append(sc.f1)
 print(src.name,sc.f1)
print('Fresh relocated build mean F1:',sum(values)/len(values))
assert abs(sum(values)/len(values)-0.9898949117599959)<1e-10
