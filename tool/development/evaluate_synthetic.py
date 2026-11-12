from pathlib import Path
import sys,subprocess,time,json
sys.path.insert(0,'..');import score
out=Path(sys.argv[1] if len(sys.argv)>1 else 'eval_synthetic')
for src in sorted(Path('synthetic').iterdir()):
 if len(sys.argv)>2 and src.name not in sys.argv[2:]:continue
 dst=out/src.name;dst.mkdir(parents=True,exist_ok=True);t=time.monotonic()
 p=subprocess.run(['./genecaller/run.sh',str(src/'genome.fna'),str(dst/'out.gff3'),'8'],stderr=subprocess.PIPE,text=True);dt=time.monotonic()-t
 print(src.name,round(dt,3),p.stderr.strip().replace('\n','; '))
 if p.returncode:raise RuntimeError(p.returncode)
 sc=score.score_one(Path('synthetic'),out,Path('synthetic'),src.name)
 print(json.dumps({k:getattr(sc,k) for k in sc.__slots__}))
