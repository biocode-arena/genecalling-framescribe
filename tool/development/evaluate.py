from pathlib import Path
import subprocess,time,sys,json
sys.path.insert(0,'..')
import score
out=Path(sys.argv[1] if len(sys.argv)>1 else 'eval_baseline')
items=sys.argv[2:] or [p.name for p in sorted(Path('../dev/mini').iterdir())]
for item in items:
 src=Path('../dev/mini')/item
 dst=out/item;dst.mkdir(parents=True,exist_ok=True)
 t=time.monotonic()
 p=subprocess.run(['./genecaller/run.sh',str(src/'genome.fna'),str(dst/'out.gff3'),'8'],stderr=subprocess.PIPE,text=True)
 dt=time.monotonic()-t
 print(item,round(dt,3),p.stderr.strip().replace('\n','; '))
 if p.returncode:raise RuntimeError(p.returncode)
 x=score.score_one(Path('../dev/mini'),out,Path('../dev/mini'),item)
 d={k:getattr(x,k) for k in x.__slots__}
 print(json.dumps(d))
 (dst/'metrics.json').write_text(json.dumps(dict(d,wall=dt),indent=2))
