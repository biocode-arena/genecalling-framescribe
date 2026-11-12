from pathlib import Path
import sys,subprocess,resource,time,json
sys.path.insert(0,'..');import score
root=Path('performance');root.mkdir(exist_ok=True)
for tag,src,repeats in [('short_12mb','synthetic/diverse_short/genome.fna',3),('long_16mb','synthetic/diverse_long/genome.fna',4)]:
 seqs=score.read_genome(Path(src));dest=root/(tag+'.fna')
 with open(dest,'w') as f:
  for rep in range(repeats):
   for name,s in seqs.items():f.write(f'>r{rep}_{name}\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
seqs=score.read_genome(Path('synthetic/bias72/genome.fna'));s=next(iter(seqs.values()))*9
(root/'complete_6mb.fna').write_text('>replicated_high_gc\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
if '--prepare' in sys.argv:raise SystemExit()
for src in sorted(root.glob('*.fna')):
 out=src.with_suffix('.gff3');t=time.monotonic()
 p=subprocess.run(['./genecaller/run.sh',str(src),str(out),'8'],stderr=subprocess.PIPE,text=True)
 elapsed=time.monotonic()-t
 assert p.returncode==0,p.stderr
 seqs=score.read_genome(src);pred=score.read_predictions(out,{k:len(s) for k,s in seqs.items()})
 assert pred.valid and not pred.n_invalid
 print(json.dumps({'item':src.stem,'bases':sum(map(len,seqs.values())),'contigs':len(seqs),'wall_s':elapsed,'rows':len(pred.valid),'invalid':pred.n_invalid,'child_peak_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}),flush=True)
 (src.with_suffix('.log')).write_text(p.stderr)
