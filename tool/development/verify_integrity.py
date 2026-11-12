from pathlib import Path
import sys,random,subprocess,os,hashlib,time,resource
sys.path.insert(0,'..');import score
root=Path('integrity');root.mkdir(exist_ok=True)
rng=random.Random(917)
seqs={'empty':'','one':'A','two':'AT','three':'ATG','all_n':'N'*1200,'homopolymer':'C'*1500,'ambiguous':'A'*100+'NNNNRYSWKMBDHV'+'ATG'+'CAG'*80+'TAA'+'N'*120}
for i in range(100):
 n=rng.randrange(100,4000);p=rng.uniform(.15,.85)
 seqs[f'random{i:03}']=''.join(rng.choices('ACGTN',weights=[(1-p)/2,p/2,p/2,(1-p)/2,.001],k=n))
fa=root/'fuzz.fna'
with open(fa,'w') as f:
 for k,s in seqs.items():f.write('>'+k+' additional description\n'+'\n'.join(s[i:i+71].lower() for i in range(0,len(s),71))+'\n')
exe=sys.argv[1] if len(sys.argv)>1 else './genecaller/run.sh'
for src in [fa,Path('../dev/mini/i03/genome.fna'),Path('synthetic/diverse_short/genome.fna')]:
 results=[]
 for threads in [1,8]:
  dest=root/(src.parent.name+'_'+str(threads)+'.gff3')
  p=subprocess.run([exe,str(src),str(dest),str(threads)],stderr=subprocess.PIPE,text=True)
  if p.returncode:
   print(p.stderr);raise RuntimeError(p.returncode)
  seq=score.read_genome(src);pred=score.read_predictions(dest,{k:len(s) for k,s in seq.items()})
  assert pred.n_invalid==0,(src,pred.invalid_examples)
  assert pred.valid,src
  assert len({g.key for g in pred.valid})==len(pred.valid),('duplicates',src)
  for g in pred.valid:
   nt=seq[g.contig][g.left-1:g.right]
   if g.strand=='-':nt=nt[::-1].translate(score.COMPLEMENT)
   assert nt[-3:] in score.STOP_CODONS or score.is_open_three_prime(g,seq[g.contig]),(src,g,nt[-3:])
  results.append(dest.read_bytes())
  print(src,threads,'valid rows',len(pred.valid))
 assert results[0]==results[1],('thread-dependent output',src)
print('Integrity and deterministic thread-count checks passed.')
