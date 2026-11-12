from pathlib import Path
import sys,random,collections
import numpy as np
from scipy.optimize import root
sys.path.insert(0,'..');import score
rng=random.Random(61384)
base=Path('../dev/mini/i01');seqs=score.read_genome(base/'genome.fna');truth=score.read_genes(base/'truth.tsv')
counts=collections.Counter()
for g in truth:
 if g.kind!='cds':continue
 s=seqs[g.contig][g.left-1:g.right]
 if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
 counts.update(s[i:i+3] for i in range(3,len(s)-3,3))
codons=sorted(c for c in counts if c not in score.STOP_CODONS)
x=np.array([[int(z in 'GC') for z in c] for c in codons]);cnt=np.array([counts[c] for c in codons])
for tag,target in [('bias65',(.66,.40,.90)),('bias72',(.72,.48,.96))]:
 target=np.array(target)
 def probs(t):
  w=cnt*np.exp(x@t);return w/w.sum()
 fit=root(lambda t:probs(t)@x-target,np.zeros(3))
 assert fit.success
 w=probs(fit.x);gc=target.mean()
 out={k:list(rng.choices('ACGT',weights=[(1-gc)/2,gc/2,gc/2,(1-gc)/2],k=len(s))) for k,s in seqs.items()}
 for g in truth:
  if g.kind!='cds':continue
  s=seqs[g.contig][g.left-1:g.right]
  if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
  s=s[:3]+''.join(rng.choices(codons,weights=w,k=(len(s)-6)//3))+s[-3:]
  if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
  out[g.contig][g.left-1:g.right]=s
 for g in truth:
  if g.kind!='cds':continue
  s=seqs[g.contig]
  out[g.contig][g.left-1:g.left+2]=s[g.left-1:g.left+2]
  out[g.contig][g.right-3:g.right]=s[g.right-3:g.right]
 out={k:''.join(s) for k,s in out.items()};gt=[]
 for g in truth:
  s=out[g.contig][g.left-1:g.right]
  if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
  kind=g.kind
  if len(s)%3 or s[-3:] not in score.STOP_CODONS or any(s[i:i+3] in score.STOP_CODONS for i in range(3,len(s)-3,3)):kind='ignore'
  gt.append(score.Gene(g.contig,g.left,g.right,g.strand,kind))
 folder=Path('synthetic')/tag;folder.mkdir(exist_ok=True)
 with open(folder/'genome.fna','w') as f:
  for k,s in out.items():f.write('>'+k+'\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
 with open(folder/'truth.tsv','w') as f:
  f.write('contig\tleft\tright\tstrand\tkind\n')
  for g in gt:f.write(f'{g.contig}\t{g.left}\t{g.right}\t{g.strand}\t{g.kind}\n')
# Three GC profiles and the original low-GC items mixed into short fragments.
inputs=[Path('../dev/mini')/x for x in ['i01','i02','i03']]+[Path('synthetic')/x for x in ['gc50','bias65','bias72']]
for tag,lims in [('diverse_short',(300,1500)),('diverse_long',(1000,30000))]:
 out={};truths=[];ix=0
 for folder in inputs:
  seqs=score.read_genome(folder/'genome.fna');genes=score.read_genes(folder/'truth.tsv')
  for cn,s in seqs.items():
   b=0
   while b<len(s):
    e=min(len(s),b+rng.randint(*lims));n=e-b;ix+=1;new=f'd{ix:06}';rev=rng.random()<.5
    out[new]=s[b:e] if not rev else s[b:e][::-1].translate(score.COMPLEMENT)
    for g in genes:
     if g.contig!=cn or g.left>e or g.right<=b:continue
     lo=max(b,g.left-1);hi=min(e,g.right);kind=g.kind
     if kind=='cds':
      if not b<=g.stop-1<e or hi-lo<90:kind='ignore'
      elif not b<=g.start-1<e:kind='cds5p'
     left,right=lo-b+1,hi-b;st=g.strand
     if rev:left,right=n-right+1,n-left+1;st='-' if st=='+' else '+'
     truths.append(score.Gene(new,left,right,st,kind))
    b=e
  folder=Path('synthetic')/tag;folder.mkdir(exist_ok=True)
  with open(folder/'genome.fna','w') as f:
   for k,s in out.items():f.write('>'+k+'\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
  with open(folder/'truth.tsv','w') as f:
   f.write('contig\tleft\tright\tstrand\tkind\n')
   for g in truths:f.write(f'{g.contig}\t{g.left}\t{g.right}\t{g.strand}\t{g.kind}\n')
