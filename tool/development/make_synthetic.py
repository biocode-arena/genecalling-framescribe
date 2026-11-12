from pathlib import Path
import sys,random,math,collections
sys.path.insert(0,'..');import score
rng=random.Random(1407)
root=Path('synthetic');root.mkdir(exist_ok=True)
inputs=[]
for item in ('i01','i02','i03','i04','i05'):
 p=Path('../dev/mini')/item
 inputs.append((item,score.read_genome(p/'genome.fna'),score.read_genes(p/'truth.tsv')))
def save(name,seqs,genes):
 p=root/name;p.mkdir(exist_ok=True)
 with open(p/'genome.fna','w') as f:
  for k,s in seqs.items():f.write('>'+k+'\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
 with open(p/'truth.tsv','w') as f:
  f.write('contig\tleft\tright\tstrand\tkind\n')
  for g in genes:f.write(f'{g.contig}\t{g.left}\t{g.right}\t{g.strand}\t{g.kind}\n')
for name,lens in [('mixed_short',(300,1500)),('mixed_long',(1000,30000))]:
 out={};gt=[];count=0
 for item,seqs,genes in inputs[:3]:
  for ctg,s in seqs.items():
   b=0
   while b<len(s):
    e=min(len(s),b+rng.randint(*lens));n=e-b;count+=1;cn=f's{count:06}';rev=rng.random()<0.5
    out[cn]=s[b:e] if not rev else s[b:e][::-1].translate(score.COMPLEMENT)
    for g in genes:
     if g.contig!=ctg or g.left>e or g.right<=b:continue
     lo=max(b,g.left-1);hi=min(e,g.right)
     kind=g.kind
     if kind=='cds':
      stop_on=b<=g.stop-1<e
      if not stop_on or hi-lo<90:kind='ignore'
      elif not b<=g.start-1<e:kind='cds5p'
     left,right=lo-b+1,hi-b;st=g.strand
     if rev:left,right=n-right+1,n-left+1;st='-' if st=='+' else '+'
     gt.append(score.Gene(cn,left,right,st,kind))
    b=e
 save(name,out,gt)
# Simulated recodings retain the development gene locations, without adding external data.
name,seqs,genes=inputs[0]
# Codon probabilities from this development item's annotated coding regions.
counts=collections.Counter()
for g in genes:
 if g.kind!='cds':continue
 s=seqs[g.contig][g.left-1:g.right]
 if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
 counts.update(s[i:i+3] for i in range(3,len(s)-3,3))
for target in [0.50,0.65,0.73]:
 codons=[c for c in counts if c not in score.STOP_CODONS]
 lo,hi=-5,10
 for it in range(60):
  theta=(lo+hi)/2;w=[counts[c]*math.exp(theta*(c.count('G')+c.count('C'))) for c in codons]
  gc=sum(x*(c.count('G')+c.count('C'))/3 for x,c in zip(w,codons))/sum(w)
  if gc<target:lo=theta
  else:hi=theta
 out={k:list(rng.choices('ACGT',weights=[(1-target)/2,target/2,target/2,(1-target)/2],k=len(s))) for k,s in seqs.items()}
 for g in genes:
  if g.kind!='cds':continue
  s=seqs[g.contig][g.left-1:g.right]
  if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
  rec=s[:3]+''.join(rng.choices(codons,weights=w,k=(len(s)-6)//3))+s[-3:]
  if g.strand=='-':rec=rec[::-1].translate(score.COMPLEMENT)
  out[g.contig][g.left-1:g.right]=rec
 save('gc'+str(round(100*target)),{k:''.join(s) for k,s in out.items()},genes)
# A code-25-like variant of a standard-code development item.
for key,source,change,cod in [('tga_reassigned',0,{'GGT','GGC','GGA','GGG'},'TGA'),('tag_reassigned',3,{'CAG','CAA'},'TAG')]:
 _,seqs,genes=inputs[source];out={k:list(s) for k,s in seqs.items()}
 for g in genes:
  if g.kind!='cds':continue
  s=seqs[g.contig][g.left-1:g.right]
  if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
  c=[s[i:i+3] for i in range(0,len(s),3)]
  for i in range(1,len(c)-1):
   if c[i] in change and rng.random()<0.5:c[i]=cod
  if c[-1]==cod:c[-1]='TAA'
  s=''.join(c)
  if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
  out[g.contig][g.left-1:g.right]=s
 save(key,{k:''.join(s) for k,s in out.items()},genes)
