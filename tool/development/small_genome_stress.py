from pathlib import Path
import sys
sys.path.insert(0,'..');import score
for src in [Path('../dev/mini')/s for s in ['i01','i02','i03']]+[Path('synthetic')/s for s in ['gc50','bias65','bias72']]:
 seqs=score.read_genome(src/'genome.fna');gt=score.read_genes(src/'truth.tsv');name=max(seqs,key=lambda k:len(seqs[k]));s=seqs[name]
 for n,b in [(40000,50000),(100000,200000),(170000,350000)]:
  e=min(len(s),b+n);sub=s[b:e];genes=[]
  for g in gt:
   if g.contig!=name or g.left>e or g.right<=b:continue
   lo=max(b,g.left-1);hi=min(e,g.right);kind=g.kind
   if kind=='cds':
    if not b<=g.stop-1<e or hi-lo<90:kind='ignore'
    elif not b<=g.start-1<e:kind='cds5p'
   genes.append(score.Gene('small',lo-b+1,hi-b,g.strand,kind))
  dest=Path('small_stress')/(src.name+'_'+str(n));dest.mkdir(parents=True,exist_ok=True)
  (dest/'genome.fna').write_text('>small\n'+'\n'.join(sub[i:i+80] for i in range(0,len(sub),80))+'\n')
  with open(dest/'truth.tsv','w') as f:
   f.write('contig\tleft\tright\tstrand\tkind\n')
   for g in genes:f.write(f'{g.contig}\t{g.left}\t{g.right}\t{g.strand}\t{g.kind}\n')
