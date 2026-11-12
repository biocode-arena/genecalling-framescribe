from pathlib import Path
import sys
sys.path.insert(0,'..');import score
for folder in Path('synthetic').iterdir():
 if folder.name.startswith('mixed'):continue
 src='i04' if folder.name=='tag_reassigned' else 'i01'
 orig=score.read_genome(Path('../dev/mini')/src/'genome.fna')
 genes=score.read_genes(Path('../dev/mini')/src/'truth.tsv')
 seqs=score.read_genome(folder/'genome.fna');seqs={k:list(s) for k,s in seqs.items()}
 for g in genes:
  if g.kind!='cds':continue
  s=orig[g.contig][g.left-1:g.right]
  if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
  end=s[-3:]
  if folder.name=='tga_reassigned' and end=='TGA':end='TAA'
  if folder.name=='tag_reassigned' and end=='TAG':end='TAA'
  if g.strand=='+':
   seqs[g.contig][g.left-1:g.left+2]=s[:3]
   seqs[g.contig][g.right-3:g.right]=end
  else:
   seqs[g.contig][g.right-3:g.right]=s[:3][::-1].translate(score.COMPLEMENT)
   seqs[g.contig][g.left-1:g.left+2]=end[::-1].translate(score.COMPLEMENT)
 seqs={k:''.join(s) for k,s in seqs.items()}
 stops={'TAA','TAG','TGA'}
 if folder.name=='tga_reassigned':stops.remove('TGA')
 if folder.name=='tag_reassigned':stops.remove('TAG')
 gt=[]
 for g in genes:
  s=seqs[g.contig][g.left-1:g.right]
  if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
  kind=g.kind
  if len(s)%3 or s[-3:] not in stops or any(s[p:p+3] in stops for p in range(3,len(s)-3,3)):kind='ignore'
  gt.append(score.Gene(g.contig,g.left,g.right,g.strand,kind))
 with open(folder/'genome.fna','w') as f:
  for k,s in seqs.items():f.write('>'+k+'\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n')
 with open(folder/'truth.tsv','w') as f:
  f.write('contig\tleft\tright\tstrand\tkind\n')
  for g in gt:f.write(f'{g.contig}\t{g.left}\t{g.right}\t{g.strand}\t{g.kind}\n')
