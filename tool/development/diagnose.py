import sys,csv,subprocess,os
from pathlib import Path
sys.path.insert(0,'..');import score
for item in sys.argv[1:] or ['i01','i02','i03']:
 folder=Path('../dev/mini')/item;out=Path('diagnostics')/item;out.mkdir(parents=True,exist_ok=True)
 env=dict(os.environ,GENE_DUMP=str(out/'candidates.tsv'))
 subprocess.run(['./genecaller/run.sh',str(folder/'genome.fna'),str(out/'out.gff3'),'8'],env=env,check=True,stderr=subprocess.DEVNULL)
 seqs=score.read_genome(folder/'genome.fna');truth=score.read_genes(folder/'truth.tsv');counted={g.key:g for g in truth if g.kind=='cds'}
 pred=score.read_predictions(out/'out.gff3',{k:len(s) for k,s in seqs.items()})
 matched,fp=score.sort_predictions(pred.valid,seqs,counted,score.IntervalIndex([g for g in truth if g.kind=='ignore'],by_strand=True))
 cand={}
 for c in csv.DictReader(open(out/'candidates.tsv'),delimiter='\t'):
  key=(c['contig'],c['strand'],int(c['right'] if c['strand']=='+' else c['left']))
  if key not in cand or (int(c['selected']),float(c['score']))>(int(cand[key]['selected']),float(cand[key]['score'])):cand[key]=c
 print('\n'+item)
 index=score.IntervalIndex(pred.valid,by_strand=False)
 for g in counted.values():
  if g.key in matched:continue
  s=seqs[g.contig][g.left-1:g.right]
  if g.strand=='-':s=s[::-1].translate(score.COMPLEMENT)
  print('FN',g.left,g.right,g.strand,len(s),s[:3],cand.get(g.key),[(p.left,p.right,p.strand,r-l+1) for p,l,r in index.overlapping(g)])
 for g in fp:
  print('FP',g.left,g.right,g.strand,g.right-g.left+1,cand[g.key],score.classify_false_positive(g,score.IntervalIndex(truth,by_strand=False)))
