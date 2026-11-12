from pathlib import Path
import sys,csv,collections
sys.path.insert(0,'..');import score
folder=Path('synthetic/mixed_short');seqs=score.read_genome(folder/'genome.fna');truth=score.read_genes(folder/'truth.tsv')
counted={g.key:g for g in truth if g.kind in score.COUNTED_KINDS};pred=score.read_predictions(Path('short_debug.gff3'),{k:len(s) for k,s in seqs.items()})
matched,fp=score.sort_predictions(pred.valid,seqs,counted,score.IntervalIndex([g for g in truth if g.kind=='ignore'],by_strand=True))
cand={}
for c in csv.DictReader(open('short_candidates.tsv'),delimiter='\t'):
 key=(c['contig'],c['strand'],int(c['right'] if c['strand']=='+' else c['left']))
 if key not in cand or (int(c['selected']),float(c['score']))>(int(cand[key]['selected']),float(cand[key]['score'])):cand[key]=c
stats=collections.Counter()
for g in counted.values():
 if g.key in matched:stats[(g.kind,'matched')]+=1;continue
 c=cand.get(g.key);reason='absent' if not c else 'negative' if float(c['score'])<=0 else 'conflict'
 ln=g.right-g.left+1;group='<150' if ln<150 else '<300' if ln<300 else '<600' if ln<600 else 'long'
 stats[(g.kind,reason)]+=1;stats[(group,reason)]+=1
 print('FN',g,'len',ln,'seq',len(seqs[g.contig]),'GC',round((seqs[g.contig].count('G')+seqs[g.contig].count('C'))/len(seqs[g.contig]),3),c)
print(stats)
