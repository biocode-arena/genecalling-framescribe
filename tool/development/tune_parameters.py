from pathlib import Path
import os,sys,itertools,subprocess,csv
sys.path.insert(0,'..');import score
items=['i01','i02','i03'];data={}
for item in items:
 folder=Path('../dev/mini')/item;s=score.read_genome(folder/'genome.fna');data[item]=(s,score.read_genes(folder/'truth.tsv'))
out=Path('tuning_output');out.mkdir(exist_ok=True)
results=[]
for penalty,lw,short in itertools.product([3,4,6,8],[0,0.005,0.01,0.02],[0.12,0.2]):
 row={'penalty':penalty,'length':lw,'short':short}
 env=dict(os.environ,GENE_PENALTY=str(penalty),LEN_WEIGHT=str(lw),SHORT_PENALTY=str(short),RARE_STARTS='0')
 vals=[]
 for item in items:
  dest=out/(item+'.gff3')
  subprocess.run(['./genecaller/run.sh',str(Path('../dev/mini')/item/'genome.fna'),str(dest),'8'],env=env,stderr=subprocess.DEVNULL,check=True)
  seqs,truth=data[item];pred=score.read_predictions(dest,{k:len(s) for k,s in seqs.items()});sc=score.score_item(seqs,truth,None,pred)
  row[item]=sc.f1;vals.append(sc.f1)
 row['mean']=sum(vals)/len(vals);results.append(row)
results.sort(key=lambda r:r['mean'],reverse=True)
with open('tuning.csv','w') as f:
 writer=csv.DictWriter(f,fieldnames=results[0]);writer.writeheader();writer.writerows(results)
for row in results[:12]:print(row)
