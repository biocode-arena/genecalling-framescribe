from pathlib import Path
import sys,subprocess,json
sys.path.insert(0,'..');import score
out=Path(sys.argv[1] if len(sys.argv)>1 else 'eval_small_stress')
vals=[]
for src in sorted(Path('small_stress').iterdir()):
 dest=out/src.name;dest.mkdir(parents=True,exist_ok=True)
 subprocess.run(['./genecaller/run.sh',str(src/'genome.fna'),str(dest/'out.gff3'),'8'],check=True,stderr=subprocess.DEVNULL)
 sc=score.score_one(Path('small_stress'),out,Path('small_stress'),src.name);vals.append(sc.f1)
 print(src.name, 'F1',round(sc.f1,4),'P',round(sc.precision,4),'R',round(sc.recall,4),'start',round(sc.start_acc,4))
print('MEAN',sum(vals)/len(vals))
