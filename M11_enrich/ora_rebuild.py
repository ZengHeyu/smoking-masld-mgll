"""Recalculate enrichment and matched-control calibration from new 5-seed score exports."""
from pathlib import Path
import pandas as pd,numpy as np,os,gzip,tempfile,sys,math,functools
from collections import defaultdict
from scipy.stats import false_discovery_control as bh
import argparse
ap=argparse.ArgumentParser()
ap.add_argument("--d",required=True,help="补充验证16 archive dir (contains 核对输入 and 35699/out)")
ap.add_argument("--inputs",required=True,help="补充验证15/重建/inputs dir")
ap.add_argument("--out",required=True,help="output dir for comparison.tsv.gz")
D=Path(ap.parse_args().d).resolve()
G=Path(ap.parse_args().inputs).resolve()
OUT=Path(ap.parse_args().out).resolve(); OUT.mkdir(parents=True,exist_ok=True)
ref=D/'核对输入'
S=D/'35699/out'
O=Path(tempfile.mkdtemp(dir=OUT,prefix='ORA_'))
print(O.name,flush=True)
def read(i):return pd.read_table(next(ref.glob(str(i)+'_*')))
a14=set('ALB TTR APOA1 APOA2 APOC3 RBP4 AMBP HP SERPINA1 ASGR1 ASGR2 CPS1 CYP2E1 CYP3A4'.split())
a23=a14|set('APOC1 APOE FGA FGB FGG ORM1 SAA1 SAA2 FTH1'.split())
terms=defaultdict(set);parents={};alt={};ns={}
for block in (G/'go-basic.obo').read_text(encoding='utf8').split('\n[Term]\n')[1:]:
 d=defaultdict(list)
 for line in block.splitlines():
  if line.startswith('['):break
  k,sep,v=line.partition(': ')
  if sep:d[k].append(v)
 if not d['id'] or not d['namespace'] or 'true' in d['is_obsolete']:continue
 k=d['id'][0];ns[k]=d['namespace'][0]
 parents[k]=[t.split()[0] for t in d['is_a']]+[t.split()[1] for t in d['relationship'] if t.startswith('part_of ')]
 for a in d['alt_id']:alt[a]=k
@functools.cache
def ancestors(k):
 return {k}.union(*(ancestors(p) for p in parents[k] if ns.get(p)==ns[k]))
summary=read(35670)
universe=set()
for k in summary.run_id.unique():
 p=S/(k+'_MGLL_全部基因统计.tsv')
 if p.exists():universe.update(pd.read_table(p).gene)
for i in (35682,35687,35692,35697):universe.update(read(i).gene)
with gzip.open(G/'HUMAN-uniprot.gaf.gz','rt',encoding='utf8') as f:
 for l in f:
  if l.startswith('!'):continue
  v=l.split('\t');g=v[2]
  if g not in universe or 'NOT' in v[3].split('|') or v[6]=='ND':continue
  k=alt.get(v[4],v[4])
  if k not in ns or ns[k]!={'P':'biological_process','F':'molecular_function','C':'cellular_component'}.get(v[8]):continue
  for t in ancestors(k):terms['GO_'+{'P':'BP','F':'MF','C':'CC'}[v[8]],t].add(g)
primary=defaultdict(set);aliases=defaultdict(set)
for l in (G/'genes.tsv').read_text(encoding='utf8').splitlines():
 ent,_,_,desc=l.split('\t')
 if ';' not in desc:continue
 names=desc.partition(';')[0].split(',')
 for i,n in enumerate(names):(aliases if i else primary)[n.strip()].add(ent)
idmap={}
for g in universe:
 ids=primary[g] or aliases[g]
 if len(ids)==1:idmap[g]=next(iter(ids))
ids=set(idmap.values())
for l in (G/'links.tsv').read_text(encoding='utf8').splitlines():
 gene,path=l.split('\t')
 if gene in ids:terms['KEGG',path.removeprefix('path:')].add(gene)
bg=defaultdict(set)
for (c,t),v in terms.items():bg[c]|=v
@functools.cache
def prob(n,m,k,x):
 if not x:return 1.
 return sum(math.comb(m,j)*math.comb(n-m,k-j) for j in range(x,min(k,m)+1))/math.comb(n,k)
rows=[]
for (run,role),grp in summary.groupby(['run_id','control_role']):
 score=S/(run+'_MGLL_与对照_全量得分.tsv.gz')
 if not score.exists():continue
 if role=='joint':ctrl=pd.read_table(S/(run+'_39联合对照_清单.tsv')).gene.tolist()
 else:ctrl=read(35680 if run=='Macrophage' else 35685).gene.tolist()
 assert len(set(ctrl))==39
 x=pd.read_table(score);targets=['MGLL']+ctrl
 x=x[x.target.isin(targets)&~x.gene.isin(targets)]
 assert x.target.nunique()==40 and x.groupby(['target','gene']).seed.nunique().eq(5).all()
 gset=set(x.gene.unique())
 calls=x.assign(sig=x.fdr<.05).groupby(['target','gene']).sig.sum()
 fg=[set(calls.loc[t][calls.loc[t]==5].index) for t in targets]
 for context in grp.context:
  allowed=gset-{'2':a14,'3':a23,'5':a23}.get(context[0],set())
  start=len(rows)
  for c in bg:
   transform=lambda x: {idmap[g] for g in x if g in idmap} if c=='KEGG' else x
   pool=transform(allowed)&bg[c]
   selected=[pool&transform(f) for f in fg]
   for (kind,t),members in terms.items():
    if kind!=c:continue
    hit=pool&members
    if not 10<=len(hit)<=300:continue
    probs=[prob(len(pool),len(hit),len(y),len(y&hit)) for y in selected]
    rows.append([run,role,context,c,t,probs[0],sum(v<=probs[0] for v in probs)/40])
  print(run,role,context,len(rows)-start,flush=True)
if rows:
 keys=['run_id','control_role','context','collection','term']
 z=pd.DataFrame(rows,columns=keys+['p','matched_empirical_p'])
 for col,q in [('p','q_BH_four_collections'),('matched_empirical_p','matched_empirical_BH')]:
  z[q]=z.groupby(keys[:3])[col].transform(bh)
 y=z.merge(read(35671),on=keys,how='outer',suffixes=('_new','_old'),indicator=True,validate='one_to_one')
 y.to_csv(OUT/'comparison.tsv',sep='\t',index=False)
 print(y._merge.value_counts())
 for col in ['p','q_BH_four_collections','matched_empirical_p','matched_empirical_BH']:
  m=y[y._merge=='both'];a=m[col+'_new'];b=m[col+'_old']
  print(col,abs(a-b).max(),sum((a<.05)!=(b<.05)))
 print('significant after calibration',sum((z.q_BH_four_collections<.05)&(z.matched_empirical_BH<.05)))
