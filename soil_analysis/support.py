"""Regenerate supporting data. Run with one argument, the output directory."""
from pathlib import Path
from statistics import mean, median
import csv, sys
src=Path(__file__).resolve().parent
out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
def read(path,sep='\t'):
    with path.open(encoding='utf-8-sig') as h:
        return list(csv.DictReader(h,delimiter=sep))
def save(name,header,rows):
    with (out/(name+'.tsv')).open('w',newline='',encoding='utf-8') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)
    print(name,len(rows))

obs=read(src/'inputs/qPCR_replicates.tsv')
values={x['library']: [float(x[k]) if x[k] not in ('','NA') else None for k in ('r1','r2','r3')] for x in obs}
rows=[]
for x in read(src/'inputs/soil.tsv'):
    row=[x['site'],int(x['pit'][-1]),x['depths_cm'].replace('_','–')]
    copies=[]
    for pool in ('iDNA','eDNA'):
        key=x[pool]
        v=values[key]
        m=mean(v) if None not in v else None
        row.extend([key,*v,m])
        copies.append(m)
    rows.append(row+[copies[1]/copies[0] if all(copies) else None])
assert len(rows)==144 and sum(x[-1]!=None for x in rows)==123
assert sum(x[-1]>1 for x in rows if x[-1])==122
for s in ('AZ','SG','LC','NA'):
    vals=[x[-1] for x in rows if x[0]==s and int(x[2].split('–')[0])<20 and x[-1]]
    print(s,len(vals),median(vals))
save('qPCR',['Site','Profile','Depth (cm)']+[pool+' '+field for pool in ('iDNA','eDNA') for field in ('sample ID','R1','R2','R3','mean')]+['eDNA / iDNA'],rows)
