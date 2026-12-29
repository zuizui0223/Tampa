"""Independent calibration. No imputation of field EI."""
from pathlib import Path
import statistics as st, math,json
src=Path('analysis/364_collect.py').read_text()
exec(src.split('a=list(csv.DictReader')[0]+'\nimport io,'+src.split('import io,')[1])
def sheet(x,i):return json.loads(Path(x+'_L1.xlsx'+str(i)+'.json').read_text())[1:]
m=sheet('Mechanics',1);w=sheet('Morphology',1)
key=lambda r:(r['A'],r['B'],r['C'])
from collections import defaultdict
widths=defaultdict(list)
for r in w:widths[key(r)].append(float(r['E']))
bend=defaultdict(list)
for r in m:
    if float(r['A'])<=2 and 'E' in r and float(r['E'])>0:bend[key(r)].append(float(r['E']))
pairs=[(widths[k][0],st.mean(bend[k])) for k in bend if len(widths[k])==1]
print('CAL364',len(m),len(w),len(sheet('Mechanics',2)),len(sheet('Morphology',2)),len(bend),len(pairs))
if len(pairs)>4:
    x,y=zip(*[(math.log(a),math.log(b)) for a,b in pairs])
    print('WIDTH364',st.correlation(x,y),st.linear_regression(x,y))
    Path('spring364.csv').write_text('width_mm,mean_EI_Nm2\n'+''.join(f'{a},{b}\n' for a,b in pairs))
