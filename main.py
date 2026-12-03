O=open
from os import*
A,b=[getenv(f'MAKEFUN_{x}PUT_DIR',f'/{x.lower()}put')for x in('IN','OUT')]
f=listdir(A)[0];d=eval(O(A+'/'+f).read());t,v=d['timestamps'],d['values'];n=len(v);c=n//14+1;B=v[::c]*3;p,e=max(B[:3]),B[-1];l=3-2*(e/p>9/8)-(e/p>5/4)*(e>B[-3]*1.05);l=[[l,2][sum(z>e*1.3 for z in B)>3],4][n<15 or t[-1]-t[0]<14 or v[-6]<=p*6/5<v[-2]];O(f'{b}/{f[:-2]}out','w').write(f'{{"label":"{'sustained_rise step_stable spike_recovery no_change insufficient_data'.split()[l]}","onset_time":{[t[(([z>p*1.05 for z in B]+[1]).index(1)*c-c//2)%n],'null'][l>2]}}}')