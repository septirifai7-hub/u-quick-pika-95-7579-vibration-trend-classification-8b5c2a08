O=open;from os import*
A,B=[getenv(f'MAKEFUN_{x}PUT_DIR','/'+x.lower()+'put')for x in('IN','OUT')]
f=listdir(A)[0];t,v=eval(O(A+'/'+f).read()).values();S=sorted
a=[(x,y)for x,y in zip(t,v)if y>S(v)[-2]/12]
l=4;o='null'
if len(a)>14 and a[-1][0]-a[0][0]>13:
 n=len(a);s=[S([y for x,y in a[i*n//8:(i+1)*n//8]])[-2]for i in range(8)]
 E=min(S([y for x,y in a[:12]])[-2],S(s)[2]);L=S([y for x,y in a[-12:]])[-2];P=max(s)
 N=lambda h:next((x-2 for i,(x,y)in enumerate(a[:-2])if i>8 and y>h<a[i+1][1]and a[i+2][1]>h),a[-1][0])
 if P>1.34*E and P>1.3*L and L<1.6*E:l,o=2,N(E*1.2)
 elif L>1.15*E:
  o=N(min(E*1.25,(E*L)**.5));l=1-(L/s[5]>1.2)
  if o>t[-1]-14:l,o=4,'null'
 else:l=3
O(B+'/'+f[:-2]+'out','w').write(f'{{"label":"{'sustained_rise step_stable spike_recovery no_change insufficient_data'.split()[l]}","onset_time":{o}}}')
