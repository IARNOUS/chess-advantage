from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
import csv,math,os
from reportlab.pdfbase.pdfmetrics import Font
fonts=Path(os.getenv("CHESS_FONT_DIR","C:/Windows/Fonts"))
for alias,file,fallback in [("A","arial","Helvetica"),("B","arialbd","Helvetica-Bold")]:
 path=fonts/(file+".ttf")
 fm.registerFont(TTFont(alias,str(path)) if path.exists() else Font(alias,fallback,"WinAnsiEncoding"))
import numpy as np
def read(f):
 return [{k:(v if k in ('month','control','selection') else float(v)) for k,v in r.items()} for r in csv.DictReader(open(f+'.csv'))]
S,G,B,E,C=map(read,['samples','bands','bins','near_equal','checks'])
tc=['1+0','3+0','3+2','5+0','10+0','10+5']
def med(rows,k):return np.median([r[k] for r in rows])
def subset(rows,c):return [r for r in rows if r['control']==c]
# Vector artwork, reused unchanged in the manuscript and the standalone PDF files.
sample=[r for r in B if r['month']=='2026-11' and r['control']=='3+0' and r['band']==1800]
example=next(r for r in G if r['month']=='2026-11' and r['control']=='3+0' and r['band']==1800)
def textat(x,b,s,n=9,bold=False,center=0,shade=0):
 font='B' if bold else 'A';s=str(s).replace('-','−')
 x-=center*fm.stringWidth(s,font,n)
 c.setFillGray(shade);c.setFont(font,n);c.drawString(x,b,s)
def line(x1,y1,x2,y2,width=.6,gray=.12,dash=None):
 c.setLineWidth(width);c.setStrokeGray(gray);c.setDash(dash or []);c.line(x1,y1,x2,y2);c.setDash([])
def point(x,y,r=2,solid=True,gray=0):
 c.setStrokeGray(gray);c.setLineWidth(.8);c.setFillGray(gray if solid else 1);c.circle(x,y,r,stroke=1,fill=1)
def rect(x,y,w,h,v):
 c.setFillGray(v);c.rect(x,y,w,h,stroke=0,fill=1)
def axes(x,b,w,H,xlim,ylim,xt,yt):
 X=lambda u:x+w*(u-xlim[0])/(xlim[1]-xlim[0])
 Y=lambda v:b+H*(v-ylim[0])/(ylim[1]-ylim[0])
 for v in yt:
  line(x,Y(v),x+w,Y(v),.42,.84)
  textat(x-5,Y(v)-3,v,8.5,center=1)
 for v in xt:
  line(X(v),b,X(v),b-3)
  textat(X(v),b-13,v,8.5,center=.5)
 line(x,b,x+w,b);line(x,b,x,b+H)
 return X,Y
def title(x,y,i,s):
 textat(x,y,i,11,True);textat(x+17,y,s,9.6,True)
def curve(pts,w=1,g=0,dash=None):
 c.setStrokeGray(g);c.setLineWidth(w);c.setDash(dash or []);p0=c.beginPath();p0.moveTo(*pts[0])
 for a,b in pts[1:]:p0.lineTo(a,b)
 c.drawPath(p0);c.setDash([])
def fig1():
 title(1,192,'A','Duration in one rating bin')
 title(268,192,'B','Skewness across 3,826 bins')
 X,Y=axes(28,39,212,130,(0,155),(0,16),[0,30,60,90,120,150],[0,4,8,12,16])
 a=np.load('2026-11.npz')['b1'];a=a[(a[:,0]==1800)&(a[:,1]==-25)]
 r=next(z for z in sample if z['bin']==-25)
 assert r['n']==sum(a[:,4])
 edges=np.arange(-.5,155,5);cnt=np.histogram(a[:,3],edges,weights=a[:,4])[0]*100/r['n']
 for j,v in enumerate(cnt):rect(X(j*5),Y(0),X(5)-X(0)-.55,Y(v)-Y(0),.71)
 def surv(u):
  z=r['pe'];u=(u-example['shift_joint'])/example['tau_joint']
  if u<.006:return 1
  j=np.arange(120);d=2*j+1;rate=d*d*np.pi**2/8+z*z/2
  return np.cosh(z)*np.pi/2*np.sum((-1.)**j*d*np.exp(-rate*u)/rate)
 vals=-np.diff([surv(u) for u in edges])*100
 assert max(vals)<16
 curve([(X(5*j+2.5),Y(v)) for j,v in enumerate(vals)],1.55)
 textat(28,175,'Games per five plies (%)',8.5);textat(132,10,'Game length (plies)',9.2,center=.5)
 rect(154,156,10,7,.71);textat(169,156,'Observed',8.6);line(154,146,164,146,1.5);textat(169,143,'Model',8.6)
 X,Y=axes(302,39,207,130,(.35,2.07),(.5,6.5),[.5,1,1.5,2],[])
 for j,ctrl in enumerate(tc):
  a0=Y(6-j);textat(295,a0-3,ctrl,9,True,1)
  a=np.array([r['skew'] for r in subset(B,ctrl)])
  lo,q,m,u,hi=np.percentile(a,[0,25,50,75,100])
  line(X(lo),a0,X(hi),a0,.95,.37)
  rect(X(q),a0-4,X(u)-X(q),8,.27);line(X(m),a0-4,X(m),a0+4,1.45,1)
  for v in [lo,hi]:line(X(v),a0-2,X(v),a0+2)
 line(X(1.96),39,X(1.96),169,1,0,[3,2]);textat(X(1.96),175,'Zero drift',8.5,center=1)
 textat(405,10,'Skewness',9.2,center=.5)
def fig2():
 for j,(name,obs,model,ylim,yt) in enumerate([('White wins (%)','white','pe',[30,75],[30,40,50,60,70]),('Mean (plies)','mean','mean_pred',[62,67],[62,63,64,65,66,67]),('SD (plies)','sd','sd_pred',[26,29],[26,27,28,29])]):
  x=23+175*j;title(x-20,330,'ABC'[j],name)
  X,Y=axes(x,208,136,108,(-170,170),ylim,[-150,0,150],yt)
  line(X(0),208,X(0),316,.45,.68,[2,2])
  curve([(X(r['gap']),Y(r[model] if j else 100/(1+math.exp(-2*r[model])))) for r in sample],1.35,.18)
  for r in sample:point(X(r['gap']),Y(r[obs] if j else 100*r[obs]/r['n']),2.1,False)
 textat(260,179,'White rating minus Black rating (points)',9.2,center=.5)
 title(3,154,'D','Drift coefficients in all 289 groups')
 X,Y=axes(25,28,232,113,(0,3.3),(-.1,3.3),[0,1,2,3],[0,1,2,3])
 line(X(0),Y(0),X(3.3),Y(3.3),.9,.23,[4,2])
 for r in G:point(X(r['win']),Y(r['length']),1.35,False,.23)
 textat(135,1,'Estimated from winners',9,center=.5)
 c.saveState();c.translate(5,83);c.rotate(90);textat(0,0,'From duration',8.8,center=.5);c.restoreState()
 for j,(i,v) in enumerate([('275','below the equality line'),('14','above the equality line'),('40','duration fits at zero')]):
  yy=120-28*j;textat(317,yy,i,14,True,1);textat(330,yy+1,v,9.1)
 line(282,49,513,49,.55,.6)
 point(286,32,2.1,False);textat(296,29,'Observed (A–C) or fitted pair (D)',8.6)
 line(282,16,293,16,1.3);textat(298,13,'Joint model (A–C)',8.6)
def fig3():
 T=read('baseline_check')
 for j,m in enumerate(['M','S']):
  x=39+251*j;title(x-32,218,'AB'[j],['Mean duration','Standard deviation'][j])
  vals=[]
  for k,t0 in enumerate(tc):
   for i,mo in enumerate(sorted(set(r['month'] for r in T))):
    a=[r for r in T if r['control']==t0 and r['month']==mo]
    vals.append((k,i,*[np.average([r[z+m]-r['flat'+m] for r in a],weights=[r['n'] for r in a]) for z in ['free','joint']]))
  mx=max(abs(u) for r in vals for u in r[2:]);lim=.12 if mx<=.12 else math.ceil(mx*10)/10
  X,Y=axes(x,47,188,157,(-lim,lim),(-.5,5.5),[-lim,0,lim],[])
  line(X(0),47,X(0),204,1,0,[2,2])
  for k,i,a,b in vals:
   yy=Y(5-k)+(1.5-i)*5
   if i==0:textat(x-6,Y(5-k)-3,tc[k],9,True,1)
   line(X(a),yy,X(b),yy,.8,.53);point(X(b),yy,1.8,True);point(X(a),yy,1.8,False)
  textat(x,20,'Better than flat',8.5);textat(x+188,20,'Worse than flat',8.5,center=1)
 point(88,5,2,True);textat(96,2,'Joint drift',8.8);point(181,5,2,False);textat(189,2,'Separate drift',8.8);textat(307,2,'Error minus flat forecast error (plies)',8.8)
def fig4():
 c.saveState();c.translate(1,166);c.rotate(90);textat(0,0,'Upset minus favorite win (moves)',8.8,center=.5);c.restoreState()
 for j,ctrl in enumerate(tc):
  x=30+171*(j%3);base=186-(j//3)*144
  title(x-20,base+115,'ABCDEF'[j],ctrl)
  X,Y=axes(x,base,137,105,(850,2150),(-1,1.04),[900,1500,2100],[-1,0,1])
  line(x,Y(0),x+137,Y(0),.8,.1,[3,2])
  z=subset(G,ctrl)
  for mo in sorted(set(a['month'] for a in z)):
   curve([(X(a['band']+100),Y(a['upset'])) for a in z if a['month']==mo and 800<=a['band']<2200],.75,.61)
  pts=[(X(v+100),Y(med([a for a in z if a['band']==v],'upset'))) for v in range(800,2200,200)]
  curve(pts,1.45)
  for xx,vv in pts:point(xx,vv,1.8)
 textat(260,11,'Mean rating (band midpoint)',9.3,center=.5)
def evidence():
 rows=list(csv.DictReader(open('ending_slopes.csv')))
 title(1,214,'A','Upset slope by ending')
 title(270,214,'B','Long minus short response')
 X,Y=axes(35,47,200,144,(-.04,.155),(-.55,5.55),[0,.05,.1,.15],[])
 line(X(0),47,X(0),191,1,.25,[2,2])
 for j,ctrl in enumerate(tc):
  textat(30,Y(5-j)-3,ctrl,8.5,True,1)
  for k,label in enumerate(['mate','other']):
   vals=[float(r['slope']) for r in rows if r['control']==ctrl and r['ending']==label]
   for m,v in enumerate(vals):
    point(X(v),Y(5-j)+(1-2*k)*5+(m-2)*1.35,1.8,k==0)
 textat(135,18,'Full moves per 100 rating points',9,center=.5)
 point(51,4,2);textat(59,1,'Checkmate',8.5)
 point(137,4,2,False);textat(145,1,'Other board win',8.5)
 z=[r for r in csv.DictReader(open('window_endpoints.csv')) if r['rule']=='played' and r['stage']=='difference']
 X,Y=axes(298,47,210,144,(835,2165),(-2.2,3.65),list(range(900,2200,200)),[-2,-1,0,1,2,3])
 line(298,Y(0),508,Y(0),.8,.2,[2,2])
 for k,label in enumerate(['conditional','net_half']):
  for month in sorted(set(r['month'] for r in z)):
   pts=[(X(int(r['midpoint'])),Y(float(r[label]))) for r in z if r['month']==month]
   curve(pts,.55,.73)
  pts=[(X(i),Y(np.median([float(r[label]) for r in z if int(r['midpoint'])==i]))) for i in range(900,2200,200)]
  curve(pts,1.25,0,[4,2] if k else None)
  for x,y in pts:point(x,y,2.1,k==0)
 textat(298,196,'Percentage points per 100 gap points',8.5)
 textat(403,18,'Mean rating (band midpoint)',9,center=.5)
 point(296,4,2);textat(303,1,'Among board wins',8.5)
 point(401,4,2,False);textat(409,1,'Net among entrants',8.5)
def profiles():
 rows=list(csv.DictReader(open('move_profiles.csv')))
 for i,ctrl in enumerate(tc[:3]):
  x=26+174*i
  title(x-19,178,'ABC'[i],ctrl)
  X,Y=axes(x,50,140,116,(0,60),(52,63),[0,10,20,30,40,50,60],[52,54,56,58,60,62])
  for b in (1100,2100):
   z=[r for r in rows if r['control']==ctrl and int(r['midpoint'])==b and int(r['start'])<=51]
   for label in ['constant','both']:
    pts=[(X(int(r['start'])+4.5),Y(float(r[label]))) for r in z]
    curve(pts,1.25 if label=='both' else .85,.04 if b==2100 else .43,[3,2] if label=='constant' else None)
   for r in z:
    point(X(int(r['start'])+4.5),Y(float(r['observed'])),2.3,b==2100)
 textat(259,21,'Final move (ten-move intervals)',9,center=.5)
 textat(262,193,'Favorite win share (%)',9,True,center=.5)
 point(27,5,2.3,False);textat(35,2,'1100 band',8.6)
 point(119,5,2.3);textat(127,2,'2100 band',8.6)
 line(212,5,233,5,1.35);textat(240,2,'Variable start and drift',8.6)
 line(371,5,392,5,.95,.06,[3,2]);textat(399,2,'Constant gap slope',8.6)
def marginal():
 rows=[r for r in csv.DictReader(open('timing_scale_duration.csv')) if r['fit_scale']=='30' and r['model']=='both']
 def five(method,key):
  a=[100*float(r[key]) for r in rows if r['method']==method]
  assert len(a)==80 and abs(sum(a)-100)<1e-8
  return np.array(a).reshape(16,5).sum(axis=1)
 obs=five('fixed','observed')
 for i,mode in enumerate(['fixed','mean_matched']):
  left=28+261*i
  title(left-23,182,'AB'[i],['Time unit of 30 moves','Time unit matched to each mean'][i])
  X,Y=axes(left,41,217,117,(0,80),(0,18),[0,10,20,30,40,50,60,70,80],[0,4,8,12,16])
  textat(left,164,'Games per five moves (%)',8.7)
  for j,v in enumerate(obs):
   rect(X(5*j)+.6,Y(0),X(5)-X(0)-1.2,Y(v)-Y(0),.75)
  pts=[(X(5*j+2.5),Y(v)) for j,v in enumerate(five(mode,'core'))]
  curve(pts,1.2)
  for xx,yy in pts:point(xx,yy,1.6)
  textat(left+109,13,'Final move',9,center=.5)
  rect(left+122,141,12,6,.75);textat(left+140,141,'Observed',8.3)
  line(left+122,131,left+134,131,1.2);point(left+128,131,1.6)
  textat(left+140,128,'Model',8.3)
for i,(fn,height) in enumerate([(fig4,315),(evidence,229),(profiles,207),(marginal,197),(fig1,208),(fig2,346),(fig3,231)],1):
 label=str(i) if i<=4 else 'S'+str(i-4)
 c=Canvas('Figure_'+label+'.pdf',pagesize=(544,height+18),invariant=1)
 c.translate(12,9)
 fn()
 c.showPage()
 c.save()

