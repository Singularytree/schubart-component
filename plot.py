"""Draw the first chart from the stored predictors. Used only for illustration."""
from pathlib import Path
import json
root = Path(__file__).resolve().parent
inner, _ = json.loads((root / 'research' / 'atlas.json').read_text())
def x(b): return 88 + 650*b
def y(L): return 408 - 307*L
ink,muted,teal,rust = '#112f4b','#48647a','#007968','#ba481b'
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="498" viewBox="0 0 1060 498" role="img" aria-labelledby="title desc">',
'<title id="title">Two turns in angular momentum</title>',
'<desc id="desc">The first chart of the Schubart family. Angular momentum rises, falls, and rises again. Dashed orange marks the unstable interval.</desc>',
'<rect width="1060" height="498" fill="#f7fafb" rx="14"/>',
'<g font-family="DejaVu Sans, Arial, sans-serif">']
def txt(a,b,t,size=17,c=ink,anchor='start',weight=400):
    svg.append(f'<text x="{a}" y="{b}" font-size="{size}" fill="{c}" text-anchor="{anchor}" font-weight="{weight}">{t}</text>')
def line(a,b,c,d,col='#d7e3e9',w=1,attr=''):
    svg.append(f'<line x1="{a}" y1="{b}" x2="{c}" y2="{d}" stroke="{col}" stroke-width="{w}" {attr}/>')
txt(32,45,'Two turns in angular momentum',26,ink,'start',700)
line(631,39,667,39,teal,5)
txt(676,45,'Spectrally stable',17)
line(861,39,907,39,rust,5,'stroke-dasharray="9 5"')
txt(917,45,'Unstable',17)
txt(35,87,'L',18,muted,'start',700)
for i in range(6):
    Y=y(i/5)
    line(88,Y,998,Y)
    txt(70,Y+6,f'{i/5:.1f}',16,muted,'end')
for j in range(8):
    X=x(j/5)
    line(X,408,X,414,muted)
    txt(X,437,f'{j/5:.1f}',16,muted,'middle')
line(88,101,88,408,muted)
line(88,408,998,408,muted)
txt(543,474,'Launch height b  ·  first chart at the reference energy',17,muted,'middle')
def points():
    for left,right,p,*_ in inner:
        for j in range(41):
            b=(left+(right-left)*j/40)/1000
            L=sum(int(c)*(j/20-1)**k for k,c in enumerate(p[1]))/10**15
            yield b,L
ps=list(points())
u=max((p for p in ps if .410<=p[0]<=.411),key=lambda p:p[1])
v=min((p for p in ps if .717<=p[0]<=.719),key=lambda p:p[1])
for a,b,c,d in [(0,u[0],teal,''),(u[0],v[0],rust,'stroke-dasharray="10 6"'),(v[0],1.4,teal,'')]:
    p=' '.join(f'{x(t):.2f},{y(s):.2f}' for t,s in ps if a<=t<=b)
    svg.append(f'<polyline points="{p}" fill="none" stroke="{c}" stroke-width="5" stroke-linejoin="round" {d}/>')
for (a,b),label,h in [(u,'0.410 &lt; b₁ &lt; 0.411',-29),(v,'0.717 &lt; b₂ &lt; 0.719',46)]:
    svg.append(f'<circle cx="{x(a)}" cy="{y(b)}" r="7" stroke="{ink}" fill="white" stroke-width="3"/>')
    txt(x(a),y(b)+h,label,18,ink,'middle',700)
svg.append('</g></svg>')
(root/'stability.svg').write_text('\n'.join(svg)+'\n',encoding='utf-8')
