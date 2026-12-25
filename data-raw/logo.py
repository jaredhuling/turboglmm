# Draws the logo: python3 data-raw/logo.py, then in R
#   rsvg::rsvg_png('data-raw/logo.svg', 'man/figures/logo.png', width = 480)
# The font is Avenir Next (macOS).
import math, random
W,H=1038,1200; cx,cy=W/2,H/2
def hexa(r): return ' '.join(f'{cx+r*math.cos(math.radians(a)):.1f},{cy+r*math.sin(math.radians(a)):.1f}' for a in range(-90,270,60))
def path(pts,close=False): return 'M'+' L'.join(f'{x:.1f} {y:.1f}' for x,y in pts)+(' Z' if close else '')
NAVY,DEEP,AMBER,CORAL,TEAL,SKY,CREAM='#14304a','#0c1f33','#ffb52e','#ff6b4a','#2ec4b6','#7cc6fe','#fff6e5'
def frame(body,bg1=NAVY,bg2=DEEP,edge=AMBER,extra=''):
    return f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}"><defs><radialGradient id="bg" cx="50%" cy="42%" r="70%"><stop offset="0" stop-color="{bg1}"/><stop offset="1" stop-color="{bg2}"/></radialGradient><clipPath id="hx"><polygon points="{hexa(566)}"/></clipPath>{extra}</defs>
<polygon points="{hexa(596)}" fill="{edge}"/><polygon points="{hexa(566)}" fill="url(#bg)"/><g clip-path="url(#hx)">{body}</g></svg>'''
def word(y,size=128,c1=CREAM,c2=AMBER,x=cx): return f'<text x="{x}" y="{y}" font-family="Avenir Next" font-weight="800" font-size="{size}" text-anchor="middle" letter-spacing="-2"><tspan fill="{c1}">turbo</tspan><tspan fill="{c2}">glmm</tspan></text>'

# The shell is a turbocharger housing: shell = turbocharger housing with an impeller; trail = group lines around a mean line
def snail():
    b=''; random.seed(7); sx,sy=560,470; cols=[TEAL,SKY,CORAL,'#b8a1ff',TEAL,SKY,CORAL]
    # trail: random intercepts and slopes behind the shell
    for i,(a,sl) in enumerate([(-150,.16),(-98,-.06),(-52,.10),(48,-.12),(92,.05),(140,-.18),(8,.2)]):
        pts=[(x, sy+20+a+ sl*(x-sx)) for x in (20,sx-60)]
        b+=f'<path d="{path(pts)}" stroke="{cols[i]}" stroke-width="9" stroke-linecap="round" opacity=".75" fill="none"/>'
    b+=f'<path d="{path([(20,sy+62),(sx-60,sy+20)])}" stroke="{AMBER}" stroke-width="20" stroke-linecap="round"/>'
    # body
    b+=f'<path d="M215 742 C330 728 380 690 470 690 L735 690 C800 690 800 610 812 540 C820 480 905 470 915 545 C925 640 890 742 770 742 Z" fill="{CREAM}"/>'
    for ex,ey in ((838,392),(912,402)): b+=f'<path d="M{(862 if ex<870 else 892)} 520 Q{ex+4} 460 {ex} {ey}" stroke="{CREAM}" stroke-width="17" stroke-linecap="round" fill="none"/><circle cx="{ex}" cy="{ey}" r="27" fill="{CREAM}"/><circle cx="{ex+8}" cy="{ey+1}" r="12" fill="{DEEP}"/>'
    b+=f'<path d="M858 603 Q882 620 906 600" stroke="{DEEP}" stroke-width="8" stroke-linecap="round" fill="none"/>'
    # housing: spiral with growing radius and an outlet
    out=[];r0=176;r1=262
    for k in range(22,361,2):
        t=math.radians(k-90); r=r0+(r1-r0)*k/360; out.append((sx+r*math.cos(t), sy+r*math.sin(t)))
    ox=sx; top=sy-r1
    out+= [(ox+205,top),(ox+205,sy-r0+4),(ox+62,sy-r0+4)]
    b+=f'<path d="{path(out,True)}" fill="{AMBER}" stroke="{DEEP}" stroke-width="10" stroke-linejoin="round"/>'
    b+=f'<rect x="{ox+192}" y="{top-14}" width="34" height="{r1-r0+34}" rx="8" fill="{CORAL}" stroke="{DEEP}" stroke-width="10"/>'
    ridge=[]
    for k in range(75,361,3):
        t=math.radians(k-90); r=172+ (r1-r0)*k/360*.55; ridge.append((sx+r*math.cos(t), sy+r*math.sin(t)))
    b+=f'<path d="{path(ridge)}" stroke="#e08f00" stroke-width="10" fill="none" stroke-linecap="round"/>'
    b+=f'<circle cx="{sx}" cy="{sy}" r="150" fill="{DEEP}"/>'
    n=11
    for i in range(n):
        a=2*math.pi*i/n; p=[];q=[]
        for j in range(21):
            u=j/20; r=30+112*u; p.append((sx+r*math.cos(a+.95*u),sy+r*math.sin(a+.95*u))); q.append((sx+r*math.cos(a+.95*u+.10+.20*u),sy+r*math.sin(a+.95*u+.10+.20*u)))
        b+=f'<path d="{path(p+q[::-1],True)}" fill="{[TEAL,SKY,CREAM][i%3]}"/>'
    b+=f'<circle cx="{sx}" cy="{sy}" r="36" fill="{AMBER}" stroke="{DEEP}" stroke-width="8"/>'
    b=f'<g transform="translate(-8 24) scale(1.0)">{b}</g>'
    b+=word(912,132)
    return frame(b)
open('data-raw/logo.svg', 'w').write(snail())
