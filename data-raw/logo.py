# Draws the logo: python3 data-raw/logo.py, then in R
#   rsvg::rsvg_png("data-raw/logo.svg", "man/figures/logo.png", width = 480)
# A snail (Turbo is a genus of sea snails) whose shell is the wheel of a turbocharger. The window shows
# a mixed logistic model: curves of single groups, the population curve, and binary observations.
# The font is Avenir Next (macOS).
import math, sys
W, H = 1038, 1200; cx, cy = W / 2, H / 2
NAVY, DEEP, AMBER, CREAM = '#14304a', '#0c1f33', '#ffb52e', '#fff6e5'
BLADES = ['#2ec4b6', '#7cc6fe', '#ff6b4a', '#b8a1ff']; GROUPS = ['#149c91', '#3b8fe0', '#f0512e', '#8a6be8']
def hexagon(r): return ' '.join(f'{cx + r * math.cos(math.radians(a)):.1f},{cy + r * math.sin(math.radians(a)):.1f}' for a in range(-90, 270, 60))
def path(p, close=False): return 'M' + ' L'.join(f'{x:.1f} {y:.1f}' for x, y in p) + (' Z' if close else '')
def blades(sx, sy, r0, R, n, twist=.62):
    out = ''
    for i in range(n):
        a = 2 * math.pi * i / n; p = []; q = []
        for j in range(41):
            u = j / 40; r = r0 + (R - r0) * u; m = a + twist * u
            h = math.pi / n * (.44 + .28 * u) * (1 if u < .82 else math.sqrt(max(0, 1 - ((u - .82) / .18) ** 2)))
            p.append((sx + r * math.cos(m - h), sy + r * math.sin(m - h))); q.append((sx + r * math.cos(m + h), sy + r * math.sin(m + h)))
        out += f'<path d="{path(p + q[::-1], True)}" fill="{BLADES[i % 4]}"/>'
    return out
def window(sx, sy, r):
    logistic = lambda x, a, s: (sx + x * r / 5, sy + .56 * r - 1.12 * r / (1 + math.exp(-(a + s * x)))); curve = lambda a, s: path([logistic(-6 + .15 * j, a, s) for j in range(81)])
    out = '<g clip-path="url(#window)">'
    for k, (a, s) in enumerate([(3.5, 1.15), (1.85, 1.3), (-1.85, 1.2), (-3.5, 1.3)]): out += f'<path d="{curve(a, s)}" stroke="{GROUPS[k]}" stroke-width="13" fill="none"/>'
    out += f'<path d="{curve(0, 1.25)}" stroke="{NAVY}" stroke-width="29" fill="none"/>'
    for k, x in enumerate([-2.7, -1.75, -.8, .15, 1.1]): out += f'<circle cx="{sx + x * r / 5:.1f}" cy="{sy + .74 * r:.1f}" r="11.5" fill="{GROUPS[k % 4]}"/><circle cx="{sx - x * r / 5:.1f}" cy="{sy - .74 * r:.1f}" r="11.5" fill="{GROUPS[(k + 2) % 4]}"/>'
    return out + '</g>'
sx, sy, R, r0 = 458, 470, 316, 220
body = '<path d="M112 822 C250 808 330 766 430 766 L772 766 C826 766 828 676 838 602 C846 530 940 520 950 602 C960 706 922 822 798 822 Z" fill="%s"/>' % CREAM
for ex, ey, bx in ((850, 432, 880), (940, 446, 914)):
    body += f'<path d="M{bx} 580 Q{ex + 4} 508 {ex} {ey}" stroke="{CREAM}" stroke-width="20" stroke-linecap="round" fill="none"/><circle cx="{ex}" cy="{ey}" r="33" fill="{CREAM}"/><circle cx="{ex + 9}" cy="{ey + 1}" r="15" fill="{DEEP}"/>'
body += f'<path d="M880 668 Q906 686 932 663" stroke="{DEEP}" stroke-width="9" stroke-linecap="round" fill="none"/>'
shell = f'<circle cx="{sx}" cy="{sy}" r="{R + 8}" fill="{DEEP}" stroke="{DEEP}" stroke-width="34"/><circle cx="{sx}" cy="{sy}" r="{R}" fill="{DEEP}" stroke="{AMBER}" stroke-width="19"/>' + blades(sx, sy, r0, R - 19, 16)
shell += f'<circle cx="{sx}" cy="{sy}" r="{r0}" fill="{CREAM}" stroke="{AMBER}" stroke-width="16"/>' + window(sx, sy, r0 - 8)
word = f'<text x="{cx}" y="934" font-family="Avenir Next" font-weight="800" font-size="130" text-anchor="middle" letter-spacing="-2"><tspan fill="{CREAM}">turbo</tspan><tspan fill="{AMBER}">glmm</tspan></text>'
svg = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}"><defs><radialGradient id="bg" cx="50%" cy="42%" r="70%"><stop offset="0" stop-color="{NAVY}"/><stop offset="1" stop-color="{DEEP}"/></radialGradient><clipPath id="hex"><polygon points="{hexagon(566)}"/></clipPath><clipPath id="window"><circle cx="{sx}" cy="{sy}" r="{r0 - 8}"/></clipPath></defs>
<polygon points="{hexagon(596)}" fill="{AMBER}"/><polygon points="{hexagon(566)}" fill="url(#bg)"/><g clip-path="url(#hex)"><g transform="translate(30 34) scale(.93)">{body}{shell}</g>{word}</g></svg>'''
open(sys.argv[1] if len(sys.argv) > 1 else 'data-raw/logo.svg', 'w').write(svg)
