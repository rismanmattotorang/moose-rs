#!/usr/bin/env python3
# This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
# Licensed under LGPL 2.1, see LICENSE.
"""Draws the logo of moose-rs and everything made from it: a moose of finite elements, coloured
like a field. The drawing is made here from coordinates; nothing is taken from another logo.

  scripts/logo.py      needs rsvg-convert (librsvg), and iconutil of macOS for the .icns
"""
import pathlib, shutil, subprocess, tempfile

# colour map viridis (CC0)
V=[(68,1,84),(72,40,120),(62,74,137),(49,104,142),(38,130,142),(31,158,137),(53,183,121),(110,206,88),(181,222,43),(253,231,37)]
def vir(t):
    t=max(0,min(.9999,t))*9; i=int(t); f=t-i
    return tuple(V[i][k]+(V[i+1][k]-V[i][k])*f for k in range(3))
def hx(c): return '#%02x%02x%02x'%tuple(int(round(max(0,min(255,v)))) for v in c)
def mix(a,b,f): return tuple(a[k]+(b[k]-a[k])*f for k in range(3))
def build(P, ANT, EAR, HEAD, col, sc, cy0):
    o=[]
    for g in (EAR,ANT,HEAD):
        for t in g:
            for s in (1,-1):
                pts=[P[n] for n in t]
                cx=sum(p[0] for p in pts)/3; cy=sum(p[1] for p in pts)/3
                c=hx(col(s*cx,cy,t,s,g))
                q=' '.join(f'{512+s*p[0]*sc:.1f},{512+(p[1]-cy0)*sc:.1f}' for p in pts)
                o.append(f'<path d="M{q.replace(" ","L")}Z" fill="{c}" stroke="{c}" stroke-width="1.5" stroke-linejoin="round"/>')
    return ''.join(o)
P=dict(
 r0=(14,436),r1=(92,482),k0=(96,360),k1=(158,430),
 low=(300,424),t1=(446,356),n1=(392,318),t2=(476,232),n2=(396,216),t3=(420,120),n3=(322,142),t4=(300,60),n4=(232,140),t5=(170,130),i1=(140,268),m1=(236,330),m2=(300,240),
 top=(0,410),br=(110,478),br2=(0,500),eye=(104,560),ch=(84,664),nb=(0,640),mu=(134,770),mz=(122,866),cn=(66,934),bot=(0,944),nt=(0,776),nl=(0,872),
 e1=(112,470),e2=(262,520),e3=(190,560),e4=(108,540))
ANT=[('r0','k0','k1'),('r0','k1','r1'),('k0','i1','m1'),('k0','m1','k1'),('k1','m1','low'),('low','m1','n1'),('low','n1','t1'),('m1','m2','n1'),('n1','m2','n2'),('n1','n2','t2'),('n2','m2','n3'),('n2','n3','t3'),('n3','m2','n4'),('n3','n4','t4'),('n4','m2','i1'),('n4','i1','t5'),('i1','m2','m1')]
EAR=[('e1','e2','e4'),('e4','e2','e3')]
HEAD=[('top','br','br2'),('br','eye','br2'),('eye','nb','br2'),('eye','ch','nb'),('ch','nt','nb'),('ch','mu','nt'),('mu','nl','nt'),('mu','mz','nl'),('mz','cn','nl'),('cn','bot','nl')]
SH=dict(zip(ANT+EAR+HEAD,[-.10,.04,.12,0,-.10,.03,-.06,.10,-.03,.10,.06,-.05,.12,.02,.02,.14,-.05, .10,-.12, .12,0,.10,-.06,.06,-.10,.05,-.12,-.02,-.10]))
def shade(c,sh): return mix(c,(255,255,255),sh) if sh>0 else mix(c,(0,0,0),-sh)
def field(lo,hi):
    def f(cx,cy,t,s,g):
        h=1-(cy-90)/850
        return shade(vir(lo+(hi-lo)*h),SH[t]*1.3+(.05 if s<0 else -.05))
    return f
# small sizes: one tone per part, notches wide
Q=dict(P); Q.update(t1=(470,372),n1=(380,312),t2=(490,212),n2=(376,212),t3=(400,70),n3=(270,176),t4=(214,60),i1=(120,250),mu=(150,770),mz=(136,880),ch=(100,650),eye=(120,560),br=(120,470),e2=(300,500),e3=(210,580))
SA=[('r0','k0','k1'),('r0','k1','r1'),('k0','i1','low'),('k0','low','k1'),('low','n1','t1'),('low','i1','n1'),('n1','i1','n2'),('n1','n2','t2'),('n2','n3','t3'),('n2','i1','n3'),('n3','i1','t4')]
def flat(cx,cy,t,s,g):
    h=1-(cy-90)/850
    return shade(vir(.42+.55*h),.04 if s<0 else -.06)
gr=lambda i,a,b:f'<linearGradient id="{i}" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="{a}"/><stop offset="1" stop-color="{b}"/></linearGradient>'
def tile(inner,a,b): return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1024 1024"><title>MOOSE-RS</title><defs>{gr("g",a,b)}</defs><rect x="100" y="100" width="824" height="824" rx="185" fill="url(#g)"/>{inner}</svg>'
def mark(inner,v): return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{v}"><title>MOOSE-RS</title>{inner}</svg>'
C = 502
NIGHT = ('#26304a', '#0c111c')
icon = tile(build(P, ANT, EAR, HEAD, field(.30, 1.0), .74, C), *NIGHT)
small = tile(build(Q, SA, EAR, HEAD, flat, .76, C), *NIGHT)
mark = mark(build(P, ANT, EAR, HEAD, field(.24, .92), 1, C), '20 40 984 944')

gui = pathlib.Path(__file__).resolve().parent.parent
assets = gui / 'assets'
def png(svg, size, to):
    subprocess.run(['rsvg-convert', '-a', '-w', str(size), '-h', str(size), '-o', str(to)],
                   input=svg.encode(), check=True)
for name, svg in (('logo', icon), ('logo-small', small), ('mark', mark)):
    (assets / (name + '.svg')).write_text(svg + '\n')
# the browser shows the small drawing in its tab
(gui / 'web/icon.svg').write_text(small.replace('viewBox="0 0 1024 1024"', 'viewBox="96 96 832 832"') + '\n')
png(small.replace('viewBox="0 0 1024 1024"', 'viewBox="96 96 832 832"'), 48, assets / 'title.png')
png(mark, 224, assets / 'mark.png')
png(icon, 256, assets / 'moose-rs.png')
if shutil.which('iconutil'):
    with tempfile.TemporaryDirectory() as t:
        d = pathlib.Path(t) / 'moose-rs.iconset'
        d.mkdir()
        for n in (16, 32, 128, 256, 512):
            for k in (1, 2):
                name = f'icon_{n}x{n}' + ('@2x' if k == 2 else '') + '.png'
                png(small if n * k <= 32 else icon, n * k, d / name)
        subprocess.run(['iconutil', '-c', 'icns', str(d), '-o', str(assets / 'moose-rs.icns')], check=True)
