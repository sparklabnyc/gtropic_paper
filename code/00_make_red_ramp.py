"""Derive a sequential RED ramp matched step-for-step in OKLab lightness to the
documented blue ramp, so the 34 kt and 64 kt maps read at identical intensity.
Hue is anchored on the design system's red (#e34948)."""
import numpy as np, json

def srgb2lin(c): return np.where(c <= .04045, c/12.92, ((c+.055)/1.055)**2.4)
def lin2srgb(c): return np.where(c <= .0031308, c*12.92, 1.055*c**(1/2.4)-.055)
M1 = np.array([[.4122214708,.5363325363,.0514459929],
               [.2119034982,.6806995451,.1073969566],
               [.0883024619,.2817188376,.6299787005]])
M2 = np.array([[.2104542553,.7936177850,-.0040720468],
               [1.9779984951,-2.4285922050,.4505937099],
               [.0259040371,.7827717662,-.8086757660]])
M2i, M1i = np.linalg.inv(M2), np.linalg.inv(M1)

def hex2lab(h):
    rgb = srgb2lin(np.array([int(h[i:i+2],16)/255 for i in (1,3,5)]))
    return M2 @ np.cbrt(M1 @ rgb)

def lab2hex(lab):
    rgb = lin2srgb(M1i @ (M2i @ lab)**3)
    return '#%02x%02x%02x' % tuple(int(round(np.clip(v,0,1)*255)) for v in rgb)

def in_gamut(lab):
    rgb = M1i @ (M2i @ lab)**3
    return np.all(rgb >= -1e-4) and np.all(rgb <= 1+1e-4)

BLUE = ['#cde2fb','#9ec5f4','#6da7ec','#3987e5','#1c5cab','#0d366b']
anchor = hex2lab('#e34948')
hue = np.arctan2(anchor[2], anchor[1])                 # red hue angle, held fixed

red = []
for b in BLUE:
    L = hex2lab(b)[0]                                  # match blue's lightness exactly
    Cb = np.hypot(*hex2lab(b)[1:])                     # blue's chroma at this step
    C = Cb
    while C > 0 and not in_gamut(np.array([L, C*np.cos(hue), C*np.sin(hue)])):
        C -= 0.002                                     # clip into sRGB
    red.append(lab2hex(np.array([L, C*np.cos(hue), C*np.sin(hue)])))

print(f'{"step":>5} {"blue":>9} {"L":>6}   {"red":>9} {"L":>6}')
for b, r in zip(BLUE, red):
    print(f'{"":>5} {b:>9} {hex2lab(b)[0]:6.3f}   {r:>9} {hex2lab(r)[0]:6.3f}')
Ls = [hex2lab(r)[0] for r in red]
print('\nlightness monotonic decreasing:', all(a > b for a, b in zip(Ls, Ls[1:])))
json.dump(red, open('output/red_ramp.json','w'))
print('saved ->', red)
