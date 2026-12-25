"""Shared GPX3 statistical palette. Paul Tol, qualitative scheme, Fig. 2.
https://sronpersonalpages.nl/~pault/
"""
BLUE, GOLD, ROSE = HIGH_CONTRAST = ('#004488', '#DDAA33', '#BB5566')
INK, GRAY, LIGHT, GRID = '#172533', '#505963', '#CBD1D7', '#E4E7EB'
def tint(color, strength):
    return '#' + ''.join(f'{round(255+(int(color[i:i+2],16)-255)*strength):02X}' for i in (1,3,5))
def rgb(h):
    return tuple(int(h[k:k+2],16)/255 for k in (1,3,5))
def apply_matplotlib():
    import matplotlib as mpl
    mpl.rcParams.update({'axes.prop_cycle':mpl.cycler(color=list(HIGH_CONTRAST)),
        'axes.edgecolor':LIGHT, 'text.color':INK, 'axes.labelcolor':INK,
        'xtick.color':GRAY,'ytick.color':INK,'grid.color':GRID,'figure.facecolor':'white'})
# Extended classes used only for Figure 2F. Values outside the three base
# colours are neutral greys or tints of the same palette.
CLASS_COLORS = dict(assigned='#E3E5E8',cell_like=GOLD,noise=ROSE,
    diffusion=tint(BLUE,.48),unexplained=BLUE,unscorable='#94999F',not_tested='#34383E')
