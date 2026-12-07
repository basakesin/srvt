"""Grayscale comparison montage: pack MY-fixed at 512 rescaled (top) vs canonical 1024 (bottom); columns
252, 630, 1008, 1386, 1638 h. No in-figure text. 300 dpi PNG + TIFF."""
import numpy as np
from PIL import Image
from scipy.ndimage import binary_dilation
D = '/home/claude/outputs/pack_review/'
SNAPS = (1200, 3000, 4800, 6600, 7800)
BG, SUP, VES, GAP = 18, 92, 255, 170
P = 1000                                  # panel size in pixels
def panel(npz, s, L, up):
    sup = npz['support_%d' % s]; ves = npz['cells_%d' % s] > 0
    fy, fx = npz['fovea']; r = int(round(500 * L / 1024))
    y0, x0 = int(round(fy)) - r, int(round(fx)) - r
    sup = sup[y0:y0 + 2 * r, x0:x0 + 2 * r]; ves = ves[y0:y0 + 2 * r, x0:x0 + 2 * r]
    if up > 1:
        sup = np.kron(sup, np.ones((up, up), bool)); ves = np.kron(ves, np.ones((up, up), bool))
    ves = binary_dilation(ves, np.ones((3, 3), bool))
    img = np.full(sup.shape, BG, np.uint8); img[sup] = SUP; img[ves] = VES
    return np.array(Image.fromarray(img).resize((P, P), Image.NEAREST))
rows = []
for name, L, up in [('L512_rescaled', 512, 2), ('L1024_canonical', 1024, 1)]:
    z = np.load(D + '%s_masks.npz' % name)
    pans = [panel(z, s, L, up) for s in SNAPS]
    row = pans[0]
    for p in pans[1:]:
        row = np.hstack([row, np.full((P, 16), GAP, np.uint8), p])
    rows.append(row)
fig = np.vstack([rows[0], np.full((16, rows[0].shape[1]), GAP, np.uint8), rows[1]])
im = Image.fromarray(fig)
im.save(D + 'fig/MYfixed_512_vs_1024.png', dpi=(300, 300))
im.save(D + 'fig/MYfixed_512_vs_1024.tif', dpi=(300, 300), compression='tiff_lzw')
im.resize((fig.shape[1] // 4, fig.shape[0] // 4), Image.LANCZOS).save(D + 'fig/preview.png')
print(fig.shape)
