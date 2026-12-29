"""Supplementary Figure S1: the three amygdala subregions on the ADNI template (mni_adni_t1w_tal_nlin_asym.mnc).
Slices where all three subregions appear: coronal y = -6, -5, -4 and sagittal x = -24, +24 (MNI mm).
Usage: python3 -I figure_amygdala_masks.py <mask_dir> <out.tiff>
Masks and template share one 1 mm grid (189 x 233 x 197): {l,r}_bl_mni_0.85_mc.mnc (basal), {l,r}_lat_mni_0.9_mc.mnc
(lateral), {l,r}_nuc_mni_0.9_mc.mnc (centro-medial), mni_adni_t1w_tal_nlin_asym.mnc."""
import sys, os, numpy as np, nibabel as nib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

mdir, out = sys.argv[1], sys.argv[2]
tpl = nib.load(os.path.join(mdir, "mni_adni_t1w_tal_nlin_asym.mnc")); T = tpl.get_fdata(); A = tpl.affine
SUB = {"Basal": ("bl_mni_0.85_mc.mnc", "#922B21"), "Lateral": ("lat_mni_0.9_mc.mnc", "#D68910"),
       "Centro-medial": ("nuc_mni_0.9_mc.mnc", "#F1948A")}
def load(f):
    im = nib.load(os.path.join(mdir, f)); assert np.allclose(im.affine, A) and im.shape == T.shape, f + ": grid differs from template"
    return np.asarray(im.dataobj) > 0.5
sub = {k: load("l_" + f) | load("r_" + f) for k, (f, c) in SUB.items()}
inv = np.linalg.inv(A)
def idx(x, y, z): return np.round(inv @ [x, y, z, 1]).astype(int)[:3]
ax_of = {w: int(np.argmax(np.abs(A[w, :3]))) for w in range(3)}          # world dim -> array axis

def plane(vol, world_dim, mm, keep):
    i = idx(*[mm if d == world_dim else 0 for d in range(3)])[ax_of[world_dim]]
    s = np.take(vol, i, axis=ax_of[world_dim])
    rem = [ax_of[d] for d in range(3) if d != world_dim]
    order = [sorted(rem).index(ax_of[keep[1]]), sorted(rem).index(ax_of[keep[0]])]
    return np.transpose(s, order)

def panel(ax, world_dim, mm, keep, lims, label, sides):
    def crop(v):
        p = plane(v, world_dim, mm, keep)
        lo = [idx(*[lims[k][0] if d == keep[k] else 0 for d in range(3)])[ax_of[keep[k]]] for k in (0, 1)]
        hi = [idx(*[lims[k][1] if d == keep[k] else 0 for d in range(3)])[ax_of[keep[k]]] for k in (0, 1)]
        return p[lo[1]:hi[1] + 1, lo[0]:hi[0] + 1]
    ext = (lims[0][0], lims[0][1], lims[1][0], lims[1][1])
    base = crop(T); ax.imshow(base, cmap="gray", origin="lower", extent=ext, interpolation="bilinear",
                              vmin=np.percentile(base, 1), vmax=np.percentile(base, 99.5))
    for k, (f, c) in SUB.items():
        m = crop(sub[k]).astype(float); m[m == 0] = np.nan
        ax.imshow(m, cmap=matplotlib.colors.ListedColormap([c]), origin="lower", extent=ext, alpha=0.9, interpolation="nearest")
    ax.set_title(label, fontsize=8); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    ax.text(ext[0] + 1.5, ext[3] - 1.5, sides[0], color="white", fontsize=7, va="top")
    ax.text(ext[1] - 1.5, ext[3] - 1.5, sides[1], color="white", fontsize=7, va="top", ha="right")

fig = plt.figure(figsize=(6.5, 3.9))
gs = fig.add_gridspec(2, 6, height_ratios=[1, 1.05], hspace=0.22, wspace=0.08)
for j, y in enumerate((-6, -5, -4)):
    panel(fig.add_subplot(gs[0, 2 * j:2 * j + 2]), 1, y, (0, 2), ((-50, 50), (-45, 10)), f"Coronal, y = {y}", ("L", "R"))
for j, x in enumerate((-24, 24)):
    panel(fig.add_subplot(gs[1, 3 * j:3 * j + 3]), 0, x, (1, 2), ((-45, 25), (-45, 10)),
          f"Sagittal, x = {x} ({'left' if x < 0 else 'right'})", ("P", "A"))
fig.legend(handles=[Patch(facecolor=c, label=k) for k, (f, c) in SUB.items()], loc="upper center", ncol=3, frameon=False, fontsize=7.5)
fig.subplots_adjust(left=0.01, right=0.99, top=0.88, bottom=0.01)
fig.savefig(out, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
print("saved", out)
