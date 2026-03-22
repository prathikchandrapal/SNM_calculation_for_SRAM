
# ── 1. Install / import ───────────────────────────────────────────────────
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from scipy.interpolate import interp1d
from scipy.optimize import brentq
import pandas as pd

# Add the path to your Extracted .csv files
df1 = pd.read_csv('/content/Q1BvsQ2H.csv')
df2 = pd.read_csv('/content/Q2vsQ1BH.csv')

# Rename to x, y regardless of original column names
df1.columns = ['x', 'y']
df2.columns = ['x', 'y']

# Clean near-zero floating point artifacts
for df in [df1, df2]:
    df['x'] = df['x'].apply(lambda v: 0.0 if abs(v) < 1e-6 else v)
    df['y'] = df['y'].apply(lambda v: 0.0 if abs(v) < 1e-6 else v)

# Sort and drop duplicate x values
c1 = df1.sort_values('x').drop_duplicates('x').reset_index(drop=True)
c2 = df2.sort_values('x').drop_duplicates('x').reset_index(drop=True)

# ── 3. Build interpolators ────────────────────────────────────────────────
f1 = interp1d(c1['x'], c1['y'], kind='linear',
              fill_value=(c1['y'].iloc[0], c1['y'].iloc[-1]),
              bounds_error=False)
f2 = interp1d(c2['x'], c2['y'], kind='linear',
              fill_value=(c2['y'].iloc[0], c2['y'].iloc[-1]),
              bounds_error=False)

VDD = float(c2['x'].max())   # supply voltage (x-axis max)

# ── 4. Find crossing point (where both curves intersect y=x) ──────────────
xs_full = np.linspace(0, VDD, 5000)
diff = f2(xs_full) - xs_full
sign_changes = np.where(np.diff(np.sign(diff)))[0]
crossing = float(brentq(lambda x: float(f2(x)) - x,
                         xs_full[sign_changes[0]],
                         xs_full[sign_changes[0] + 1]))
print(f"Crossing point (unstable equilibrium): {crossing:.4f} V")

# ── 5. SNM via 45° line sweep ─────────────────────────────────────────────
#
# The butterfly has two lobes between curves c1 and c2:
#   Lobe A (x < crossing): c2 is the upper boundary, c1 is the lower boundary
#   Lobe B (x > crossing): c1 is the upper boundary, c2 is the lower boundary
#
# For each lobe, sweep a 45°-tilted line y = x − d across the lobe.
# At each d, the line intersects both curves. The distance between the two
# intersection points along the line is the diagonal of the inscribed square.
# SNM = max(diagonal) / √2  =  side of the largest inscribed square.

def sweep_lobe(f_upper, f_lower, x_lo, x_hi, d_lo, d_hi, n_d=8000, n_x=2000):
    """
    Sweep 45° lines y = x - d through one lobe.
    f_upper: interpolator for the upper curve of the lobe
    f_lower: interpolator for the lower curve of the lobe
    x_lo/x_hi: x-range of the lobe
    d_lo/d_hi: range of d values to sweep (d = x - y on the line)
    Returns dict with best diagonal, d value, and the two endpoint coordinates.
    """
    xs = np.linspace(x_lo, x_hi, n_x)
    best = {'diag': 0, 'd': None, 'pu': None, 'pl': None}

    for d in np.linspace(d_lo, d_hi, n_d):
        # residuals: curve(x) - (x - d) = 0 at intersection
        gu = f_upper(xs) - (xs - d)
        gl = f_lower(xs) - (xs - d)

        # find zero-crossings for upper curve
        xu_pts = []
        for i in range(len(xs) - 1):
            if gu[i] * gu[i + 1] <= 0:
                frac = gu[i] / (gu[i] - gu[i + 1] + 1e-15)
                xu_pts.append(xs[i] + frac * (xs[i + 1] - xs[i]))

        # find zero-crossings for lower curve
        xl_pts = []
        for i in range(len(xs) - 1):
            if gl[i] * gl[i + 1] <= 0:
                frac = gl[i] / (gl[i] - gl[i + 1] + 1e-15)
                xl_pts.append(xs[i] + frac * (xs[i + 1] - xs[i]))

        # measure diagonal between every pair of intersection points
        for xu in xu_pts:
            for xl in xl_pts:
                diag = abs(xu - xl) * np.sqrt(2)
                if diag > best['diag']:
                    best = {
                        'diag': diag,
                        'd': d,
                        'pu': (xu, float(f_upper(xu))),
                        'pl': (xl, float(f_lower(xl)))
                    }
    return best

# Lobe A: c2 upper, c1 lower; d is negative (line is above diagonal)
resA = sweep_lobe(f2, f1, 0, crossing + 0.01, -VDD, 0.0)
snm_A = resA['diag'] / np.sqrt(2)

# Lobe B: c1 upper, c2 lower; d is positive (line is below diagonal)
resB = sweep_lobe(f1, f2, crossing - 0.01, VDD, 0.0, VDD)
snm_B = resB['diag'] / np.sqrt(2)

snm = min(snm_A, snm_B)
lim_lobe = 'A' if snm == snm_A else 'B'

print(f"Lobe A SNM : {snm_A * 1000:.1f} mV  (diagonal = {resA['diag'] * 1000:.1f} mV)")
print(f"Lobe B SNM : {snm_B * 1000:.1f} mV  (diagonal = {resB['diag'] * 1000:.1f} mV)")
print(f"SNM        = {snm * 1000:.1f} mV  (Lobe {lim_lobe} is limiting)")

# ── 6. Compute square corners from diagonal ───────────────────────────────
#
# The diagonal lies along the 45° line (direction (1,1)/√2).
# Rotating the diagonal 90° gives the other diagonal of the square.
# The four corners are: midpoint ± half_diag1  and  midpoint ± half_diag2.

def square_corners(p1, p2):
    """Return 4 corners of the square whose diagonal is p1→p2."""
    mx, my = (p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2
    dx, dy = (p2[0] - p1[0]) / 2, (p2[1] - p1[1]) / 2
    # perpendicular half-diagonal (rotate 90°)
    px, py = -dy, dx
    return [p1, (mx + px, my + py), p2, (mx - px, my - py)]

corners_A = square_corners(resA['pu'], resA['pl'])
corners_B = square_corners(resB['pu'], resB['pl'])

# ── 7. Plot ───────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(8, 7))
fig.patch.set_facecolor('white')
ax.set_facecolor('white')

# Lobe shading (light gray)
xs_A = np.linspace(0, crossing, 400)
ax.fill_between(xs_A, f1(xs_A), f2(xs_A), color='#e8e8e8', alpha=0.6, zorder=2)
xs_B = np.linspace(crossing, VDD, 400)
ax.fill_between(xs_B, f2(xs_B), f1(xs_B), color='#e8e8e8', alpha=0.6, zorder=2)

# Butterfly curves — blue and red
ax.plot(c1.x, c1.y, color='blue', lw=2.2, zorder=5, label='Q1B vs Q2H')
ax.plot(c2.x, c2.y, color='red',  lw=2.2, zorder=5, label='Q2 vs Q1BH')

# ── Lobe A square — black ─────────────────────────────────────────────────
sq_A = plt.Polygon(corners_A, closed=True,
                   lw=2.0, edgecolor='black', facecolor='none', zorder=7)
ax.add_patch(sq_A)
ax.plot([resA['pu'][0], resA['pl'][0]],
        [resA['pu'][1], resA['pl'][1]],
        color='black', lw=1.4, ls='--', zorder=8)
ax.plot(*resA['pu'], 'o', color='black', ms=5, zorder=9)
ax.plot(*resA['pl'], 'o', color='black', ms=5, zorder=9)

# ── Lobe B square — black ─────────────────────────────────────────────────
sq_B = plt.Polygon(corners_B, closed=True,
                   lw=2.0, edgecolor='black', facecolor='none', zorder=7)
ax.add_patch(sq_B)
ax.plot([resB['pu'][0], resB['pl'][0]],
        [resB['pu'][1], resB['pl'][1]],
        color='black', lw=1.4, ls='--', zorder=8)
ax.plot(*resB['pu'], 'o', color='black', ms=5, zorder=9)
ax.plot(*resB['pl'], 'o', color='black', ms=5, zorder=9)

# ── SNM annotation box — bottom-right corner inside the plot ──────────────
info_text = (
    f'Lobe A:  {snm_A * 1000:.1f} mV\n'
    f'Lobe B:  {snm_B * 1000:.1f} mV\n'
    f'SNM = min(A, B) = {snm * 1000:.1f} mV'
)
ax.text(0.97, 0.97, info_text,
        transform=ax.transAxes, fontsize=10,
        va='top', ha='right', color='black',
        linespacing=1.7,
        bbox=dict(boxstyle='round,pad=0.5', facecolor='white',
                  edgecolor='#aaaaaa', linewidth=1.2, alpha=0.9))

# Axes formatting
ax.set_xlim(-0.04, VDD + 0.06)
ax.set_ylim(-0.06, VDD + 0.04)
ax.set_xlabel('Q1B  (V)', fontsize=12, labelpad=8, color='black')
ax.set_ylabel('Q2  (V)',  fontsize=12, labelpad=8, color='black')
ax.set_title('SRAM Butterfly Curve — SNM Analysis',
             fontsize=13, fontweight='bold', pad=12, color='black')
ax.tick_params(colors='black', labelsize=10)
for sp in ax.spines.values():
    sp.set_edgecolor('#bbbbbb')
ax.legend(loc='upper right', fontsize=10, bbox_to_anchor=(0.97, 0.72),
          facecolor='white', edgecolor='#bbbbbb', framealpha=1.0)
ax.grid(True, color='#eeeeee', lw=0.6, ls=':')
ax.set_aspect('equal', adjustable='box')

plt.tight_layout()
plt.savefig('sram_snm_butterfly.png', dpi=160, bbox_inches='tight',
            facecolor='white')
plt.show()
print("Plot saved as sram_snm_butterfly.png")
