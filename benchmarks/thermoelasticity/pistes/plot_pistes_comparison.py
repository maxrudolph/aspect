"""Compare pistes_enceladus.prm with the PISTES reference solution
(pistes_no_failure.m).

Usage:
    python3 plot_pistes_comparison.py --log log.txt \
        --statistics output-pistes_enceladus/statistics \
        --profiles aspect_profiles.txt [--prefix pistes_comparison]

- log.txt: the screen output of ASPECT, from which the ocean overpressure
  and the mean radius of the base ("Ocean pressure: overpressure ...") are
  read. The last such line of each time step is used.
- statistics: for the times and the topography of the surface.
- aspect_profiles.txt: radial profiles along the center line of the chunk
  (the x axis), for the two outputs that bracket each comparison time, with
  the columns time (yr), radius (m), T, p, the xx, yy and zz components of
  the `stress' visualization output (positive in compression), density,
  x velocity, ve_stress_xx and ve_stress_yy. The profiles are interpolated
  linearly in time to the comparison times.

PISTES solves for the stresses relative to the lithostatic state (it has
no gravity in the stress equations), with sigma_r = -p_ex at the base and
zero at the surface. ASPECT computes the total stress, including the
lithostatic pressure. The tangential stress is therefore compared as
sigma_t + p_lith, where p_lith is the lithostatic pressure (the integral of
rho g from the surface), and as sigma_t - sigma_r, which does not depend on
the lithostatic part. Stresses are positive in extension.

Writes <prefix>_profiles.png, <prefix>_near_surface.png and
<prefix>_timeseries.png.
"""

import argparse
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

Ro = 252e3
Rb0 = 250e3
t0 = 61322.52856740667              # ASPECT start time (yr)
yr_aspect = 31556952.               # ASPECT's year in seconds
yr_pistes = 3.1558e7                # PISTES's year in seconds
times_kyr = [10, 20, 50, 100, 200, 500, 1000]

parser = argparse.ArgumentParser()
parser.add_argument('--log', required=True)
parser.add_argument('--statistics', required=True)
parser.add_argument('--profiles', required=True)
parser.add_argument('--pistes-timeseries', default='pistes_reference_timeseries.txt')
parser.add_argument('--pistes-profiles', default='pistes_reference_profiles.txt')
parser.add_argument('--prefix', default='pistes_comparison')
parser.add_argument('--gravity', type=float, default=0.113,
                    help='gravity of the ASPECT run (m/s^2), for its lithostatic pressure')
args = parser.parse_args()
g = args.gravity


def read_statistics(filename):
    names = {}
    with open(filename) as f:
        for line in f:
            m = re.match(r'# (\d+): (.*)', line)
            if m:
                names[m.group(2).strip()] = int(m.group(1)) - 1
    # the last column holds the names of the visualization files
    columns = sorted(names.values())
    rows = []
    with open(filename) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.split()
            rows.append([float(fields[i]) if i < len(fields) and re.match(r'^[-+0-9.eE]+$', fields[i]) else np.nan
                         for i in columns])
    return np.array(rows), names


def read_log(filename):
    """Return the time step numbers and the last overpressure and mean
    boundary height reported for each time step ("Ocean pressure at the end
    of time step N: overpressure ..."; older logs without the step number
    are assigned to the preceding "*** Timestep N" line)."""
    values = {}
    step = None
    with open(filename, errors='replace') as f:
        for line in f:
            m = re.search(r'\*\*\* Timestep (\d+):', line)
            if m:
                step = int(m.group(1))
                continue
            m = re.search(r'Ocean pressure(?: at the end of time step (\d+))?: overpressure (\S+) Pa, '
                          r'.*mean boundary height (\S+) m', line)
            if m:
                s = int(m.group(1)) if m.group(1) is not None else step
                if s is not None:
                    values[s] = (float(m.group(2)), float(m.group(3)))
    steps = np.array(sorted(values))
    return (steps, np.array([values[s][0] for s in steps]),
            np.array([values[s][1] for s in steps]))


def aspect_profiles(filename):
    """Return a function that gives depth (m), T, sigma_t + p_lith,
    sigma_t - sigma_r, sigma_t and sigma_r (Pa, extension positive) at an
    elapsed time (s), interpolated linearly in time between the outputs."""
    d = np.loadtxt(filename)
    out = {}
    for t in np.unique(d[:, 0]):
        rows = d[d[:, 0] == t]
        rows = rows[np.argsort(rows[:, 1])[::-1]]      # from the surface down
        r = rows[:, 1]
        depth = r[0] - r
        sigma_r = -rows[:, 4]
        sigma_t = -0.5 * (rows[:, 5] + rows[:, 6])
        # lithostatic pressure: integral of rho g from the surface
        rho = rows[:, 7]
        p_lith = np.concatenate([[0.], np.cumsum(0.5 * (rho[1:] + rho[:-1]) * g * np.diff(depth))])
        out[(t - t0) * yr_aspect] = (depth, rows[:, 2], sigma_t + p_lith, sigma_t - sigma_r, sigma_t, sigma_r)
    keys = np.array(sorted(out))

    def at(time):
        if time > keys[-1] * (1 + 1e-4):
            return None
        time = min(time, keys[-1])
        i = np.searchsorted(keys, time)
        if i == 0 or keys[min(i, len(keys)-1)] == time:
            return out[keys[min(i, len(keys)-1)]]
        ta, tb = keys[i-1], keys[i]
        w = (time - ta) / (tb - ta)
        da, db = out[ta], out[tb]
        depth = np.linspace(0, min(da[0][-1], db[0][-1]), 2000)
        # the thickness changes between the outputs: interpolate at the same depth
        res = [depth]
        for k in range(1, 6):
            res.append((1-w) * np.interp(depth, da[0], da[k]) + w * np.interp(depth, db[0], db[k]))
        return tuple(res)
    return at


def pistes_profiles(filename):
    d = np.loadtxt(filename)
    out = {}
    for t in np.unique(d[:, 0]):
        rows = d[d[:, 0] == t]
        rows = rows[np.argsort(rows[:, 1])[::-1]]
        out[t * yr_pistes] = (rows[:, 2], rows[:, 3], rows[:, 5], rows[:, 5] - rows[:, 4], rows[:, 4])
    return out


aspect_at = aspect_profiles(args.profiles)
times_kyr = [tk for tk in times_kyr if aspect_at(tk * 1e3 * yr_pistes) is not None]
pistes = pistes_profiles(args.pistes_profiles)
ts = np.loadtxt(args.pistes_timeseries)
stats, names = read_statistics(args.statistics)
steps, pex, height = read_log(args.log)

colors = plt.cm.viridis(np.linspace(0, 0.9, len(times_kyr)))

# ---------------------------------------------------------------- profiles
fig, axes = plt.subplots(1, 4, figsize=(17, 6.5), sharey=True)
for c, tk in zip(colors, times_kyr):
    t = tk * 1e3 * yr_pistes
    tp = min(pistes, key=lambda x: abs(x - t))
    dp, Tp, stp, sdp, srp = pistes[tp]
    da, Ta, sta, sda, _, sra = aspect_at(t)
    label = f'{tk:g} kyr'
    axes[0].plot(Ta, da/1e3, color=c, label=label)
    axes[0].plot(Tp, dp/1e3, 'k:', lw=1)
    axes[1].plot(sta/1e6, da/1e3, color=c)
    axes[1].plot(stp/1e6, dp/1e3, 'k:', lw=1)
    axes[2].plot(sda/1e6, da/1e3, color=c)
    axes[2].plot(sdp/1e6, dp/1e3, 'k:', lw=1)
    axes[3].plot(sra/1e6 + (sta - sda - sra)/1e6, da/1e3, color=c)   # sigma_r + p_lith
    axes[3].plot(srp/1e6, dp/1e3, 'k:', lw=1)
axes[0].plot([], [], 'k:', lw=1, label='PISTES')
axes[0].set_xlabel('temperature (K)')
axes[0].set_ylabel('depth below the surface (km)')
axes[1].set_xlabel(r'$\sigma_t + p_\mathrm{lith}$ (MPa)')
axes[2].set_xlabel(r'$\sigma_t - \sigma_r$ (MPa)')
axes[3].set_xlabel(r'$\sigma_r + p_\mathrm{lith}$ (MPa); ASPECT wiggles: pressure noise')
for ax in axes:
    ax.grid(alpha=0.3)
axes[0].invert_yaxis()
axes[0].legend(fontsize=8, loc='lower left')
fig.suptitle('Thickening Enceladus ice shell on a closed ocean, no failure: ASPECT (colors) and PISTES (dotted)')
fig.tight_layout()
fig.savefig(args.prefix + '_profiles.png', dpi=150)

# ---------------------------------------------------- near-surface profiles
fig, axes = plt.subplots(1, 2, figsize=(10, 6), sharey=True)
for c, tk in zip(colors, times_kyr):
    t = tk * 1e3 * yr_pistes
    tp = min(pistes, key=lambda x: abs(x - t))
    dp, Tp, stp, sdp, srp = pistes[tp]
    da, Ta, sta, sda, _, sra = aspect_at(t)
    axes[0].plot(sta/1e6, da, color=c, label=f'{tk:g} kyr')
    axes[0].plot(stp/1e6, dp, 'k:', lw=1)
    axes[1].plot(sda/1e6, da, color=c)
    axes[1].plot(sdp/1e6, dp, 'k:', lw=1)
axes[0].plot([], [], 'k:', lw=1, label='PISTES')
axes[0].set_ylim(1000, 0)
axes[0].set_ylabel('depth below the surface (m)')
axes[0].set_xlabel(r'$\sigma_t + p_\mathrm{lith}$ (MPa)')
axes[1].set_xlabel(r'$\sigma_t - \sigma_r$ (MPa)')
for ax in axes:
    ax.grid(alpha=0.3)
axes[0].legend(fontsize=8)
fig.suptitle('Lid stresses: the top 1 km')
fig.tight_layout()
fig.savefig(args.prefix + '_near_surface.png', dpi=150)

# ------------------------------------------------------------- time series
time_col = names['Time (years)']
step_col = names['Time step number']
topo_col = names['Maximum topography (m)']
elapsed_aspect = (stats[:, time_col] - t0) * yr_aspect / yr_pistes / 1e3   # kyr (PISTES years)
step_index = {int(s): i for i, s in enumerate(stats[:, step_col])}
mask = np.array([s in step_index for s in steps])
idx = np.array([step_index[s] for s in steps[mask]])
t_log = elapsed_aspect[idx]
top = Ro + stats[idx, topo_col]
base = height[mask]

tp = ts[:, 0] / 1e3
base_p = ts[:, 2] + ts[:, 3]
top_p = Ro + ts[:, 4]

fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
ax = axes[0, 0]
ax.plot(t_log, pex[mask]/1e6, label='ASPECT')
ax.plot(tp, ts[:, 5]/1e6, 'k:', label='PISTES')
ax.set_ylabel('ocean overpressure (MPa)')
ax.legend()
ax = axes[0, 1]
ax.plot(t_log, (top - base)/1e3, label='ASPECT')
ax.plot(tp, (top_p - base_p)/1e3, 'k:', label='PISTES')
ax.set_ylabel('thickness (km)')
ax = axes[1, 0]
ax.plot(t_log, top - Ro, label='ASPECT')
ax.plot(tp, top_p - Ro, 'k:', label='PISTES')
ax.set_ylabel('uplift of the surface (m)')
ax.set_xlabel('time (kyr)')
ax.legend()
ax = axes[1, 1]
surface = []
# surface tangential stress from the profiles at the comparison times
for tk in times_kyr:
    da, Ta, sta, sda, _, sra = aspect_at(tk * 1e3 * yr_pistes)
    surface.append(sta[0])
ax.plot(times_kyr, np.array(surface)/1e6, 'o', label='ASPECT (surface)')
ax.plot(tp, ts[:, 6]/1e6, 'k:', label='PISTES (surface)')
ax.set_ylabel(r'surface $\sigma_t$ (MPa)')
ax.set_xlabel('time (kyr)')
ax.legend()
for ax in axes.flat:
    ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(args.prefix + '_timeseries.png', dpi=150)

# ------------------------------------------------------------- summary table
print('time (kyr)  p_ex ASPECT  p_ex PISTES (MPa)  thickness ASPECT  PISTES (km)  max sigma_t+p_lith ASPECT  PISTES (MPa)')
for tk in times_kyr:
    i = np.argmin(abs(t_log - tk))
    j = np.argmin(abs(tp - tk))
    t = tk * 1e3 * yr_pistes
    da, Ta, sta, sda, _, sra = aspect_at(t)
    dp, Tp, stp, sdp, srp = pistes[min(pistes, key=lambda x: abs(x - t))]
    print(f'{tk:8g}  {np.interp(tk, t_log, pex[mask])/1e6:10.4f}  {np.interp(tk, tp, ts[:, 5])/1e6:10.4f}'
          f'  {np.interp(tk, t_log, (top-base))/1e3:10.4f}  {np.interp(tk, tp, top_p-base_p)/1e3:10.4f}'
          f'  {sta.max()/1e6:10.3f}  {stp.max()/1e6:10.3f}')
