"""
Track GPR reflectors over the time steps TS1–TS9, derive their water content and mark
them in the radargram.

Run as a script to create data/gpr_reflectors_TS1_TS9.npz (water content per reflector,
used in ERT_Soil_Moisture_Analysis.ipynb):
    python gpr_tracks.py

Assignment (depth criterion):
  - depth of each pick z = v * TWT / 2
  - neighbouring time steps: |dx| <= MAX_DIST and |dz| <= MAX_DZ, unique 1:1 assignment
    (Hungarian algorithm, cost = (dx/MAX_DIST)^2 + (dz/MAX_DZ)^2)
  - track: at least MIN_TS time steps, exactly one pick per time step
  - track depth = mean v * mean TWT / 2
  - water content of a reflector in each time step from its pick velocity with the
    Topp equation (mean water content between surface and reflector)

Data (data/gpr):
  TS_<n>/Velocity_picks.txt          picks of all time steps
  TS_4/, TS_5/ radargrams.mat, t.mat, x.mat  processed radargram (MATLAB v7.3)
  TS_4/, TS_5/ radargrams.txt, line1.hd      profile name and header (survey date)
"""
from datetime import datetime
from pathlib import Path

import h5py
import networkx as nx
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

DATA_DIR = Path(__file__).parent / "data" / "gpr"
REFLECTOR_FILE = Path(__file__).parent / "data" / "gpr_reflectors_TS1_TS9.npz"

TS_USED = [1, 2, 3, 4, 5, 6, 7, 8, 9]
MAX_DIST = 1.0    # max. distance of the apex positions [m]
MAX_DZ = 0.15     # max. depth difference between neighbouring time steps [m]
MIN_TS = 6        # a reflector must occur in at least this many time steps
MIN_DEPTH = 0.15  # radargram shows only reflectors deeper than MIN_DEPTH [m]
CLIP_PERCENTILE = 98

C0 = 0.2998  # speed of light [m/ns]

# Time steps (columns) in REFLECTOR_FILE; the assignment still uses all of TS_USED
TS_EXPORT = [2, 3, 4, 5, 6, 7, 8, 9]
TS_TIMES = {  # local time; TS2 from the time stamp of its .hd header
    2: "2025-07-18_12-31-00",
    3: "2025-10-16_11-28-00",
    4: "2025-11-05_09-28-00",
    5: "2025-11-14_09-28-00",
    6: "2025-12-12_09-01-00",
    7: "2025-12-18_09-01-00",
    8: "2026-01-16_09-01-00",
    9: "2026-03-26_14-00-00",
}


# =================================================
# READING
# =================================================
def ts_dir(ts):
    return DATA_DIR / f"TS_{ts}"


def read_picks(ts):
    df = pd.read_csv(ts_dir(ts) / "Velocity_picks.txt", sep=r"\t", engine="python")
    df.columns = [c.strip() for c in df.columns]
    df["v[m/ns]"] = df["v [cm/ns]"] / 100
    df["pick_id"] = np.arange(len(df))
    return df


def _read_mat_var(path, key, idx=0):
    """Reads a variable from a MATLAB v7.3 file (cell arrays included)."""
    with h5py.File(path, "r") as h:
        d = h[key]
        if d.dtype == object:  # cell array -> resolve reference
            d = h[d[()].ravel()[idx]]
        return np.array(d[()]).T  # HDF5 stores MATLAB arrays transposed


def read_radargram(ts, profile=1):
    d = ts_dir(ts)
    data = _read_mat_var(d / "radargrams.mat", "radargrams", profile - 1)  # (samples, traces)
    t = _read_mat_var(d / "t.mat", "t").ravel()
    x = _read_mat_var(d / "x.mat", "x", profile - 1).ravel()
    return data, t, x


def read_date(ts, profile=1, fmt="%d/%m/%Y"):
    """Survey date from the .hd header of the profile (3rd line, MM/DD/YYYY)."""
    names = pd.read_csv(ts_dir(ts) / "radargrams.txt", sep="\t")
    stem = Path(names.loc[names["Nr."] == profile, "Name"].iloc[0]).stem
    hd_file = next(ts_dir(ts).glob(f"{stem}.[hH][dD]"), None)
    if hd_file is None:
        return ""
    lines = hd_file.read_text(errors="ignore").splitlines()
    date = lines[2].strip() if len(lines) > 2 else ""
    try:
        return datetime.strptime(date, "%m/%d/%Y").strftime(fmt)
    except ValueError:
        return date


# =================================================
# ASSIGNMENT WITH DEPTH CRITERION
# =================================================
def pick_depth(df):
    return df["v[m/ns]"].values * df["TWT [ns]"].values / 2


def track_depth(track, picks):
    v = np.mean([picks[ts].loc[pid, "v[m/ns]"] for ts, pid in track.items()])
    twt = np.mean([picks[ts].loc[pid, "TWT [ns]"] for ts, pid in track.items()])
    return v * twt / 2


def match_by_distance_and_depth(df1, df2, max_dist=MAX_DIST, max_dz=MAX_DZ):
    """Unique 1:1 assignment of the picks of two time steps."""
    dx = np.abs(df1["y [m]"].values[:, None] - df2["y [m]"].values[None, :])
    dz = np.abs(pick_depth(df1)[:, None] - pick_depth(df2)[None, :])
    ok = (dx <= max_dist) & (dz <= max_dz)
    cost = np.where(ok, (dx / max_dist) ** 2 + (dz / max_dz) ** 2, 1e6)
    rows, cols = linear_sum_assignment(cost)
    return [(df1["pick_id"].values[i], df2["pick_id"].values[j])
            for i, j in zip(rows, cols) if ok[i, j]]


def find_tracks_depth(picks, ts_used=TS_USED, min_ts=MIN_TS):
    G = nx.Graph()
    for ts1, ts2 in zip(ts_used[:-1], ts_used[1:]):
        for p1, p2 in match_by_distance_and_depth(picks[ts1], picks[ts2]):
            G.add_edge((ts1, p1), (ts2, p2))

    tracks = []
    for comp in nx.connected_components(G):
        ts_ids = [ts for ts, _ in comp]
        if len(set(ts_ids)) >= min_ts and len(ts_ids) == len(set(ts_ids)):
            tracks.append(dict(comp))  # {ts: pick_id}
    tracks.sort(key=lambda tr: track_depth(tr, picks))  # sorted by depth
    return tracks


def load_tracks():
    """Reads all picks and returns (picks, tracks)."""
    picks = {ts: read_picks(ts) for ts in TS_USED}
    return picks, find_tracks_depth(picks)


# =================================================
# WATER CONTENT AND EXPORT
# =================================================
def topp_moisture(v):
    """Volumetric water content (m³/m³) from the velocity v (m/ns), Topp et al. (1980)."""
    eps_r = (C0 / v) ** 2
    theta = -5.3e-2 + 2.92e-2 * eps_r - 5.5e-4 * eps_r**2 + 4.3e-6 * eps_r**3
    return np.maximum(theta, 0)


def track_position(track, picks):
    return np.mean([picks[ts].loc[pid, "y [m]"] for ts, pid in track.items()])


def theta_matrix(tracks, picks, ts_cols=TS_EXPORT):
    """Water content (%) per track (row) and time step (column), NaN if not picked."""
    return np.array([[topp_moisture(picks[ts].loc[tr[ts], "v[m/ns]"]) * 100 if ts in tr else np.nan
                      for ts in ts_cols] for tr in tracks])


def export_reflectors(fname=REFLECTOR_FILE):
    """Tracks the reflectors and writes their water content to `fname` (npz):
    x_time (local time of TS_EXPORT), depths_radar (m), theta_radar_percent
    (reflectors × time steps, %), positions_radar (mean profile position, m)."""
    picks, tracks = load_tracks()
    np.savez(
        fname,
        x_time=np.array([datetime.strptime(TS_TIMES[ts], "%Y-%m-%d_%H-%M-%S") for ts in TS_EXPORT]),
        depths_radar=np.array([track_depth(tr, picks) for tr in tracks]),
        theta_radar_percent=theta_matrix(tracks, picks, TS_EXPORT),
        positions_radar=np.array([track_position(tr, picks) for tr in tracks]),
    )
    print(f"{len(tracks)} reflectors (|dx| <= {MAX_DIST} m, |dz| <= {MAX_DZ} m, "
          f"at least {MIN_TS} of {len(TS_USED)} time steps) -> {fname}")
    for tr in tracks:
        print(f"  z = {track_depth(tr, picks) * 100:5.1f} cm, x = {track_position(tr, picks):5.2f} m, "
              f"time steps {','.join(str(ts) for ts in sorted(tr))}")
    return picks, tracks


# =================================================
# PLOT
# =================================================
def plot_radargram_tracks(ax, ts, picks, tracks, profile=1, min_depth=MIN_DEPTH,
                          prefix="N", draw_hyperbola=True, fontsize=10, legend=True,
                          marker_size=500, label_offset=16, compact_labels=False,
                          legend_kw=None, label_offsets=None):
    """Radargram of time step `ts` in `ax`; red marks only for tracks deeper than min_depth.
    Numbering N1, N2, ... only over the tracks shown, sorted by depth.
    compact_labels: legend with z and v only (for narrow figures).
    legend_kw: arguments for ax.legend (default: lower right).
    label_offsets: different position of single labels in points, e.g. {"N5": (8, 8)}
                   (default: right below the circle).
    """
    label_offsets = label_offsets or {}
    data, t, x = read_radargram(ts, profile)
    vmax = np.percentile(np.abs(data), CLIP_PERCENTILE)
    ax.imshow(data, cmap="gray", aspect="auto", vmin=-vmax, vmax=vmax,
              extent=[x[0], x[-1], t[-1], t[0]], interpolation="bilinear")

    deep = [tr for tr in tracks if track_depth(tr, picks) > min_depth]
    for k, tr in enumerate(deep, start=1):
        z = track_depth(tr, picks)
        if ts not in tr:
            print(f"Note: {prefix}{k} (z = {z * 100:.0f} cm) was not picked in TS{ts}.")
            continue
        p = picks[ts].loc[tr[ts]]
        if p["Profilenumber"] != profile:
            print(f"Note: {prefix}{k} lies on profile {int(p['Profilenumber'])} in TS{ts}, "
                  f"not on profile {profile}.")
            continue
        x0, t0, v = p["y [m]"], p["TWT [ns]"], p["v[m/ns]"]

        if draw_hyperbola:
            xh = np.linspace(x0 - 1.0, x0 + 1.0, 200)
            ax.plot(xh, np.sqrt(t0**2 + (2 * (xh - x0) / v) ** 2),
                    color="red", lw=1.2, ls="--", zorder=4)
        if compact_labels:
            label = f"{prefix}{k}: z = {z * 100:.0f} cm, v = {v:.3f} m/ns"
        else:
            label = (f"{prefix}{k} (z = {z * 100:.0f} cm): x = {x0:.2f} m, "
                     f"t = {t0:.2f} ns, v = {v:.3f} m/ns")
        ax.scatter(x0, t0, s=marker_size, facecolors="none", edgecolors="red",
                   lw=2 if marker_size >= 300 else 1.3, zorder=5, label=label)
        dx, dy = label_offsets.get(f"{prefix}{k}", (label_offset, -label_offset))
        ax.annotate(f"{prefix}{k}", (x0, t0), xytext=(dx, dy), textcoords="offset points",
                    ha="left" if dx >= 0 else "right", va="bottom" if dy > 0 else "top",
                    color="black", fontsize=fontsize, fontweight="bold", zorder=6,
                    bbox=dict(boxstyle="square,pad=0.2", fc="white", ec="black", lw=0.6))

    ax.set_title(f"TS{ts} ({read_date(ts, profile)})", fontsize=fontsize)
    ax.set_xlabel("Profile position (m)", fontsize=fontsize)
    ax.set_ylabel("Two-way travel time (ns)", fontsize=fontsize)
    ax.tick_params(labelsize=fontsize)
    if legend:
        kw = dict(loc="lower right", fontsize=fontsize, framealpha=0.9)
        kw.update(legend_kw or {})
        leg = ax.legend(**kw)
        for h in leg.legend_handles:
            h.set_sizes([min(60, marker_size)])
    return ax


if __name__ == "__main__":
    export_reflectors()
