# Shared figure style: Arial, AACR text sizes (6-12 pt at final size), panel sizes in inches.
# Usage: import figstyle; figstyle.apply()
import matplotlib.pyplot as plt

FS_AXIS = 7
FS_TICK = 6
FS_TEXT = 6
FS_TITLE = 7

C_POS = '#C0392B'
C_NEG = '#AEB6BF'
C_DOWN = '#2471A3'
C_SPINE = '#BDC3C7'
FONT_COL = '#2C3E50'

RC = {
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'],
    'mathtext.default': 'regular',
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
    'font.size': FS_TEXT, 'axes.labelsize': FS_AXIS, 'axes.titlesize': FS_TITLE,
    'xtick.labelsize': FS_TICK, 'ytick.labelsize': FS_TICK, 'legend.fontsize': FS_TEXT,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'xtick.major.pad': 2, 'ytick.major.pad': 2,
    'axes.labelpad': 3, 'lines.linewidth': 0.8,
    'savefig.pad_inches': 0.02,
}


def apply():
    plt.rcParams.update(RC)


def save(fig, path, **kw):
    fig.savefig(path, bbox_inches='tight', pad_inches=0.02, facecolor='white', **kw)


def place_labels(ax, xs, ys, labels, colors, fontsize=FS_TEXT, avoid_xy=None, pad_px=1.5, line_color='#AAAAAA', max_cover=3):
    import numpy as np
    from matplotlib.transforms import Bbox
    fig = ax.figure
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    to_disp = ax.transData.transform
    ax_box = ax.get_window_extent(r)
    pts = to_disp(np.column_stack([xs, ys]))
    others = to_disp(np.asarray(avoid_xy)) if avoid_xy is not None and len(avoid_xy) else np.empty((0, 2))
    taken = [t.get_window_extent(r) for t in ax.texts] + [ax.get_legend().get_window_extent(r)] if ax.get_legend() else \
            [t.get_window_extent(r) for t in ax.texts]
    dpi = fig.dpi
    step = fontsize / 72 * dpi
    dirs = [(1, 0.6), (-1, 0.6), (1, -0.6), (-1, -0.6), (0, 1), (0, -1), (1, 0), (-1, 0)]
    for (px, py), lab, col in zip(pts, labels, colors):
        t = ax.text(0, 0, lab, fontsize=fontsize, color=col, ha='left', va='bottom', zorder=8)
        w, h = (lambda b: (b.width, b.height))(t.get_window_extent(r))
        placed = None
        for k in np.arange(0.4, 12, 0.4):
            for dx, dy in dirs:
                cx, cy = px + dx * k * step, py + dy * k * step
                x0 = cx if dx > 0 else cx - w if dx < 0 else cx - w / 2
                y0 = cy if dy > 0 else cy - h if dy < 0 else cy - h / 2
                b = Bbox.from_bounds(x0 - pad_px, y0 - pad_px, w + 2 * pad_px, h + 2 * pad_px)
                if b.x0 < ax_box.x0 or b.x1 > ax_box.x1 or b.y0 < ax_box.y0 or b.y1 > ax_box.y1:
                    continue
                if any(b.overlaps(o) for o in taken):
                    continue
                if len(pts) and np.any((pts[:, 0] > b.x0) & (pts[:, 0] < b.x1) & (pts[:, 1] > b.y0) & (pts[:, 1] < b.y1)):
                    continue
                if len(others) and np.sum((others[:, 0] > b.x0) & (others[:, 0] < b.x1) &
                                          (others[:, 1] > b.y0) & (others[:, 1] < b.y1)) > max_cover:
                    continue
                placed = (x0, y0, b)
                break
            if placed:
                break
        if placed is None:
            placed = (px + 2, py + 2, Bbox.from_bounds(px + 2, py + 2, w, h))
        x0, y0, b = placed
        tx, ty = ax.transData.inverted().transform((x0, y0))
        t.set_position((tx, ty))
        taken.append(b)
        cxb = min(max(px, b.x0 + pad_px), b.x1 - pad_px)
        cyb = min(max(py, b.y0 + pad_px), b.y1 - pad_px)
        if np.hypot(cxb - px, cyb - py) > 0.9 * step:
            ex, ey = ax.transData.inverted().transform((cxb, cyb))
            dx_, dy_ = ax.transData.inverted().transform((px, py))
            ax.plot([dx_, ex], [dy_, ey], color=line_color, lw=0.4, zorder=7)
