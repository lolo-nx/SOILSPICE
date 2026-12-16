"""Regime response map and regime atlas, drawn as two separate 183 mm wide figures."""
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from . import plots
from .analysis import REGIME_DI_PCT, REGIME_DV_PCT
from .fig_simulation import CONFIGS, REGIME_EDGE, REGIME_FILL, SHAPE_MARKER, sel
from .style import MODULE_COLOR, ORDER, PRETTY, STYLE, TECH

WIDTH_MM = 183.0
MAP_WIDTH_MM = 89.0
MAP_HEIGHT_MM, ATLAS_HEIGHT_MM = 94.5, 112.0
CONTOURS = (5, 15, 35, 45, 60, 80)


def _height(fig):
    return fig.get_figheight() * 25.4


def _width(fig):
    return fig.get_figwidth() * 25.4


def _rect(fig, x, y, width, height):
    """Figure rectangle specified in mm, measured from the top-left corner."""
    h = _height(fig)
    w = _width(fig)
    return [x / w, 1 - (y + height) / h, width / w, height / h]


def _text(fig, x, y, text, **kwargs):
    return fig.text(x / _width(fig), 1 - y / _height(fig), text, **kwargs)


def _marker(fig, x, y, shape, orientation):
    fig.add_artist(Line2D([x / _width(fig)], [1 - y / _height(fig)], transform=fig.transFigure,
                          ls="none", marker=SHAPE_MARKER[shape], ms=4.3, mew=.65,
                          mec="0.25", mfc="none" if orientation == "portrait" else "0.25"))


def _check_text_inside(fig):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    text_items = list(fig.texts)
    for ax in fig.axes:
        text_items += [*ax.texts, *ax.get_xticklabels(), *ax.get_yticklabels(), ax.xaxis.label, ax.yaxis.label]
    for legend in fig.legends:
        text_items += legend.get_texts()
    for text in text_items:
        if not text.get_visible() or not text.get_text():
            continue
        box = text.get_window_extent(renderer)
        if box.x0 < 0 or box.y0 < 0 or box.x1 > fig.bbox.width or box.y1 > fig.bbox.height:
            raise ValueError(f"Text outside regime figure: {text.get_text()}")


def _regime_key(ax, states):
    """Saved decision regions and points expressed as clean-minus-soiled losses."""
    dv, di = -REGIME_DV_PCT, REGIME_DI_PCT
    x0, x1, y0, y1 = -22, 75, -13, 103
    ax.add_patch(Rectangle((x0, y0), dv - x0, y1 - y0, fc=REGIME_FILL[0], lw=0))
    ax.add_patch(Rectangle((dv, y0), x1 - dv, y1 - y0, fc=REGIME_FILL[2], lw=0))
    ax.add_patch(Rectangle((dv, -di), x1 - dv, 2 * di,
                           fc=REGIME_FILL[1], ec=REGIME_EDGE[1], lw=.5))
    ax.axhline(0, color="0.4", lw=.35)
    points = 0
    for name in ORDER:
        for shape, orientation in CONFIGS:
            sub = sel(states, name, shape, orientation)
            x, y = -sub["Vmp_loss_%"].to_numpy(), -sub["Imp_loss_%"].to_numpy()
            if not (np.isfinite(x).all() and np.isfinite(y).all() and
                    (x >= x0).all() and (x <= x1).all() and (y >= y0).all() and (y <= y1).all()):
                raise ValueError("Every saved response point must be finite and within the full map")
            filled = orientation == "landscape"
            line, = ax.plot(x, y, ls="none", marker=SHAPE_MARKER[shape], ms=2.3,
                            mec=MODULE_COLOR[name], mew=0 if filled else .45,
                            mfc=MODULE_COLOR[name] if filled else "none", alpha=.9, zorder=3)
            np.testing.assert_array_equal(line.get_xdata(), x)
            np.testing.assert_array_equal(line.get_ydata(), y)
            points += len(sub)
    ax.set(xlim=(x0, x1), ylim=(y0, y1),
           xlabel=r"Voltage loss $\Delta V_{\mathrm{mp}}/V_{\mathrm{mp,clean}}$ [%]",
           ylabel=r"Current loss $\Delta I_{\mathrm{mp}}/I_{\mathrm{mp,clean}}$ [%]")
    ax.set_xticks([-20, 0, 20, 40, 60])
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.tick_params(pad=2, labelsize=6.3, length=2.5)
    ax.xaxis.labelpad = 2
    ax.yaxis.labelpad = 2
    if points != len(states):
        raise ValueError("The response map must retain every saved point")
    return points


def _definitions(fig, centre_x):
    """Compact key above the map: regime colours on one row, then module colours (left column)
    beside the four band configurations (right column)."""
    regimes = [Rectangle((0, 0), 1, 1, fc=REGIME_FILL[k], ec="none") for k in (0, 1, 2)]
    modules = [Line2D([], [], color=MODULE_COLOR[name], lw=2.2, solid_capstyle="butt") for name in ORDER]
    configs = [Line2D([], [], ls="none", marker=SHAPE_MARKER[shape], ms=4, mew=.65, mec="0.25",
                      mfc="none" if orientation == "portrait" else "0.25")
               for shape, orientation in CONFIGS]
    rows = ((regimes, ["I, current-limited", "II, voltage-dominated", "III, mixed"], 3, LEGEND_Y[0]),
            (modules + configs,
             [f"{PRETTY[name]} ({TECH[name]})" for name in ORDER]
             + [f"{s.capitalize()}, {o}" for s, o in CONFIGS], 2, LEGEND_Y[1]))
    for handles, labels, ncol, y in rows:
        fig.legend(handles=handles, labels=labels, ncol=ncol, loc="upper center",
                   bbox_to_anchor=(centre_x / _width(fig), 1 - y / _height(fig)),
                   bbox_transform=fig.transFigure, fontsize=6.5, frameon=False,
                   borderpad=0, borderaxespad=0, handlelength=1.3, handleheight=1.0,
                   handletextpad=.5, columnspacing=2.0, labelspacing=.35)


def _contour_key(fig, centre_x, y):
    """One centred row beneath the atlas: the three regime colours, then the power-loss contour line."""
    handles = [Rectangle((0, 0), 1, 1, fc=REGIME_FILL[k], ec="none") for k in (0, 1, 2)]
    handles.append(Line2D([], [], color="0.15", lw=1.1))
    labels = ["I, current-limited", "II, voltage-dominated", "III, mixed",
              r"Contours: Power loss $\Delta P_{\mathrm{mp}}/P_{\mathrm{mp,clean}}$ [%]"]
    fig.legend(handles=handles, labels=labels, ncol=len(handles),
               loc="center", bbox_to_anchor=(centre_x / _width(fig), 1 - y / _height(fig)),
               bbox_transform=fig.transFigure, fontsize=7, frameon=False,
               borderpad=0, borderaxespad=0, handlelength=2.0, handleheight=1.1,
               handletextpad=.6, columnspacing=2.2)


def _atlas_cell(ax, sub, last_row, first_column):
    grid, acovs, taus = plots._grid(sub, "regime")
    a, t = 100 * np.asarray(acovs), np.asarray(taus)
    mesh = ax.pcolormesh(plots._edges(t), plots._edges(a), np.ma.masked_invalid(grid),
                        cmap=ListedColormap([REGIME_FILL[k] for k in (0, 1, 2)]),
                        norm=Normalize(-0.5, 2.5), edgecolors="white", linewidth=0.4)
    np.testing.assert_array_equal(np.ma.filled(mesh.get_array(), np.nan).reshape(grid.shape), grid)
    loss, _, _ = plots._grid(sub, "Pmp_loss_%")
    loss = -loss
    levels = [level for level in CONTOURS if np.nanmin(loss) < level < np.nanmax(loss)]
    if levels:
        cs = ax.contour(t, a, loss, levels=levels, colors="0.15", linewidths=0.5,
                        linestyles="solid")
        for label in ax.clabel(cs, inline=True, inline_spacing=1, fontsize=5.3, fmt="%d"):
            label.set_path_effects([pe.withStroke(linewidth=1.4, foreground="white")])
    ax.set_xlim(plots._edges(t)[[0, -1]])
    ax.set_ylim(plots._edges(a)[[0, -1]])
    ax.set_xticks([0, 0.4, 0.8])
    ax.set_yticks([2, 6, 10])
    ax.tick_params(labelsize=6, pad=1.5, length=2,
                   labelleft=first_column, labelbottom=last_row)
    ax.set_ylabel(r"$A_{\mathrm{cov}}$ (%)" if first_column else "", fontsize=6.3, labelpad=.6)
    ax.set_xlabel(r"$\tau_I$" if last_row else "", fontsize=6.3, labelpad=.6)
    return int(np.isfinite(grid).sum())


RESPONSE_BOX = (15, 22, 70, 62)
LEGEND_Y = (2, 7)
ATLAS_LAYOUT = dict(left=18.5, top=11, cell_width=38.5, cell_height=20.7, gap_x=2.5, gap_y=2,
                    title_y=5.5, contour_key_y=108.5)


def draw_map(states, path):
    """Response map of every saved state with the regime and configuration legend."""
    with plt.rc_context(STYLE):
        fig = plt.figure(figsize=(MAP_WIDTH_MM / 25.4, MAP_HEIGHT_MM / 25.4))
        scatter_points = _regime_key(fig.add_axes(_rect(fig, *RESPONSE_BOX)), states)
        _definitions(fig, RESPONSE_BOX[0] + RESPONSE_BOX[2] / 2)
        _check_text_inside(fig)
        plots.save(fig, path, dpi=600, bbox_inches=None)
    return dict(width_mm=MAP_WIDTH_MM, height_mm=MAP_HEIGHT_MM, png_dpi=600,
                scatter_points_plotted=scatter_points, scatter_points_clipped=0,
                scatter_limits_percent=dict(voltage=[-22, 75], current=[-13, 103]),
                loss_convention="(clean - soiled) / clean; stored changes negated for display",
                configuration_legend_labels=[f"{s.capitalize()}, {o}" for s, o in CONFIGS],
                module_legend_labels=[f"{PRETTY[n]} ({TECH[n]})" for n in ORDER],
                response_map_box_mm=list(RESPONSE_BOX),
                voltage_boundary_percent=REGIME_DV_PCT, current_tolerance_percent=REGIME_DI_PCT,
                palette={str(k): REGIME_FILL[k] for k in (0, 1, 2)},
                source_metrics_recalculated=False)


def draw_atlas(states, path):
    """Regime atlas: module columns, configuration rows and power-loss contours."""
    L = ATLAS_LAYOUT
    left, top, cell_width, cell_height = L["left"], L["top"], L["cell_width"], L["cell_height"]
    gap_x, gap_y = L["gap_x"], L["gap_y"]
    plotted_states = 0
    with plt.rc_context(STYLE):
        fig = plt.figure(figsize=(WIDTH_MM / 25.4, ATLAS_HEIGHT_MM / 25.4))
        for col, name in enumerate(ORDER):
            x = left + col * (cell_width + gap_x)
            _text(fig, x + cell_width / 2, L["title_y"], f"{PRETTY[name]} ({TECH[name]})",
                  ha="center", va="center", fontsize=7.5, fontweight="bold")
            for row, (shape, orientation) in enumerate(CONFIGS):
                y = top + row * (cell_height + gap_y)
                ax = fig.add_axes(_rect(fig, x, y, cell_width, cell_height))
                plotted_states += _atlas_cell(ax, sel(states, name, shape, orientation),
                                              row == len(CONFIGS) - 1, col == 0)
        for row, (shape, orientation) in enumerate(CONFIGS):
            y = top + row * (cell_height + gap_y) + cell_height / 2
            marker_height = 4.3 / 72 * 25.4
            label = _text(fig, 5.5, y - (1 + marker_height) / 2,
                          f"{shape.capitalize()}\n{orientation.capitalize()}", fontsize=6.7,
                          fontweight="bold", ha="center", va="center", rotation=90, multialignment="center")
            label_height = label.get_window_extent(fig.canvas.get_renderer()).height / fig.dpi * 25.4
            _marker(fig, 5.5, y + label_height / 2 + .5, shape, orientation)
        contour_centre = left + (len(ORDER) * cell_width + (len(ORDER) - 1) * gap_x) / 2
        _contour_key(fig, contour_centre, L["contour_key_y"])
        assert len(fig.axes) == 16
        assert [ax.get_ylabel() for ax in fig.axes] == [r"$A_{\mathrm{cov}}$ (%)"] * 4 + [""] * 12
        assert [ax.get_xlabel() for ax in fig.axes] == ["", "", "", r"$\tau_I$"] * 4
        _check_text_inside(fig)
        if plotted_states != len(states):
            raise ValueError("The atlas must include every saved state of the four modules")
        plots.save(fig, path, dpi=600, bbox_inches=None)
    return dict(width_mm=WIDTH_MM, height_mm=ATLAS_HEIGHT_MM, png_dpi=600,
                atlas_panels=16, saved_states_plotted=plotted_states,
                atlas_column_modules=list(ORDER),
                atlas_row_configurations=[dict(shape=s, orientation=o) for s, o in CONFIGS],
                atlas_cell_size_mm=[cell_width, cell_height], atlas_gaps_mm=[gap_x, gap_y],
                contour_levels_percent=list(CONTOURS),
                contour_key_y_mm=L["contour_key_y"], contour_key_centre_x_mm=contour_centre,
                palette={str(k): REGIME_FILL[k] for k in (0, 1, 2)},
                source_metrics_recalculated=False)
