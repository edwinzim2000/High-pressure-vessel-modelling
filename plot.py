import numpy as np
import matplotlib.pyplot as plt
from math import pi

def replace_tick_label(ax, axis, idx, unit, offset):
    # Dummy function for compatibility; implement as needed
    pass

def plot_vessel_layup(design, folder_paths, plot_content, plot_content_generic, config_hash, variation_name):
    iso_orange = (255/255, 122/255, 5/255)
    vessel = design.vessel
    linewidth = 2  # Default linewidth

    z_i_cfrp = vessel.z_i_cfrp
    r_i_cfrp = vessel.r_i_cfrp
    z_o_cfrp = vessel.z_o_cfrp
    r_o_cfrp = vessel.r_o_cfrp
    z_o_iso = vessel.z_o_iso
    r_o_iso = vessel.r_o_iso
    phi_iso = vessel.phi_iso

    if vessel.wound_layup == 1:
        z_min = np.floor(np.nanmin(z_o_cfrp) / 50) * 50
        z_max = np.ceil(np.nanmax(z_o_cfrp) / 50) * 50
    else:
        z_min = np.floor(np.nanmin(z_o_iso) / 50) * 50
        z_max = np.ceil(np.nanmax(z_o_iso) / 50) * 50

    r_min = 0

    if vessel.wound_layup == 1:
        r_max = np.ceil(np.nanmax(r_o_cfrp) / 50) * 50
    else:
        r_max = np.ceil(max(r_o_iso) / 50) * 50

    if vessel.wound_layup == 1:
        fig, axs = plt.subplots(2, 2, figsize=(12, 8))
        ax1, ax2 = axs[0]
        ax3, ax4 = axs[1]
        for ax in [ax1, ax2, ax3, ax4]:
            ax.ticklabel_format(style='plain', axis='x')
    else:
        fig, axs = plt.subplots(1, 2, figsize=(12, 8))
        ax1, ax2 = axs
        ax1.ticklabel_format(style='plain', axis='x')
        ax2.ticklabel_format(style='plain', axis='x')

    angle_ticks = [0, 15, 30, 45, 60, 75, 90]

    if vessel.wound_layup == 1:
        z = vessel.z
        r = vessel.r
        phi_wound = vessel.phi_wound
        phi_compound = vessel.phi_compound
        n_layer_max = vessel.n_layer[-1]

        ax3.set_xlim(z_min, z_max)
        ax4.set_xlim(z_min, z_max)
        lamb_max = 0.35
        lamb_min = -0.35
        ax3.set_ylim(lamb_min, lamb_max)
        ax4.set_ylim(0, 90)
        ax3.set_yticks([-0.3, -0.15, 0, 0.15, 0.3])
        ax4.set_yticks(angle_ticks)
        ax4.set_yticklabels([fr'\ang{{{tick}}}' for tick in angle_ticks])
        ax3.set_xlabel('z')
        ax4.set_xlabel('z')
        ax3.set_ylabel('\$\lambda\$')
        ax4.set_ylabel('\$\gamma\$')
        replace_tick_label(ax3, 'x', 0, 'mm', -2)
        replace_tick_label(ax4, 'x', 0, 'mm', -2)
        for j in range(1, int(n_layer_max)):
            ax3.plot(z[0, :], vessel.lamb_plot[j, :], color='black', linewidth=linewidth)
            ax4.plot(z[0, :], phi_wound[j, :] / pi * 180, color='black', linewidth=linewidth)
            nonzero_indices = np.logical_and(z[j, :] != 0, r[j, :] != 0)
            ax1.plot(z[j, nonzero_indices], r[j, nonzero_indices], color='black', linewidth=linewidth * 0.75)
            ax4.plot(z[0, nonzero_indices], phi_wound[j, nonzero_indices] / pi * 180, color='black', linewidth=linewidth)
        ax2.plot(z[0, :], phi_compound / pi * 180, color='black', linewidth=linewidth)
        ax4.plot(z_i_cfrp, phi_iso / pi * 180, '--', color=iso_orange, linewidth=linewidth * 1.5)

    ax1.set_xlim(z_min, z_max)
    ax2.set_xlim(z_min, z_max)
    ax1.set_ylim(r_min, r_max)
    ax2.set_ylim(0, 90)
    ax2.set_yticks(angle_ticks)
    ax2.set_yticklabels([fr'\ang{{{tick}}}' for tick in angle_ticks])
    y_range = r_max - r_min
    tick_interval = max(50, np.ceil(y_range / 5 / 50) * 50)
    y_ticks = np.arange(r_min, r_max + 0.1, tick_interval)
    ax1.set_yticks(y_ticks)
    replace_tick_label(ax1, 'x', 0, 'mm', -2)
    replace_tick_label(ax2, 'x', 0, 'mm', -2)
    replace_tick_label(ax1, 'y', 0, 'mm', -2)
    ax1.set_xlabel('z')
    ax2.set_xlabel('z')
    ax1.set_ylabel(r'r')
    ax2.set_ylabel(r'\$\gamma_\text{AWV}\$')
    ax1.plot(z_i_cfrp, r_i_cfrp, color='black', linewidth=linewidth)
    ax1.plot(z_o_iso, r_o_iso, '--', color=iso_orange, linewidth=linewidth * 1.5)
    ax2.plot(z_i_cfrp, phi_iso / pi * 180, '--', color=iso_orange, linewidth=linewidth * 1.5)

    if hasattr(design.vessel, 'a') and hasattr(design.vessel, 'b'):
        a_b_ratio = design.vessel.a / design.vessel.b
        if a_b_ratio < 1:
            ratio_str = f"{int(a_b_ratio):02d}_{int(a_b_ratio * 100) % 100:d}"
        elif a_b_ratio < 10:
            if a_b_ratio.is_integer():
                ratio_str = f"{int(a_b_ratio):02d}"
            else:
                ratio_str = f"{int(a_b_ratio):02d}_{int((a_b_ratio - int(a_b_ratio)) * 10):d}"
        else:
            ratio_str = f"{int(a_b_ratio):02d}"
    else:
        z = vessel.z_i_cfrp
        r = vessel.r_i_cfrp
        ratio = np.nanmax(z) / np.nanmax(r)
        if ratio.is_integer():
            ratio_str = f"{int(ratio):02d}"
        else:
            ratio_str = f"{ratio:.2f}"

    if 'svg' in plot_content_generic.get("plot_format", []):
        fig.savefig(folder_paths['result_plot_design'] / f'{variation_name}_{config_hash}_{ratio_str}_vessel_layup.svg', format='svg')
    if 'png' in plot_content_generic.get("plot_format", []):
        fig.savefig(folder_paths['result_plot_design'] / f'{variation_name}_{config_hash}_{ratio_str}_vessel_layup.png', format='png')
    plt.close(fig)