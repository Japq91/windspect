#!/usr/bin/env python3
# -*- coding: utf-8 -*-
from read_file import read_epta_file
import matplotlib.pyplot as plt
import os
import matplotlib.dates as mdates
import matplotlib.gridspec as gridspec

# % MATLAB equivalent:
# % filename = '432024-08-01-00-00.epta';
# % windSpeed = C{2}; windDir = C{3};
# % timestamps = baseDate + timeofday(hora);
filename = '../data/432024-08-01-00-00.epta'  # adjust the path according to your setup
outname = filename.split('/')[-1].replace('epta', 'png')

# === Read EPTA file ===
timestamps, wind_speed, wind_dir, df = read_epta_file(filename)
print(timestamps)
print(f"Read {len(wind_speed)} wind samples")

# === Plot simple wind speed time series ===
plt.figure(figsize=(7, 4))
plt.plot(timestamps, wind_speed, label='Wind speed')
plt.xlabel('Time')
plt.ylabel('Speed [m/s]')
plt.title('Wind time series (.epta file)')
plt.gca().xaxis.set_major_formatter(mdates.DateFormatter('%d-%m %H:%M'))
plt.gcf().autofmt_xdate()
plt.grid(True)
plt.tight_layout()
plt.legend()
plt.savefig(f"../outs/{outname}", dpi=100)

#############################################################################

# Add wind_speed and wind_dir into the DataFrame for unified plotting
df_plot = df.copy()
df_plot['wind_speed'] = wind_speed
df_plot['wind_dir'] = wind_dir

# Variables to plot (4x3 = 12 panels)
vars_to_plot = [
    'wind_speed', 'wind_dir',
    'v2min', 'raj2min', 'dir2min',
    'v10min', 'raj10min', 'dir10min',
    'pressao1', 'temperatura', 'p_orvalho', 'umidade'
]

# === Create multi-panel figure with GridSpec ===
fig = plt.figure(figsize=(10, 7))
gs = gridspec.GridSpec(4, 3, hspace=0.4, wspace=0.3)

axes = []  # list of axes

for idx, var in enumerate(vars_to_plot):
    if idx == 0:
        ax = fig.add_subplot(gs[idx])  # first subplot
    else:
        ax = fig.add_subplot(gs[idx], sharex=axes[0])  # share x-axis with the first one
    axes.append(ax)

    # Plot variable
    ax.plot(timestamps, df_plot[var])
    ax.set_title(var, fontsize=10)
    ax.tick_params(axis='y', labelsize=8)

    # Show x-axis labels only on the last row (indices 9, 10, 11)
    if idx < 9:
        plt.setp(ax.get_xticklabels(), visible=False)
    else:
        ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
        ax.tick_params(axis='x', rotation=45, labelsize=8)

    # Y-axis label depending on variable type
    if 'speed' in var or 'v' in var:
        ax.set_ylabel('[m/s]', fontsize=8)
    elif 'dir' in var:
        ax.set_ylabel('[°]', fontsize=8)
    elif 'temp' in var or 'p_orvalho' in var:
        ax.set_ylabel('[°C]', fontsize=8)
    elif 'umidade' in var:
        ax.set_ylabel('[%]', fontsize=8)
    elif 'pressao' in var:
        ax.set_ylabel('[hPa]', fontsize=8)

fig.suptitle('Time series of EPTA variables', fontsize=12)
outname1 = outname.replace('.png', '_general.png')
plt.savefig(f"../outs/{outname}", dpi=100, bbox_inches='tight')
plt.show()
