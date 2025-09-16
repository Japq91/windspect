#!/usr/bin/env python3
# -*- coding: utf-8 -*-
from read_file import read_epta_file
from espectro_vento import analise_espectral
import matplotlib.pyplot as plt
import os

# === INPUT SETTINGS ===
filename = '../data/432024-08-01-00-00.epta'

# === READ DATA ===
timestamps, wind_speed, _, _ = read_epta_file(filename)
windo = ['rectangular', 'hanning', 'hamming', 'kaiser']

# === SPECTRAL ANALYSIS ===
fs = 1  # Sampling frequency (Hz)
freq, _, amp, _, _ = analise_espectral(wind_speed, dt=1.0, ndf=2, window=windo[0])

# === PLOT ===
plt.figure(figsize=(10, 5))
plt.scatter(freq, amp, s=10, color='w',ec='tab:blue',alpha=.7,lw=.9)
plt.xlabel('Frequency [Hz]')
plt.ylabel('Amplitude')
plt.title('Wind speed spectrum')
plt.grid(True)

# === SAVE FIGURE ===
basename = os.path.basename(filename).replace('.epta', '')
output_path = f"../outs/{basename}_spectrum.png"
plt.savefig(output_path, dpi=100, bbox_inches='tight')
print(f'Spectrum saved at: {output_path}')
plt.show()
