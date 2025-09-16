#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import pandas as pd
from datetime import datetime, timedelta

def read_epta_file(filepath):
    """
    Reads a .epta file with 1 Hz wind data from the PRA1 anemometer.
    Equivalent to: run_anemometro_timestamps.m in MATLAB.

    % MATLAB reference:
    % - fgetl(fid); extracts the base date
    % - textscan(fid, '%s %f %f %*[^\n]', 'HeaderLines', 8);
    % - datetime(C{1}, 'InputFormat','HH:mm:ss') + baseDate

    Parameters
    ----------
    filepath : str
        Path to the .epta file.

    Returns
    -------
    timestamps : pd.Series of datetime
        Time vector with proper date handling (midnight rollover included).
    wind_speed : pd.Series
        Wind speed values (m/s).
    wind_dir : pd.Series
        Wind direction values (degrees).
    df : pd.DataFrame
        Full DataFrame with all variables in the file.
    """
    # Open file and extract base date from the second line
    with open(filepath, 'r', encoding='latin1') as f:
        _ = f.readline()  # Skip the first line
        second_line = f.readline()
        date_str = second_line.strip().split(':', 1)[-1].strip()
        base_date = datetime.strptime(date_str, '%d/%m/%Y %H:%M:%S')

    # Column names as defined in the PRA1 .epta file format
    column_names = [
        'hora', 'wind_speed', 'wind_dir',        # columns 0,1,2
        'v2min', 'raj2min', 'dir2min',
        'v10min', 'raj10min', 'dir10min',
        'pressao1', 'qnh1', 'qfe1',
        'pressao2', 'qnh2_2', 'qfe2',
        'temperatura', 'p_orvalho', 'umidade',
        'alt_dens', 'alt_pres'
    ]

    # Read data block
    df = pd.read_csv(
        filepath,
        skiprows=8,
        sep=r'\s+',
        header=None,
        names=column_names,
        encoding='latin1'
    )

    # Convert 'hora' column (HH:MM:SS) into full datetime
    full_datetime = pd.to_datetime(df['hora'], format='%H:%M:%S').dt.time
    timestamps = []
    current_date = base_date.date()

    for i, t in enumerate(full_datetime):
        # Detect midnight rollover
        if i > 0 and t < full_datetime[i - 1]:
            current_date += pd.Timedelta(days=1)  # crossed midnight
        timestamps.append(datetime.combine(current_date, t))

    timestamps = pd.Series(timestamps)

    return timestamps, df['wind_speed'], df['wind_dir'], df
