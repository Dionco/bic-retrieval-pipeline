#!/usr/bin/env python3
"""
check_region_quality.py
=======================
Check chi²/N per spectral line region after a short diagnostic MCMC run.

Reads fit-data.fits from the Phase 1 output directory and the line list from
config.ini in the star directory. Writes a per-star filtered line list with
bad regions commented out if any exceed the threshold.

Usage:
    python check_region_quality.py <star_dir> <output_dir> [--threshold 50]

Exit codes:
    0 = regions filtered  (line_list_filtered.txt written)
    1 = all regions OK    (no filtering needed)
    2 = error             (missing files, unreadable config, etc.)
"""
import sys
import argparse
import configparser
import os
import numpy as np
from pathlib import Path


# ── Core region logic ─────────────────────────────────────────────────────────

def summarize_region_metrics(flux_fit, fit, error):
    """
    Compute mean chi²/N for an array of pixels in one spectral region.

    Parameters
    ----------
    flux_fit : ndarray  — observed flux for the region pixels
    fit      : ndarray  — model flux for the region pixels
    error    : ndarray  — flux errors for the region pixels

    Returns
    -------
    dict with keys:
        chi2r  : float  — mean pointwise chi²  (nan if no valid pixels)
        n_pix  : int    — number of valid pixels used
    """
    ok = np.isfinite(flux_fit) & np.isfinite(fit) & np.isfinite(error) & (error > 0)
    if not np.any(ok):
        return {'chi2r': np.nan, 'n_pix': 0}
    pointwise_chi2 = ((flux_fit[ok] - fit[ok]) / error[ok]) ** 2
    return {'chi2r': float(np.mean(pointwise_chi2)), 'n_pix': int(pointwise_chi2.size)}


def select_region_pixels(fit_data, entry):
    """
    Return the (order, pixel_indices) pairs of pixels inside this line region
    that are part of IDXTOFIT.

    Pure data selection — no chi² or model arithmetic. Reused by
    compute_region_chi2 (existing chi²/N filter) and the line attribution
    diagnostic (per-line Fisher scoring).

    Parameters
    ----------
    fit_data : dict  — output of load_fit_data (keys: wvl, idxtofit at minimum)
    entry    : dict  — line list entry with keys: lower, upper (in nm)

    Returns
    -------
    list of (order:int, pixel_indices:np.ndarray) tuples, one per order that
    contributes pixels. Empty list if no pixels match.
    """
    wvl      = fit_data['wvl']        # (n_orders, n_pixels), Angstroms
    idxtofit = fit_data['idxtofit']   # (order_indices, pixel_indices)
    n_orders = wvl.shape[0]

    parts = []
    for order in range(n_orders):
        wvl_order = wvl[order] / 10.0          # Angstrom → nm
        valid = np.isfinite(wvl_order)
        if np.sum(valid) < 10:
            continue
        fit_pix = idxtofit[1][idxtofit[0] == order]
        if len(fit_pix) == 0:
            continue
        fit_wvl = wvl_order[fit_pix]
        in_region = (np.isfinite(fit_wvl)
                     & (fit_wvl >= entry['lower'])
                     & (fit_wvl <= entry['upper']))
        if not np.any(in_region):
            continue
        parts.append((order, fit_pix[in_region]))
    return parts


def compute_region_chi2(fit_data, linelist):
    """
    Compute chi²/N for each entry in linelist using the loaded fit_data.

    Parameters
    ----------
    fit_data : dict  — output of load_fit_data (keys: wvl, flux_fit, fit, error, idxtofit)
    linelist : list of dicts  — each with keys: center, lower, upper, element, ion

    Returns
    -------
    list of dicts — one per linelist entry, with all original keys plus chi2r and n_pix
    """
    flux_fit = fit_data['flux_fit']
    fit      = fit_data['fit']
    error    = fit_data['error']

    results = []
    for entry in linelist:
        flux_parts, fit_parts, err_parts = [], [], []
        for order, region_pix in select_region_pixels(fit_data, entry):
            flux_parts.append(flux_fit[order][region_pix])
            fit_parts.append(fit[order][region_pix])
            err_parts.append(error[order][region_pix])

        if flux_parts:
            metrics = summarize_region_metrics(
                np.concatenate(flux_parts),
                np.concatenate(fit_parts),
                np.concatenate(err_parts),
            )
        else:
            metrics = {'chi2r': np.nan, 'n_pix': 0}

        results.append({**entry, **metrics})

    return results


# ── Line list loading ─────────────────────────────────────────────────────────

def load_line_list_with_raw(path):
    """
    Load line list entries, preserving the original raw line for each entry.

    Parameters
    ----------
    path : str  — path to the line list file

    Returns
    -------
    list of dicts with keys: center, lower, upper, element, ion, raw_line
    """
    entries = []
    with open(path) as fh:
        for line in fh:
            raw = line.rstrip('\n')
            stripped = line.split('#')[0].strip()
            if not stripped:
                continue
            parts = stripped.split()
            if len(parts) < 3:
                continue
            try:
                cen   = float(parts[0])
                lower = float(parts[1])
                upper = float(parts[2])
                elem  = parts[3] if len(parts) > 3 else 'Unknown'
                ion   = parts[4] if len(parts) > 4 else '1'
            except ValueError:
                continue
            entries.append({
                'center': cen, 'lower': lower, 'upper': upper,
                'element': elem, 'ion': ion,
                'raw_line': raw,
            })
    return entries


# ── Output writing ────────────────────────────────────────────────────────────

def write_filtered_line_list(star_dir, linelist_path, regions, threshold):
    """
    Write a filtered line list to <star_dir>/line_list_filtered.txt.

    Bad regions (chi2r > threshold) are commented out with their chi2r value
    annotated inline. All original file content is preserved.

    Parameters
    ----------
    star_dir      : str    — star retrieval directory (output file goes here)
    linelist_path : str    — original line list file path
    regions       : list   — output of compute_region_chi2 (includes chi2r)
    threshold     : float  — chi2r cutoff

    Returns
    -------
    (out_path, n_excluded) : (Path, int)
    """
    # Build lookup: (center, lower, upper) → chi2r for bad regions only
    bad_keys = {}
    for r in regions:
        if np.isfinite(r['chi2r']) and r['chi2r'] > threshold:
            bad_keys[(r['center'], r['lower'], r['upper'])] = r['chi2r']

    n_excluded = len(bad_keys)
    n_total = len(regions)
    star_name = Path(star_dir).name

    with open(linelist_path) as fh:
        original_lines = fh.readlines()

    out_lines = [
        f'# Generated by check_region_quality.py — threshold chi2r={threshold:.1f}\n',
        f'# Original line list: {linelist_path}\n',
        f'# Star: {star_name}  |  {n_excluded} of {n_total} regions excluded\n',
    ]

    for raw_line in original_lines:
        # Try to parse as a data line to check if it should be excluded
        stripped = raw_line.split('#')[0].strip()
        if stripped:
            parts = stripped.split()
            if len(parts) >= 3:
                try:
                    key = (float(parts[0]), float(parts[1]), float(parts[2]))
                    if key in bad_keys:
                        chi2r = bad_keys[key]
                        out_lines.append(
                            f'# EXCLUDED chi2r={chi2r:.1f}: {raw_line.rstrip()}\n'
                        )
                        continue
                except ValueError:
                    pass
        out_lines.append(raw_line)

    out_path = Path(star_dir) / 'line_list_filtered.txt'
    with open(out_path, 'w') as fh:
        fh.writelines(out_lines)

    return out_path, n_excluded


def write_report(output_dir, regions, threshold, star_name):
    """
    Write region_filter_report.txt to output_dir.

    Always written (both when filtering occurs and when all regions pass).

    Parameters
    ----------
    output_dir : str   — ASAP Phase 1 output directory
    regions    : list  — output of compute_region_chi2
    threshold  : float — chi2r cutoff used
    star_name  : str   — star identifier for the header
    """
    report_path = Path(output_dir) / 'region_filter_report.txt'
    n_excluded = sum(
        1 for r in regions
        if np.isfinite(r.get('chi2r', np.nan)) and r['chi2r'] > threshold
    )

    with open(report_path, 'w') as fh:
        fh.write(f'# Region quality report\n')
        fh.write(f'# Star: {star_name}\n')
        fh.write(f'# Threshold: chi2r > {threshold:.1f}\n')
        fh.write(f'# Regions excluded: {n_excluded} / {len(regions)}\n')
        fh.write('#\n')
        fh.write(f'{"center_nm":>12}  {"lower_nm":>10}  {"upper_nm":>10}  '
                 f'{"chi2r":>8}  {"n_pix":>6}  {"status"}\n')
        fh.write('-' * 72 + '\n')
        for r in regions:
            chi2r = r['chi2r']
            status = ('EXCLUDED' if np.isfinite(chi2r) and chi2r > threshold
                      else 'KEEP')
            chi2_str = f'{chi2r:.2f}' if np.isfinite(chi2r) else 'nan'
            fh.write(
                f'{r["center"]:>12.4f}  {r["lower"]:>10.4f}  {r["upper"]:>10.4f}  '
                f'{chi2_str:>8}  {r["n_pix"]:>6}  {status}\n'
            )


# ── fit-data.fits loader ──────────────────────────────────────────────────────

def load_fit_data(folder_path):
    """Load spectral fit data from an ASAP output folder's fit-data.fits."""
    from astropy.io import fits

    fit_file = os.path.join(folder_path, 'fit-data.fits')
    if not os.path.exists(fit_file):
        raise FileNotFoundError(f"fit-data.fits not found in {folder_path}")

    hdu = fits.open(fit_file)
    data = {
        'wvl': hdu['WVL'].data,
        'flux': hdu['FLUX'].data,
        'error': hdu['ERROR'].data,
        'flux_fit': hdu['FLUXFIT'].data,
        'fit': hdu['FIT'].data,
        'fit_nomag': hdu['FITNOMAG'].data if 'FITNOMAG' in hdu else None,
        'idxtofit': tuple(hdu['IDXTOFIT'].data)
    }
    hdu.close()
    return data


# ── CLI entry point ───────────────────────────────────────────────────────────

def check(star_dir, output_dir, threshold):
    """
    Run the full region quality check for one star.

    Parameters
    ----------
    star_dir   : str   — star retrieval directory (contains config.ini)
    output_dir : str   — Phase 1 ASAP output directory (contains fit-data.fits)
    threshold  : float — chi2r cutoff; regions above this are excluded

    Returns
    -------
    int  — 0 (filtered), 1 (no filter needed), 2 (error)
    """
    star_path = Path(star_dir)
    output_path = Path(output_dir)
    star_name = star_path.name

    # Read line list path from config
    config_path = star_path / 'config.ini'
    if not config_path.exists():
        print(f'ERROR: config.ini not found in {star_dir}')
        return 2
    cfg = configparser.ConfigParser()
    cfg.read(config_path)
    linelist_path = cfg.get('PATHS', 'linelistfile', fallback='').strip()
    if not linelist_path or not os.path.exists(linelist_path):
        print(f'ERROR: linelistfile not found: {linelist_path}')
        return 2

    # Load fit-data.fits
    try:
        fit_data = load_fit_data(str(output_path))
    except Exception as e:
        print(f'ERROR: could not load fit-data.fits from {output_dir}: {e}')
        return 2

    # Load line list with raw lines preserved
    linelist = load_line_list_with_raw(linelist_path)
    if not linelist:
        print(f'ERROR: no entries found in line list: {linelist_path}')
        return 2

    # Compute chi²/N per region
    regions = compute_region_chi2(fit_data, linelist)

    # Identify bad regions
    bad = [r for r in regions
           if np.isfinite(r['chi2r']) and r['chi2r'] > threshold]

    print(f'{star_name}: {len(regions)} regions checked, '
          f'{len(bad)} above threshold (chi2r > {threshold:.1f})')
    for r in bad:
        print(f'  EXCLUDE {r["center"]:.4f} nm | chi2r={r["chi2r"]:.2f} | '
              f'{r["element"]} {r["ion"]}')

    # Always write the diagnostic report
    write_report(str(output_path), regions, threshold, star_name)

    if bad:
        out_path, n_excl = write_filtered_line_list(
            star_dir, linelist_path, regions, threshold)
        print(f'Filtered line list written: {out_path}  ({n_excl} excluded)')
        return 0

    print('All regions within threshold — no filtering needed')
    return 1


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('star_dir',
                        help='Path to the star retrieval directory (contains config.ini)')
    parser.add_argument('output_dir',
                        help='Path to Phase 1 output directory (contains fit-data.fits)')
    parser.add_argument('--threshold', type=float, default=50.0,
                        help='chi²/N cutoff for filtering (default: 50)')
    args = parser.parse_args()
    sys.exit(check(args.star_dir, args.output_dir, args.threshold))
