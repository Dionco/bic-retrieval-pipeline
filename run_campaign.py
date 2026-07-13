#!/usr/bin/env python3
"""run_campaign.py — BIC-optimal magnetic retrieval campaign driver for ASAP.

One CLI replacing the former trio of bash drivers (run_full_campaign.sh,
run_with_region_filter_v2.sh, run_bic_optimal.sh):

    full         three-phase campaign: Phase A -> B -> C
    retrieve     two-phase region-filtered retrieval (the former v2 runner)
    bic-optimal  Phase C only: BIC-optimal retrieval from a bic_scan result

Run  python run_campaign.py <subcommand> --help  for the options of each.

Phases of 'full':
    A   full-grid retrieval per star: magFields = 0..MAX_B kG (1 kG steps),
        uniform filling factors, via the two-phase 'retrieve' machinery.
        Output: <star>/output_<star>_<phase-a-id>/
    B   BIC collapse scan (bic_scan.py) on every Phase A output.
        Output: bic_scan/{summary.csv, filling_factors.csv, ...} per star
    C   BIC-optimal retrieval: magFields = 0..max_B(BIC-min) plus the
        matching filling factors, re-run from the pristine line list so
        region filtering is redone against the new magnetic grid.
        Output: <star>/output_<star>_<phase-c-id>/

The 'retrieve' machinery is itself two-phase:
    1   short diagnostic MCMC; chi2/N is computed per line-list region and
        regions above --threshold are commented out into a per-star
        line_list_filtered.txt
    2   full MCMC (fixed steps, or convergence batches with an
        autocorrelation check between batches). If the normalization factor
        moved by >20% during the run, the retrieval is re-run once.

Each star's config.ini is snapshotted before any edit and restored
afterwards, including on failure and Ctrl-C / SIGTERM.

Campaigns are resumable: Phase A is skipped for stars whose output folder
exists (--redo-phase-a to force), Phase B for outputs that already have
bic_scan/summary.csv (delete a star's bic_scan/ folder to redo).
"""
import argparse
import configparser
import contextlib
import csv
import re
import shutil
import signal
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
START = time.monotonic()
RULE = '═' * 50


# ── Small helpers ─────────────────────────────────────────────────────────────

def elapsed_hms():
    t = int(time.monotonic() - START)
    return '%02d:%02d:%02d' % (t // 3600, (t % 3600) // 60, t % 60)


def log(msg):
    print('  [%s] %s' % (elapsed_hms(), msg), flush=True)


def die(msg, code=2):
    print('ERROR: %s' % msg, file=sys.stderr)
    sys.exit(code)


def star_header(idx, total, name):
    print('\n[%02d/%02d | %s] ══ %s ══' % (idx, total, elapsed_hms(), name),
          flush=True)


class Tee:
    """Duplicate a stream to a log file (line-buffered)."""

    def __init__(self, stream, fh):
        self.stream, self.fh = stream, fh

    def write(self, s):
        self.stream.write(s)
        self.fh.write(s)
        self.fh.flush()

    def flush(self):
        self.stream.flush()
        self.fh.flush()


def setup_logging(retrievals_dir, name):
    """Duplicate stdout+stderr to <retrievals-dir>/logs/<name>_<timestamp>.log."""
    log_dir = retrievals_dir / 'logs'
    log_dir.mkdir(exist_ok=True)
    log_file = log_dir / ('%s_%s.log' % (name, datetime.now().strftime('%Y-%m-%d_%H-%M-%S')))
    fh = open(log_file, 'a')
    sys.stdout = Tee(sys.stdout, fh)
    sys.stderr = Tee(sys.stderr, fh)
    return log_file


def install_signal_handlers():
    """Turn SIGTERM into an exception so finally-blocks (config restore) run."""
    def _term(signum, frame):
        raise SystemExit(128 + signum)
    signal.signal(signal.SIGTERM, _term)


# ── Retrievals dir / star discovery ───────────────────────────────────────────

def resolve_retrievals_dir(arg):
    rdir = Path(arg) if arg else Path.cwd() / '06_retrievals'
    if not rdir.is_dir():
        die('retrievals directory not found: %s\n'
            '       pass --retrievals-dir DIR, or run from a directory '
            'containing 06_retrievals/' % rdir)
    return rdir.resolve()


def find_stars(rdir, star_filters):
    """Star dirs = subdirectories of rdir that contain a config.ini."""
    if star_filters:
        stars = []
        for star in star_filters:
            if not (rdir / star).is_dir():
                die('star directory not found: %s\n'
                    '       use --list-stars to see available stars' % (rdir / star))
            if star not in stars:
                stars.append(star)
        return stars
    stars = sorted(d.name for d in rdir.iterdir()
                   if d.is_dir() and (d / 'config.ini').is_file())
    if not stars:
        die('no star directories (containing config.ini) found in %s' % rdir)
    return stars


def check_asap_importable():
    import importlib.util
    if importlib.util.find_spec('asap') is None:
        die("this python cannot import the 'asap' package.\n"
            '       activate your ASAP environment first, e.g.:  conda activate asap')


# ── config.ini editing ────────────────────────────────────────────────────────

def set_config_values(star_dir, updates):
    """Apply {(section, key): value} updates to <star_dir>/config.ini."""
    path = star_dir / 'config.ini'
    cfg = configparser.ConfigParser()
    cfg.read(path)
    for (section, key), value in updates.items():
        if not cfg.has_section(section):
            cfg.add_section(section)
        cfg[section][key] = value
    with open(path, 'w') as f:
        cfg.write(f)


@contextlib.contextmanager
def config_snapshot(star_dir):
    """Snapshot config.ini and restore it on exit (also on error/interrupt)."""
    path = star_dir / 'config.ini'
    original = path.read_text()
    try:
        yield original
    finally:
        path.write_text(original)


# ── ASAP invocation and the two-phase retrieve machinery ─────────────────────

def run_asap(star_dir, star, folder_id, log_path):
    """Run 'python -m asap <star> <folder_id>' in star_dir, appending output."""
    with open(log_path, 'a') as fh:
        rc = subprocess.call([sys.executable, '-m', 'asap', star, folder_id],
                             cwd=str(star_dir), stdout=fh, stderr=fh)
    return rc


def phase2_loop(label, star_dir, star, folder_id, out_dir, star_log,
                mode, batch_steps, max_batches):
    """Fixed-length run, or convergence batches. Returns True on success."""
    out_dir.mkdir(exist_ok=True)

    if mode == 'fixed':
        log('-> %s | fixed %s steps' % (label, batch_steps))
        if run_asap(star_dir, star, folder_id, star_log) != 0:
            log('ERROR: %s ASAP failed for %s' % (label, star))
            return False
        log('✓ DONE (%s)' % label)
        return True

    import check_convergence
    log('-> %s | convergence (max %d batches x %s steps)'
        % (label, max_batches, batch_steps))
    for batch in range(1, max_batches + 1):
        log('  Batch %d/%d' % (batch, max_batches))
        if run_asap(star_dir, star, folder_id, star_log) != 0:
            log('ERROR: ASAP failed on batch %d for %s' % (batch, star))
            return False
        conv = check_convergence.check(str(out_dir))
        if conv == 0:
            log('✓ CONVERGED (%s): %s after batch %d' % (label, star, batch))
            return True
        if conv == 2:
            log('ERROR: convergence check failed (%s) for %s' % (label, star))
            return False
    log('MAX STEPS REACHED (%s): %s did not converge' % (label, star))
    return False


def read_normfactors(results_file, normfactors_file):
    """(norm_factor used in the run, current normFactors.txt value) as floats."""
    used = None
    for line in results_file.read_text().splitlines():
        if 'norm_factor' in line:
            used = line.split()[-1]
    if used is None:
        return None, None
    new = normfactors_file.read_text().split()[1]
    return float(used), float(new)


def retrieve_star(rdir, star, opt):
    """Two-phase filter+fit for one star (the former v2 per-star loop body).

    Returns (status, filtered) with status in
    {'CONVERGED', 'PHASE1_ONLY', 'FAILED'}.
    """
    import check_region_quality

    star_dir = rdir / star
    out_dir = star_dir / ('output_%s_%s' % (star, opt.folder_id))
    diag_dir = star_dir / (out_dir.name + '_diag')
    phase1_log = out_dir / 'asap_phase1.log'
    star_log = out_dir / 'asap.log'
    filtered_list = star_dir / 'line_list_filtered.txt'
    filtered = 'no'

    if not (star_dir / 'config_original.ini').is_file():
        shutil.copy(star_dir / 'config.ini', star_dir / 'config_original.ini')
        log('Backed up config.ini -> config_original.ini')

    with config_snapshot(star_dir) as orig_config:
        # filter_exit controls Phase 2 setup: 0 = start fresh (filtered list
        # or explicit fresh start), 1 = continue from the Phase 1 backend.
        # With Phase 1 skipped there is no backend, so default to 0.
        filter_exit = 0

        if opt.skip_phase1:
            log('-> Phase 1 SKIPPED (--skip-phase1)')
        else:
            log('-> Phase 1 | diag %s steps  (log: %s/asap_phase1.log)'
                % (opt.diag_steps, out_dir.name))
            out_dir.mkdir(exist_ok=True)
            set_config_values(star_dir, {('MCMC', 'nbsteps'): str(opt.diag_steps),
                                         ('MCMC', 'savebackend'): 'True'})
            if run_asap(star_dir, star, opt.folder_id, phase1_log) != 0:
                log('ERROR: Phase 1 failed for %s, skipping' % star)
                return 'FAILED', filtered

            log('-> Filter check (threshold=%s)' % opt.threshold)
            filter_exit = check_region_quality.check(
                str(star_dir), str(out_dir), float(opt.threshold))
            if filter_exit == 0:
                log('FILTERED -- archiving Phase 1 output -> %s/' % diag_dir.name)
                shutil.move(str(out_dir), str(diag_dir))
                filtered = 'yes'
            elif filter_exit == 1:
                log('NO_FILTER: all regions OK, continuing from Phase 1 backend')
            else:
                log('ERROR: check_region_quality failed for %s, skipping' % star)
                return 'FAILED', filtered

        if opt.skip_phase2:
            log('-> Phase 2 SKIPPED (--skip-phase2)')
            return 'PHASE1_ONLY', filtered

        # Configure Phase 2: reset to the entry config, then apply overrides.
        (star_dir / 'config.ini').write_text(orig_config)
        updates = {('MCMC', 'nbsteps'): str(opt.batch_steps),
                   ('MCMC', 'savebackend'):
                       'False' if opt.phase2_mode == 'fixed' else 'True'}
        if filter_exit == 0:
            if opt.skip_phase1:
                if opt.use_filtered_list:
                    if filtered_list.is_file():
                        updates[('PATHS', 'linelistfile')] = str(filtered_list)
                        log('Using pre-computed filtered list: %s' % filtered_list)
                        filtered = 'pre-computed'
                    else:
                        # No filtered list means Phase 1 found no bad regions
                        # for this star; fall through to the default line list.
                        log('No filtered list found (all regions kept) '
                            '-- using default line list')
                        filtered = 'all-kept'
            else:
                updates[('PATHS', 'linelistfile')] = str(filtered_list)
        set_config_values(star_dir, updates)

        if not phase2_loop('Phase 2', star_dir, star, opt.folder_id, out_dir,
                           star_log, opt.phase2_mode, opt.batch_steps,
                           opt.max_batches):
            return 'FAILED', filtered

        # Normfactor check: re-run once if it moved by more than 20%.
        results = out_dir / 'results.txt'
        nf_file = star_dir / 'normFactors.txt'
        if results.is_file() and nf_file.is_file():
            used, new = read_normfactors(results, nf_file)
            if used is None:
                pass
            elif abs(used - new) / max(abs(used), abs(new)) > 0.20:
                log('Normfactor changed >20%% (used=%s, new=%s) -- re-running Phase 2'
                    % (used, new))
                (out_dir / 'backend.h5').unlink(missing_ok=True)
                if not phase2_loop('NF re-run', star_dir, star, opt.folder_id,
                                   out_dir, star_log, opt.phase2_mode,
                                   opt.batch_steps, opt.max_batches):
                    log('ERROR: NF re-run failed for %s' % star)
            else:
                log('Normfactor OK (used=%s, new=%s, diff <= 20%%)' % (used, new))

        return 'CONVERGED', filtered


# ── Phase C: read the BIC-optimal configuration from a bic_scan output ───────

def read_bic_optimal(summary_csv, ff_csv):
    """Return (magfields, fillfactors, max_B, iteration) at the BIC minimum."""
    with open(summary_csv) as f:
        rows = list(csv.DictReader(f))
    best = min(rows, key=lambda r: float(r['BIC']))
    it = int(best['iteration'])
    with open(ff_csv) as f:
        ff_rows = list(csv.DictReader(f))
    col = 'iter_%d' % it
    bs, ffs = [], []
    for row in ff_rows:
        v = row[col]
        if v == '' or v.lower() == 'nan':
            continue
        bs.append(int(float(row['B_kG'])))
        ffs.append(float(v))
    # Renormalise (results.txt was rounded to 4 decimals)
    s = sum(ffs)
    if s > 0:
        ffs = [v / s for v in ffs]
    magfields = ' '.join(str(b) for b in bs)
    fillfactors = ' '.join('%.6f' % v for v in ffs)
    return magfields, fillfactors, int(float(best['max_B_kG'])), it


def bic_optimal_star(rdir, star, source_suffix, opt):
    """Phase C for one star. Returns (status, max_B) with status in
    {'OK', 'SKIPPED', 'FAILED'}."""
    star_dir = rdir / star
    bic_dir = star_dir / ('output_%s_%s' % (star, source_suffix)) / 'bic_scan'
    summary_csv = bic_dir / 'summary.csv'
    ff_csv = bic_dir / 'filling_factors.csv'

    if not summary_csv.is_file() or not ff_csv.is_file():
        print('  SKIP: missing bic_scan output under %s' % bic_dir)
        return 'SKIPPED', None

    try:
        magfields, fillfactors, max_b, it = read_bic_optimal(summary_csv, ff_csv)
    except Exception as e:
        print('  ERROR: failed to parse bic_scan for %s: %s' % (star, e))
        return 'FAILED', None

    print('  BIC-min iter=%d  max_B=%d kG' % (it, max_b))
    print('  magFields   = %s' % magfields)
    print('  fillFactors = %s' % fillfactors)

    with config_snapshot(star_dir):
        set_config_values(star_dir, {('MAIN', 'magFields'): magfields,
                                     ('MAIN', 'fillFactors'): fillfactors})
        status, _ = retrieve_star(rdir, star, opt)

    if status == 'FAILED':
        print('  ✗ FAIL: %s' % star)
        return 'FAILED', max_b
    print('  ✓ DONE: %s' % star)
    return 'OK', max_b


# ── Shared banners / summaries ────────────────────────────────────────────────

def print_banner(title, fields):
    print(RULE)
    print(title)
    for k, v in fields:
        print('  %-15s %s' % (k + ':', v))
    print(RULE, flush=True)


def print_star_table(header, rows):
    print()
    widths = [max(len(str(r[i])) for r in [header] + rows) + 2
              for i in range(len(header))]
    for r in [header, ['-' * len(h) for h in header]] + rows:
        print(''.join(str(c).ljust(w) for c, w in zip(r, widths)).rstrip())


# ── Subcommand: retrieve ──────────────────────────────────────────────────────

def cmd_retrieve(args):
    if args.skip_phase1 and args.skip_phase2:
        die('--skip-phase1 and --skip-phase2 together leave nothing to run')
    rdir = resolve_retrievals_dir(args.retrievals_dir)
    stars = find_stars(rdir, args.star)
    check_asap_importable()
    log_file = setup_logging(rdir, 'run_filtered_%s' % args.folder_id)

    print_banner('Region-filter retrieval: %d star(s)' % len(stars), [
        ('retrievals', rdir), ('threshold', args.threshold),
        ('diag-steps', args.diag_steps), ('batch-steps', args.batch_steps),
        ('max-batches', '%s  (convergence mode only)' % args.max_batches),
        ('folder-id', args.folder_id), ('phase2-mode', args.phase2_mode),
        ('skip-phase1', args.skip_phase1), ('skip-phase2', args.skip_phase2),
        ('use-filtered', args.use_filtered_list), ('main log', log_file)])

    status, filtered = {}, {}
    for idx, star in enumerate(stars, 1):
        star_header(idx, len(stars), star)
        status[star], filtered[star] = retrieve_star(rdir, star, args)

    n_fail = sum(1 for s in status.values() if s == 'FAILED')
    print('\n' + RULE + '\nSUMMARY')
    print('Total stars:  %d' % len(stars))
    print('Converged:    %d' % sum(1 for s in status.values() if s == 'CONVERGED'))
    print('Filtered:     %d' % sum(1 for f in filtered.values() if f == 'yes'))
    print('Failed:       %d' % n_fail)
    print('Total time:   %s' % elapsed_hms())
    print_star_table(['Star', 'Status', 'Filtered'],
                     [[s, status[s], filtered[s]] for s in stars])
    print(RULE)
    return 1 if n_fail else 0


# ── Subcommand: bic-optimal ───────────────────────────────────────────────────

def cmd_bic_optimal(args):
    if args.use_filtered_list:
        args.skip_phase1 = True
    if args.skip_phase1 and args.skip_phase2:
        die('--skip-diag and --skip-full together leave nothing to run')
    rdir = resolve_retrievals_dir(args.retrievals_dir)
    stars = find_stars(rdir, args.star)
    check_asap_importable()
    log_file = setup_logging(rdir, 'run_bic_optimal_%s' % args.folder_id)

    print_banner('BIC-optimal retrieval: %d star(s)' % len(stars), [
        ('retrievals', rdir), ('source-suffix', args.source_suffix),
        ('folder-id', args.folder_id), ('skip-diag', args.skip_phase1),
        ('skip-full', args.skip_phase2),
        ('use-filtered', args.use_filtered_list), ('main log', log_file)])

    status, max_b = {}, {}
    for idx, star in enumerate(stars, 1):
        star_header(idx, len(stars), star)
        status[star], max_b[star] = bic_optimal_star(rdir, star,
                                                     args.source_suffix, args)

    n_fail = sum(1 for s in status.values() if s == 'FAILED')
    print('\n' + RULE + '\nSUMMARY')
    print('Total stars: %d' % len(stars))
    print('Processed:   %d' % sum(1 for s in status.values() if s == 'OK'))
    print('Skipped:     %d' % sum(1 for s in status.values() if s == 'SKIPPED'))
    print('Failed:      %d' % n_fail)
    print('Elapsed:     %s' % elapsed_hms())
    print_star_table(['Star', 'Status', 'max_B_kG'],
                     [[s, status[s], max_b[s] if max_b[s] is not None else 'n/a']
                      for s in stars])
    print(RULE)
    return 2 if n_fail else 0


# ── Subcommand: full ──────────────────────────────────────────────────────────

def list_stars(rdir, stars, phase_a_id, phase_c_id):
    print('%d star(s) in %s' % (len(stars), rdir))
    print('(A = output_*_%s, B = its bic_scan/summary.csv, C = output_*_%s)'
          % (phase_a_id, phase_c_id))
    rows = []
    for star in stars:
        a_dir = rdir / star / ('output_%s_%s' % (star, phase_a_id))
        c_dir = rdir / star / ('output_%s_%s' % (star, phase_c_id))
        rows.append([star,
                     'done' if a_dir.is_dir() else '-',
                     'done' if (a_dir / 'bic_scan' / 'summary.csv').is_file() else '-',
                     'done' if c_dir.is_dir() else '-'])
    print_star_table(['star', 'phase A', 'phase B', 'phase C'], rows)


def cmd_full(args):
    for folder_id in (args.phase_a_id, args.phase_c_id):
        if not re.match(r'^[A-Za-z0-9._-]+$', folder_id):
            die("folder id '%s' contains characters unsafe for folder names"
                % folder_id)
    if args.max_b < 1:
        die('--max-B must be a positive integer (got: %s)' % args.max_b)

    rdir = resolve_retrievals_dir(args.retrievals_dir)
    stars = find_stars(rdir, args.star)
    if args.list_stars:
        list_stars(rdir, stars, args.phase_a_id, args.phase_c_id)
        return 0

    dry = args.dry_run
    if not dry:
        check_asap_importable()
        log_file = setup_logging(rdir, 'run_full_campaign_%s_to_%s'
                                 % (args.phase_a_id, args.phase_c_id))
    else:
        log_file = '(none — dry run)'

    n_comp = args.max_b + 1
    magfields_a = ' '.join(str(i) for i in range(n_comp))
    fillfactors_a = ' '.join('%.10f' % (1.0 / n_comp) for _ in range(n_comp))

    print_banner('Full BIC campaign: %d star(s)%s'
                 % (len(stars), '   [DRY RUN — nothing will be executed]' if dry else ''), [
        ('retrievals', rdir),
        ('Phase A id', '%s  (magFields 0..%d at 1 kG, uniform ff=1/%d)'
         % (args.phase_a_id, args.max_b, n_comp)),
        ('Phase C id', '%s  (BIC-optimal magFields + fillFactors)' % args.phase_c_id),
        ('skip A/B/C', '%d/%d/%d   redo-A: %d   phase-C-reuse-filtered: %d'
         % (args.skip_phase_a, args.skip_phase_b, args.skip_phase_c,
            args.redo_phase_a, args.phase_c_use_filtered_list)),
        ('main log', log_file)])

    exit_code = 0

    # ── Phase A ──
    a_ok, a_skip, a_fail = [], [], []
    if args.skip_phase_a:
        print('\n[%s] Phase A skipped by --skip-phase-a' % elapsed_hms())
    else:
        print('\n' + RULE)
        print('[%s] Phase A  —  full %d kG grid retrieval per star'
              % (elapsed_hms(), args.max_b))
        print(RULE)
        a_opt = argparse.Namespace(
            folder_id=args.phase_a_id, threshold=args.threshold,
            diag_steps=args.diag_steps, batch_steps=args.batch_steps,
            max_batches=args.max_batches, phase2_mode=args.phase2_mode,
            skip_phase1=False, skip_phase2=False, use_filtered_list=False)
        for idx, star in enumerate(stars, 1):
            star_dir = rdir / star
            out_dir = star_dir / ('output_%s_%s' % (star, args.phase_a_id))
            print('\n[A %02d/%02d | %s] ══ %s ══'
                  % (idx, len(stars), elapsed_hms(), star), flush=True)
            if out_dir.is_dir() and not args.redo_phase_a:
                print('  SKIP Phase A: %s already exists (use --redo-phase-a to force)'
                      % out_dir)
                a_skip.append(star)
                continue
            if dry:
                print('  DRY RUN: would set magFields = %s (uniform ff) in '
                      '%s/config.ini and run the two-phase retrieval '
                      '(folder-id %s)' % (magfields_a, star_dir, args.phase_a_id))
                continue
            with config_snapshot(star_dir):
                set_config_values(star_dir,
                                  {('MAIN', 'magFields'): magfields_a,
                                   ('MAIN', 'fillFactors'): fillfactors_a})
                status, _ = retrieve_star(rdir, star, a_opt)
            if status == 'FAILED':
                print('  ✗ Phase A failed: %s' % star)
                a_fail.append(star)
            else:
                print('  ✓ Phase A done: %s' % star)
                a_ok.append(star)
        print('\nPhase A summary: %d ok, %d skipped, %d failed'
              % (len(a_ok), len(a_skip), len(a_fail)))

    # ── Phase B ──
    if args.skip_phase_b:
        print('\n[%s] Phase B skipped by --skip-phase-b' % elapsed_hms())
    else:
        print('\n' + RULE)
        print('[%s] Phase B  —  BIC scan on output_*_%s/'
              % (elapsed_hms(), args.phase_a_id))
        print(RULE)
        if args.star:
            # Per-star mode for an explicit selection (shares the grid cache)
            grid_cache = None
            for star in stars:
                out_dir = rdir / star / ('output_%s_%s' % (star, args.phase_a_id))
                if not out_dir.is_dir():
                    print('  SKIP Phase B: %s not found' % out_dir)
                    continue
                if (out_dir / 'bic_scan' / 'summary.csv').is_file():
                    print('  SKIP Phase B: %s already has bic_scan/summary.csv' % star)
                    continue
                print('  -> bic_scan %s' % out_dir)
                if dry:
                    continue
                import bic_scan
                try:
                    grid_cache = bic_scan.run_one(str(out_dir), grid_cache=grid_cache)
                except Exception as e:
                    print('  WARN: bic_scan failed for %s: %s' % (star, e))
                    exit_code = 1
        else:
            print('  -> bic_scan (batch) %s --suffix %s --skip-existing'
                  % (rdir, args.phase_a_id))
            if not dry:
                import bic_scan
                try:
                    bic_scan.run_batch(str(rdir), args.phase_a_id, skip_existing=True)
                except SystemExit as e:
                    if e.code:
                        print('  WARN: one or more bic_scan runs failed (see log)')
                        exit_code = 1

    # ── Phase C ──
    if args.skip_phase_c:
        print('\n[%s] Phase C skipped by --skip-phase-c' % elapsed_hms())
    else:
        print('\n' + RULE)
        print('[%s] Phase C  —  BIC-optimal retrieval (folder-id: %s)'
              % (elapsed_hms(), args.phase_c_id))
        print(RULE)
        c_opt = argparse.Namespace(
            folder_id=args.phase_c_id, threshold=args.threshold,
            diag_steps=args.diag_steps, batch_steps=args.batch_steps,
            max_batches=args.max_batches, phase2_mode=args.phase2_mode,
            skip_phase1=args.phase_c_use_filtered_list, skip_phase2=False,
            use_filtered_list=args.phase_c_use_filtered_list)
        for idx, star in enumerate(stars, 1):
            print('\n[C %02d/%02d | %s] ══ %s ══'
                  % (idx, len(stars), elapsed_hms(), star), flush=True)
            if dry:
                print('  DRY RUN: would read bic_scan from output_*_%s and run '
                      'the BIC-optimal retrieval (folder-id %s)'
                      % (args.phase_a_id, args.phase_c_id))
                continue
            status, _ = bic_optimal_star(rdir, star, args.phase_a_id, c_opt)
            if status == 'FAILED':
                exit_code = 1

    # ── Final summary ──
    print('\n' + RULE)
    print('FULL CAMPAIGN %s — total elapsed %s'
          % ('DRY RUN COMPLETE' if dry else 'COMPLETE', elapsed_hms()))
    print(RULE)
    if not args.skip_phase_a:
        print('  Phase A:  %d ok, %d skipped, %d failed'
              % (len(a_ok), len(a_skip), len(a_fail)))
        if a_fail:
            print('    failed: %s' % ' '.join(a_fail))
            exit_code = 1
    print('  Main log: %s' % log_file)
    return exit_code


# ── CLI ───────────────────────────────────────────────────────────────────────

def star_list(value):
    return [s for s in value.split(',') if s]


def add_common_options(p):
    p.add_argument('--retrievals-dir', metavar='DIR', default=None,
                   help='directory containing the per-star folders '
                        '(default: ./06_retrievals in the current working '
                        'directory); only subdirectories containing a '
                        'config.ini are treated as stars')
    p.add_argument('--star', metavar='STAR', action='extend', type=star_list,
                   default=[], help='process only this star; may be repeated '
                                    'or given a comma-separated list')


def add_retrieve_options(p):
    p.add_argument('--threshold', type=float, default=50, metavar='N',
                   help='chi2/N cutoff for region filtering (default: 50)')
    p.add_argument('--diag-steps', type=int, default=2000, metavar='N',
                   help='Phase 1 diagnostic step count (default: 2000)')
    p.add_argument('--batch-steps', type=int, default=5000, metavar='N',
                   help='Phase 2 step count / batch size (default: 5000)')
    p.add_argument('--max-batches', type=int, default=10, metavar='N',
                   help='max Phase 2 batches in convergence mode (default: 10)')
    p.add_argument('--phase2-mode', choices=['fixed', 'convergence'],
                   default='fixed',
                   help='fixed steps, or batches with a convergence check '
                        'between them (default: fixed)')


def main():
    parser = argparse.ArgumentParser(
        prog='run_campaign.py',
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)

    p = sub.add_parser('full', help='three-phase campaign: Phase A -> B -> C',
                       description='Run the full BIC-optimal campaign '
                                   '(Phase A -> B -> C) over the stars.')
    add_common_options(p)
    add_retrieve_options(p)
    p.add_argument('--phase-a-id', default='fullmag_v1', metavar='ID',
                   help='output-folder suffix for Phase A (default: fullmag_v1)')
    p.add_argument('--phase-c-id', default='bic_optimal_v1', metavar='ID',
                   help='output-folder suffix for Phase C (default: bic_optimal_v1)')
    p.add_argument('--max-B', '--max-b', dest='max_b', type=int, default=10,
                   metavar='KG', help='maximum B of the Phase A grid, kG '
                                      '(default: 10)')
    p.add_argument('--skip-phase-a', action='store_true',
                   help='skip Phase A entirely')
    p.add_argument('--skip-phase-b', action='store_true',
                   help='skip Phase B (BIC scan)')
    p.add_argument('--skip-phase-c', action='store_true',
                   help='skip Phase C')
    p.add_argument('--redo-phase-a', action='store_true',
                   help='re-run Phase A even if its output folder exists')
    p.add_argument('--phase-c-use-filtered-list', action='store_true',
                   help="Phase C reuses Phase A's line_list_filtered.txt "
                        'instead of re-filtering')
    p.add_argument('--list-stars', action='store_true',
                   help='list the stars with their Phase A/B/C completion '
                        'status, then exit')
    p.add_argument('--dry-run', action='store_true',
                   help='print what each phase would do without running anything')
    p.set_defaults(func=cmd_full)

    p = sub.add_parser('retrieve',
                       help='two-phase region-filtered retrieval (former v2 runner)',
                       description='Per star: short diagnostic MCMC -> chi2/N '
                                   'region filter -> full MCMC retrieval.')
    add_common_options(p)
    add_retrieve_options(p)
    p.add_argument('--folder-id', default='filtering_v1', metavar='ID',
                   help='ASAP output folder suffix (default: filtering_v1)')
    p.add_argument('--skip-phase1', action='store_true',
                   help='skip the diagnostic run + filter check')
    p.add_argument('--skip-phase2', action='store_true',
                   help='skip the full MCMC run')
    p.add_argument('--use-filtered-list', action='store_true',
                   help='with --skip-phase1: use an existing '
                        '<star>/line_list_filtered.txt for Phase 2 (stars '
                        'without one fall back to their default line list)')
    p.set_defaults(func=cmd_retrieve)

    p = sub.add_parser('bic-optimal',
                       help='Phase C only: BIC-optimal retrieval from a bic_scan result',
                       description='Per star: read the BIC-optimal component '
                                   'count from a previous run, write the '
                                   'matching magFields/fillFactors, and run '
                                   'the two-phase retrieval.')
    add_common_options(p)
    add_retrieve_options(p)
    p.add_argument('--source-suffix', default='fullmag_v1', metavar='SUFFIX',
                   help='read bic_scan output from output_<star>_<SUFFIX>/ '
                        '(default: fullmag_v1)')
    p.add_argument('--folder-id', default='bic_optimal_v1', metavar='ID',
                   help='output folder suffix (default: bic_optimal_v1)')
    p.add_argument('--skip-diag', dest='skip_phase1', action='store_true',
                   help='skip Phase 1 (diagnostic run + filter check)')
    p.add_argument('--skip-full', dest='skip_phase2', action='store_true',
                   help='skip Phase 2 (full MCMC retrieval)')
    p.add_argument('--use-filtered-list', action='store_true',
                   help="use each star's existing line_list_filtered.txt for "
                        'Phase 2 (implies --skip-diag)')
    p.set_defaults(func=cmd_bic_optimal)

    args = parser.parse_args()
    install_signal_handlers()
    sys.exit(args.func(args))


if __name__ == '__main__':
    main()
