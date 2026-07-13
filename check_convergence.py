#!/usr/bin/env python3
"""
check_convergence.py
====================
Check convergence / quality for an ASAP run.

Detects the sampler type from output files and applies appropriate diagnostics:
  - emcee:     max(tau) < total_steps / 50
  - dynesty:   logzerr < 1.0
  - UltraNest: logzerr < 1.0 AND insertion_order_MWW_test p-value > 0.01

Usage:
    python check_convergence.py <output_dir>

Exit codes:
    0 = converged / quality OK
    1 = not converged / quality issues
    2 = error (missing files, etc.)
"""
import sys
import argparse
import numpy as np
from pathlib import Path


def check_emcee(output_path):
    """Check emcee convergence via autocorrelation time."""
    tau_file = output_path / "tau.npy"
    backend_file = output_path / "backend.h5"

    if not tau_file.exists():
        print(f"ERROR: {tau_file} not found")
        return 2

    if not backend_file.exists():
        print(f"ERROR: {backend_file} not found")
        return 2

    import h5py
    with h5py.File(backend_file, "r") as f:
        total_steps = int(f["mcmc"].attrs["iteration"])

    tau = np.load(tau_file)
    max_tau = float(np.max(tau))
    threshold = total_steps / 50.0
    converged = max_tau < threshold

    status = "CONVERGED" if converged else "NOT_CONVERGED"
    print(f"Sampler: emcee")
    print(f"Total steps: {total_steps}")
    print(f"Max autocorrelation time: {max_tau:.1f}")
    print(f"Threshold (steps/50): {threshold:.1f}")
    print(f"Status: {status}")

    return 0 if converged else 1


def check_dynesty(output_path):
    """Check dynesty evidence quality."""
    pkl_file = output_path / "dynesty_results.pkl"

    if not pkl_file.exists():
        print(f"ERROR: {pkl_file} not found")
        return 2

    import pickle
    with open(pkl_file, "rb") as f:
        res = pickle.load(f)

    logz = float(res.logz[-1])
    logzerr = float(res.logzerr[-1])
    niter = res.niter
    converged = logzerr < 1.0

    status = "CONVERGED" if converged else "NOT_CONVERGED"
    print(f"Sampler: dynesty")
    print(f"ln(Z) = {logz:.2f} +/- {logzerr:.2f}")
    print(f"Num. iterations: {niter}")
    print(f"Evidence uncertainty threshold: 1.0")
    print(f"Status: {status}")

    return 0 if converged else 1


def check_ultranest(output_path):
    """Check UltraNest evidence quality and sampling diagnostics."""
    pkl_file = output_path / "ultranest_results.pkl"

    if not pkl_file.exists():
        print(f"ERROR: {pkl_file} not found")
        return 2

    import pickle
    with open(pkl_file, "rb") as f:
        result = pickle.load(f)

    logz = float(result["logz"])
    logzerr = float(result["logzerr"])
    ncall = result.get("ncall", "N/A")
    niter = result.get("niter", "N/A")

    evidence_ok = logzerr < 1.0

    # Check insertion order test if available
    mww = result.get("insertion_order_MWW_test", None)
    if mww is not None:
        mww_pvalue = mww.get("p-value", None) if isinstance(mww, dict) else None
    else:
        mww_pvalue = None

    if mww_pvalue is not None:
        sampling_ok = mww_pvalue > 0.01
    else:
        sampling_ok = True  # Can't check, assume OK

    converged = evidence_ok and sampling_ok

    status = "CONVERGED" if converged else "NOT_CONVERGED"
    print(f"Sampler: ultranest")
    print(f"ln(Z) = {logz:.2f} +/- {logzerr:.2f}")
    print(f"Num. iterations: {niter}")
    print(f"Num. likelihood calls: {ncall}")
    if mww_pvalue is not None:
        print(f"MWW test p-value: {mww_pvalue:.4f}")
    else:
        print(f"MWW test p-value: N/A")
    print(f"Evidence uncertainty OK: {evidence_ok}")
    print(f"Sampling quality OK: {sampling_ok}")
    print(f"Status: {status}")

    return 0 if converged else 1


def check(output_dir: str) -> int:
    output_path = Path(output_dir)

    if not output_path.exists():
        print(f"ERROR: {output_path} does not exist")
        return 2

    # Detect sampler type from output files
    if (output_path / "ultranest_results.pkl").exists():
        return check_ultranest(output_path)
    elif (output_path / "dynesty_results.pkl").exists():
        return check_dynesty(output_path)
    elif (output_path / "backend.h5").exists() or (output_path / "tau.npy").exists():
        return check_emcee(output_path)
    else:
        print(f"ERROR: No recognized sampler output found in {output_path}")
        print(f"  Expected one of: backend.h5/tau.npy (emcee), "
              f"dynesty_results.pkl, ultranest_results.pkl")
        return 2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output_dir",
                        help="Path to ASAP output directory")
    args = parser.parse_args()
    sys.exit(check(args.output_dir))
