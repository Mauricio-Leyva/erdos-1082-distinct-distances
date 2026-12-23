"""Run all independent verification scripts (stdlib only).

This does not rerun the Rust searches; it verifies the saved witnesses and
audits the lower-bound algebra.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def run(script, args=()):
    print("\n" + "=" * 70)
    print("RUN", script, *args)
    print("=" * 70)
    r = subprocess.run([sys.executable, os.path.join(HERE, script), *args], cwd=HERE)
    if r.returncode != 0:
        raise SystemExit(f"FAILED: {script}")


if __name__ == "__main__":
    run("verify_constructions_exact.py")
    run("extendability_test.py")
    run("verify_hull_n18.py")
    run("stability_audit.py")
    run("ldc_attack_checks.py")
    run("priority1_ldc_check.py")
    run("priority2_audit.py")
    run("verify_lattice.py")
    run("lower_bound_audit.py")
    run("verify_orbits.py")
    run("verify_central.py")
    run("verify_threefold.py")
    run("verify_n18_general.py")
    run("verify_n20_25.py")
    run("verify_rich_circle.py")
    run("verify_exchange.py")
    run("verify_rings.py")
    run("verify_weighted.py")
    run("verify_single_point.py")
    # Independent Python optimality cross-check on standard/selected palettes
    run("verify_lattice_opt.py", ("tri",))
    run("verify_lattice_opt.py", ("square",))
    print("\nALL PYTHON CHECKS COMPLETED")
