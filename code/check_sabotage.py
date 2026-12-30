#!/usr/bin/env python3
"""
MT-424 paired sabotage verifier for the charge-1 baby Skyrmion certifier.
Asserts both a passing unsabotaged control run (--cert) and 8/8 single-target
sabotaged mutant rejections (--sabotage). Zero bare assert statements.
"""
import os
import re
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PKG_DIR = os.path.dirname(SCRIPT_DIR)
CERT_BIN = os.path.join(SCRIPT_DIR, "cert_O2")
SAB_OUT = os.path.join(PKG_DIR, "results", "sabotage_O2.txt")

EXPECTED_TAGS = [f"[S{i}]" for i in range(1, 9)]


def verify_sabotage_output(text):
    tags = []
    for line in text.splitlines():
        m = re.match(r"^(\[S\d+\])\s+CTRL=(\S+)\s+SAB=(\S+)\s+", line.strip())
        if m:
            tag, ctrl, sab = m.group(1), m.group(2), m.group(3)
            if ctrl != "PASS" or sab != "REJECTED":
                raise RuntimeError(f"Sabotage line failed control/mutant check: {line}")
            tags.append(tag)
    if tags != EXPECTED_TAGS:
        raise RuntimeError(f"Expected sabotage tags {EXPECTED_TAGS}, got {tags}")
    if "SABOTAGE SUITE PASS: 8/8 single-target rejections (mask=0xff)" not in text:
        raise RuntimeError("Missing final SABOTAGE SUITE PASS summary line")
    return len(tags)


def main():
    if not os.path.isfile(CERT_BIN):
        raise RuntimeError(f"Missing C99 certifier binary: {CERT_BIN}")

    # 1. Passing unsabotaged control run
    ctrl_res = subprocess.run([CERT_BIN, "--cert"], capture_output=True, text=True, check=True)
    if "CONCLUSION: ALL-CHANNEL SPECTRUM (MORSE=0, KER=3, UNIQUE DIPOLE DOUBLET) CERTIFIED (g_bad=0)" not in ctrl_res.stdout:
        raise RuntimeError("Unsabotaged control run did not emit expected CONCLUSION line")

    # 2. Failing sabotaged mutants run (all 8 paired tests)
    sab_res = subprocess.run([CERT_BIN, "--sabotage"], capture_output=True, text=True, check=True)
    n_tags = verify_sabotage_output(sab_res.stdout)

    # 3. Verify archived results/sabotage_O2.txt matches live sabotage output
    if os.path.isfile(SAB_OUT):
        archived = open(SAB_OUT, "r", encoding="utf-8").read()
        if archived != sab_res.stdout:
            raise RuntimeError("Archived results/sabotage_O2.txt differs from live --sabotage output")

    print(f"PAIRED SABOTAGE CHECK PASS: control PASS, {n_tags}/8 single-target mutants REJECTED (mask=0xff)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
