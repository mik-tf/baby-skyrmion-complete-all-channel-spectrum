#!/usr/bin/env python3
"""
Automated outward-decimal containment verification for the charge-1
baby Skyrmion (alpha = 1, gamma = 1, m^2 = 1/2) complete all-channel spectrum.

Asserts using exact rational arithmetic (fractions.Fraction + decimal.Decimal)
that every decimal interval and hex bound printed in:
  - results/cert_O0.txt, results/cert_O2.txt, results/cert_ub.txt (19 rows each)
  - README.md (when present)
  - paper.md Table 1, Table 2 (exact %a hex pairs), and prose/display intervals (when present)
strictly contains its exact IEEE-754 binary64 hex interval (0 inward endpoints),
with exact per-file label Counter matching, exponent support, and --self-test.

Zero bare assert statements; zero temp files.
"""
import argparse
from collections import Counter
from decimal import Decimal, InvalidOperation
from fractions import Fraction
import os
import re
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PKG_DIR = os.path.dirname(SCRIPT_DIR)

NUM_RE = r"[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?"
HEX_LINE_RE = re.compile(
    r"^\s+(.*?)\s+=\s+\[([^\],]+),\s*([^\]]+)\]\s+\(\[([^\],]+),\s*([^\]]+)\],\s*rad=([^\)]+)\)"
)

EXPECTED_CERT_LABELS = Counter(
    [
        "c_*",
        "c_inf",
        "kraw_norm_inf",
        "min_k3_lb",
        "R_0p_L2",
        "R_0p_dyn",
        "R_0m_neg",
        "R_0m_L2",
        "R_0m_dyn",
        "min_eig_k2",
        "min_eig_k3",
        "k1_L2_m1e4_ev",
        "k1_L2_p1e4_ev",
        "k1_L2_half_ev",
        "k1_dyn_m1e4_ev",
        "k1_dyn_p1e4_ev",
        "E_lo_dipole",
        "k1_dyn_Elo_ev",
        "E_hi_dipole",
        "k1_dyn_Ehi_ev",
        "k1_dyn_half_ev",
        "binding_lb",
    ]
)

README_EXPECTED = Counter(
    [
        "c_*",
        "c_inf",
        "k1_dyn_Elo_ev",
        "k1_dyn_Ehi_ev",
        "binding_lb",
    ]
)

PAPER_SYMBOL_MAP = {
    "$c_*$": "c_*",
    r"$c_\infty$": "c_inf",
    r"$\|I - Y J(X)\|_\infty$": "kraw_norm_inf",
    r"$\lambda_{\min,\mathrm{lb}}(B(\cdot; 3))$": "min_k3_lb",
    r"$R_{0+}^{L^2}$": "R_0p_L2",
    r"$R_{0+}^{\mathrm{dyn}}$": "R_0p_dyn",
    r"$R_{0-}^{(-0.01)}$": "R_0m_neg",
    r"$R_{0-}^{L^2}$": "R_0m_L2",
    r"$R_{0-}^{\mathrm{dyn}}$": "R_0m_dyn",
    r"$\lambda_{\min}(M_{2}^{\mathrm{dyn}})$": "min_eig_k2",
    r"$\lambda_{\min}(M_{3}^{\mathrm{dyn}})$": "min_eig_k3",
    r"$\mu_{\min}(S_1^{L^2}(-10^{-4}))$": "k1_L2_m1e4_ev",
    r"$\mu_{\min}(S_1^{L^2}(+10^{-4}))$": "k1_L2_p1e4_ev",
    r"$\mu_{\min}(S_1^{L^2}(1/2))$": "k1_L2_half_ev",
    r"$\mu_{\min}(S_1^{\mathrm{dyn}}(-10^{-4}))$": "k1_dyn_m1e4_ev",
    r"$\mu_{\min}(S_1^{\mathrm{dyn}}(+10^{-4}))$": "k1_dyn_p1e4_ev",
    r"$E_-$": "E_lo_dipole",
    r"$\mu_{\min}(S_1^{\mathrm{dyn}}(E_-))$": "k1_dyn_Elo_ev",
    r"$E_+$": "E_hi_dipole",
    r"$\mu_{\min}(S_1^{\mathrm{dyn}}(E_+))$": "k1_dyn_Ehi_ev",
    r"$\mu_{\min}(S_1^{\mathrm{dyn}}(1/2))$": "k1_dyn_half_ev",
    r"$1/2 - E_+$": "binding_lb",
}

EXPECTED_PAPER_T1 = Counter(EXPECTED_CERT_LABELS)
EXPECTED_PAPER_T2 = Counter(EXPECTED_CERT_LABELS)

EXPECTED_PAPER_PROSE = Counter(
    {
        "c_*": 2,
        "c_inf": 2,
    }
)

PAPER_PROSE_LHS_MAP = [
    (r"c_\*", "c_*"),
    (r"c_\\infty", "c_inf"),
]


def hex_to_fraction(hex_str):
    return Fraction(float.fromhex(hex_str.strip()))


def _normalize_tex_num(raw):
    s = raw.strip().replace(r"\,", "").replace(" ", "")
    s = re.sub(r"\\mathrm\{e\}\{(-?\d+)\}", r"e\1", s)
    s = re.sub(r"\\times10\^\{(-?\d+)\}", r"e\1", s)
    return s


def check_containment(label, dec_lo, dec_hi, hex_lo, hex_hi, errors):
    try:
        q_dec_lo = Fraction(Decimal(dec_lo.strip()))
        q_dec_hi = Fraction(Decimal(dec_hi.strip()))
    except (InvalidOperation, ValueError) as exc:
        errors.append(f"UNPARSEABLE DECIMAL in {label}: [{dec_lo!r}, {dec_hi!r}] ({exc})")
        return
    q_hex_lo = hex_to_fraction(hex_lo)
    q_hex_hi = hex_to_fraction(hex_hi)
    if q_dec_lo > q_hex_lo:
        errors.append(
            f"INWARD LOWER ENDPOINT in {label}: dec_lo={dec_lo} > hex_lo={hex_lo} ({float(q_hex_lo):.19g})"
        )
    if q_dec_hi < q_hex_hi:
        errors.append(
            f"INWARD UPPER ENDPOINT in {label}: dec_hi={dec_hi} < hex_hi={hex_hi} ({float(q_hex_hi):.19g})"
        )


def _parse_cert_text(text):
    rows = []
    for line in text.splitlines():
        m = HEX_LINE_RE.match(line)
        if m:
            rows.append(
                {
                    "name": m.group(1).strip(),
                    "dec_lo": m.group(2).strip(),
                    "dec_hi": m.group(3).strip(),
                    "hex_lo": m.group(4).strip(),
                    "hex_hi": m.group(5).strip(),
                    "rad": m.group(6).strip(),
                }
            )
    return rows


def check_cert_outputs(errors, cert_overrides=None):
    ref_rows = None
    checked = 0
    for fn in ("cert_O0.txt", "cert_O2.txt", "cert_ub.txt"):
        if cert_overrides is not None and fn in cert_overrides:
            text = cert_overrides[fn]
        else:
            p = os.path.join(PKG_DIR, "results", fn)
            if not os.path.exists(p):
                errors.append(f"Missing certificate file: {p}")
                continue
            with open(p, "r", encoding="utf-8") as fh:
                text = fh.read()
        rows = _parse_cert_text(text)
        if len(rows) != len(EXPECTED_CERT_LABELS):
            errors.append(
                f"Expected exactly {len(EXPECTED_CERT_LABELS)} interval rows in results/{fn}, got {len(rows)}"
            )
        label_counts = Counter(r["name"] for r in rows)
        if label_counts != EXPECTED_CERT_LABELS:
            missing = sorted(set(EXPECTED_CERT_LABELS) - set(label_counts))
            extra = sorted(set(label_counts) - set(EXPECTED_CERT_LABELS))
            dups = sorted(k for k, v in label_counts.items() if v != 1)
            errors.append(
                f"Certificate label mismatch in results/{fn}: "
                f"missing={missing}, extra={extra}, non_unit_counts={dups}"
            )
            continue
        for r in rows:
            check_containment(
                f"results/{fn}:{r['name']}",
                r["dec_lo"],
                r["dec_hi"],
                r["hex_lo"],
                r["hex_hi"],
                errors,
            )
            checked += 1
        if fn == "cert_O2.txt":
            ref_rows = {r["name"]: r for r in rows}
    return ref_rows, checked


def check_readme_md(hex_map, errors, text_override=None):
    if text_override is not None:
        text = text_override
    else:
        p = os.path.join(PKG_DIR, "README.md")
        if not os.path.exists(p):
            return 0
        with open(p, "r", encoding="utf-8") as fh:
            text = fh.read()

    line_re = re.compile(r"`([^`]+?)\s+(?:in|=)\s+\[([^\],]+),\s*([^\]]+)\]`")
    seen = Counter()
    checked = 0
    for m in line_re.finditer(text):
        key = m.group(1).strip()
        dec_lo = m.group(2).strip()
        dec_hi = m.group(3).strip()
        if key not in hex_map:
            errors.append(f"Unknown interval label in README.md: {key!r}")
            continue
        if not re.fullmatch(NUM_RE, dec_lo) or not re.fullmatch(NUM_RE, dec_hi):
            errors.append(f"unparseable decimal interval in README.md for {key}: [{dec_lo!r}, {dec_hi!r}]")
            continue
        seen[key] += 1
        check_containment(
            f"README.md:{key}",
            dec_lo,
            dec_hi,
            hex_map[key]["hex_lo"],
            hex_map[key]["hex_hi"],
            errors,
        )
        checked += 1

    if seen != README_EXPECTED:
        errors.append(
            f"Label count mismatch in README.md: seen={dict(seen)} != expected={dict(README_EXPECTED)}"
        )
    return checked


def check_paper_md(hex_map, errors, text_override=None):
    if text_override is not None:
        text = text_override
    else:
        p = os.path.join(PKG_DIR, "paper.md")
        if not os.path.exists(p):
            return 0
        with open(p, "r", encoding="utf-8") as fh:
            text = fh.read()

    checked = 0
    t1_seen = Counter()
    t2_seen = Counter()
    prose_seen = Counter()

    t1_re = re.compile(r"^\|\s*((?:\\.|[^|])+?)\s*\|\s*\$\[([^\],]+),\\,\s*([^\]]+)\]\$\s*\|")
    t2_re = re.compile(r"^\|\s*((?:\\.|[^|])+?)\s*\|\s*`([^`]+)`\s*\|\s*`([^`]+)`\s*\|")

    for lineno, line in enumerate(text.splitlines(), 1):
        m1 = t1_re.match(line)
        if m1:
            sym = m1.group(1).strip()
            key = PAPER_SYMBOL_MAP.get(sym)
            if key is None:
                errors.append(f"paper.md:{lineno}: unknown Table 1 symbol {sym!r}")
                continue
            dec_lo = _normalize_tex_num(m1.group(2))
            dec_hi = _normalize_tex_num(m1.group(3))
            if not re.fullmatch(NUM_RE, dec_lo) or not re.fullmatch(NUM_RE, dec_hi):
                errors.append(f"unparseable decimal interval in paper.md:{lineno} ({key}): [{dec_lo!r}, {dec_hi!r}]")
                continue
            t1_seen[key] += 1
            check_containment(
                f"paper.md:T1:{key}",
                dec_lo,
                dec_hi,
                hex_map[key]["hex_lo"],
                hex_map[key]["hex_hi"],
                errors,
            )
            checked += 1
            continue

        m2 = t2_re.match(line)
        if m2:
            sym = m2.group(1).strip()
            key = PAPER_SYMBOL_MAP.get(sym)
            if key is None:
                errors.append(f"paper.md:{lineno}: unknown Table 2 symbol {sym!r}")
                continue
            hx_lo = m2.group(2).strip()
            hx_hi = m2.group(3).strip()
            t2_seen[key] += 1
            if hx_lo != hex_map[key]["hex_lo"] or hx_hi != hex_map[key]["hex_hi"]:
                errors.append(
                    f"paper.md:{lineno}: Table 2 hex mismatch for {key}: "
                    f"[{hx_lo}, {hx_hi}] != [{hex_map[key]['hex_lo']}, {hex_map[key]['hex_hi']}]"
                )
            checked += 1

    prose_re = re.compile(
        r"([^\s$|][^$\n]{0,80}?)\s*(?:&?\\in|\$?\s*\bin)\s*\$?\[([^\],\]\n]+),\\,\s*([^\]]+)\]"
    )
    for m in prose_re.finditer(text):
        lhs = m.group(1).strip()
        raw_lo = m.group(2).strip()
        raw_hi = m.group(3).strip()
        dec_lo = _normalize_tex_num(raw_lo)
        dec_hi = _normalize_tex_num(raw_hi)
        if not re.fullmatch(NUM_RE, dec_lo) or not re.fullmatch(NUM_RE, dec_hi):
            continue
        matched_key = None
        for pat, kname in PAPER_PROSE_LHS_MAP:
            if re.search(pat + r"\s*$", lhs):
                matched_key = kname
                break
        if matched_key is None:
            continue
        prose_seen[matched_key] += 1
        check_containment(
            f"paper.md:prose:{matched_key}",
            dec_lo,
            dec_hi,
            hex_map[matched_key]["hex_lo"],
            hex_map[matched_key]["hex_hi"],
            errors,
        )
        checked += 1

    if t1_seen != EXPECTED_PAPER_T1:
        errors.append(f"paper.md Table 1 label mismatch: seen={dict(t1_seen)} != expected={dict(EXPECTED_PAPER_T1)}")
    if t2_seen != EXPECTED_PAPER_T2:
        errors.append(f"paper.md Table 2 label mismatch: seen={dict(t2_seen)} != expected={dict(EXPECTED_PAPER_T2)}")
    if prose_seen != EXPECTED_PAPER_PROSE:
        errors.append(f"paper.md prose interval mismatch: seen={dict(prose_seen)} != expected={dict(EXPECTED_PAPER_PROSE)}")

    return checked


def check_intro_md(hex_map, errors, text_override=None):
    if text_override is not None:
        text = text_override
    else:
        p = os.path.join(PKG_DIR, "intro", "intro.md")
        if not os.path.exists(p):
            return 0
        with open(p, "r", encoding="utf-8") as fh:
            text = fh.read()

    checked = 0
    # Verify any explicit dipole enclosure [lo, hi] in intro/intro.md contains [E_lo_dipole, E_hi_dipole]
    band_re = re.compile(r"\\omega_\{1,1\}\^2\s*\\in\s*\[([^\],]+),\s*([^\]]+)\]")
    seen = 0
    for m in band_re.finditer(text):
        dec_lo = _normalize_tex_num(m.group(1))
        dec_hi = _normalize_tex_num(m.group(2))
        if not re.fullmatch(NUM_RE, dec_lo) or not re.fullmatch(NUM_RE, dec_hi):
            errors.append(f"unparseable dipole interval in intro/intro.md: [{dec_lo!r}, {dec_hi!r}]")
            continue
        seen += 1
        check_containment(
            "intro/intro.md:dipole_band",
            dec_lo,
            dec_hi,
            hex_map["E_lo_dipole"]["hex_lo"],
            hex_map["E_hi_dipole"]["hex_hi"],
            errors,
        )
        checked += 1
    if seen < 1:
        errors.append("intro/intro.md missing expected omega_{1,1}^2 in [E_-, E_+] enclosure")
    return checked


def run_self_test(hex_map):
    # 1. Exponent parsing + inward scientific-notation mutation on cert_O2.txt
    cert_p = os.path.join(PKG_DIR, "results", "cert_O2.txt")
    cert_txt = open(cert_p, "r", encoding="utf-8").read()
    r_elo = hex_map["k1_dyn_Elo_ev"]
    q_hex_lo = hex_to_fraction(r_elo["hex_lo"])
    inward_sci = f"{float(q_hex_lo) * 1.001:.15e}"
    mutated_sci = cert_txt.replace(r_elo["dec_lo"], inward_sci, 1)
    sci_errors = []
    check_cert_outputs(sci_errors, cert_overrides={"cert_O2.txt": mutated_sci})
    if not any("INWARD LOWER ENDPOINT" in e and "k1_dyn_Elo_ev" in e for e in sci_errors):
        sys.stderr.write(f"SELF-TEST FAILED: scientific inward mutation uncaught: {sci_errors}\n")
        return 1

    # 2. Unparseable decimal interval mutation
    mutated_bad = cert_txt.replace(hex_map["c_*"]["dec_lo"], "1.414498_BAD", 1)
    bad_errors = []
    check_cert_outputs(bad_errors, cert_overrides={"cert_O2.txt": mutated_bad})
    if not any("UNPARSEABLE DECIMAL" in e for e in bad_errors):
        sys.stderr.write(f"SELF-TEST FAILED: unparseable mutation uncaught: {bad_errors}\n")
        return 1

    # 3. Duplicate label replacing another label across all 3 cert outputs
    mutated_certs = {}
    for fn in ("cert_O0.txt", "cert_O2.txt", "cert_ub.txt"):
        lines = open(os.path.join(PKG_DIR, "results", fn), "r", encoding="utf-8").read().splitlines(keepends=True)
        c_lines = [ln for ln in lines if ln.lstrip().startswith("c_* ")]
        ci_idx = [i for i, ln in enumerate(lines) if ln.lstrip().startswith("c_inf ")]
        if len(c_lines) != 1 or len(ci_idx) != 1:
            sys.stderr.write(f"SELF-TEST SETUP ERROR: unexpected c_*/c_inf rows in {fn}\n")
            return 1
        lines[ci_idx[0]] = c_lines[0]
        mutated_certs[fn] = "".join(lines)
    dup_errors = []
    dup_ref, _ = check_cert_outputs(dup_errors, cert_overrides=mutated_certs)
    if dup_ref is not None or len(dup_errors) != 3 or not all(
        "Certificate label mismatch" in e and "c_inf" in e for e in dup_errors
    ):
        sys.stderr.write(f"SELF-TEST FAILED: duplicate c_*/missing c_inf uncaught: {dup_errors}\n")
        return 1

    # 4. Tex exponent normalization check (1.23 \times 10^{-6} / 1.23\mathrm{e}{-6})
    if _normalize_tex_num(r"5.839469 \times 10^{-6}") != "5.839469e-6":
        sys.stderr.write("SELF-TEST FAILED: TeX exponent normalization mismatch\n")
        return 1

    # 5. If paper.md exists, test inward Table 1 + Table 2 hex mutation
    paper_path = os.path.join(PKG_DIR, "paper.md")
    if os.path.exists(paper_path):
        paper_text = open(paper_path, "r", encoding="utf-8").read()
        mutated_paper = paper_text.replace(hex_map["c_*"]["dec_lo"], "1.4144982636120000", 1)
        mutated_paper = mutated_paper.replace(f"`{hex_map['c_*']['hex_lo']}`", "`0x1.6a1c8ee674a98p+0`", 1)
        p_errors = []
        check_paper_md(hex_map, p_errors, text_override=mutated_paper)
        if not (
            any("INWARD LOWER ENDPOINT" in e and "paper.md" in e for e in p_errors)
            and any("Table 2 hex mismatch" in e for e in p_errors)
        ):
            sys.stderr.write(f"SELF-TEST FAILED: paper.md inward/hex mutation uncaught: {p_errors}\n")
            return 1

    print(
        "OUTWARD DECIMAL SELF-TEST PASS: caught inward scientific mutation "
        f"({inward_sci}), unparseable interval, duplicate-c_*/missing-c_inf across 3 certs, "
        "and TeX exponent normalization"
    )
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="Verify outward-decimal containment and exact per-file counts.")
    ap.add_argument("--self-test", action="store_true", help="Run in-memory adversarial mutation tests.")
    ap.add_argument("--require-docs", action="store_true", help="Require README.md and paper.md to exist.")
    args = ap.parse_args(argv)

    errors = []
    hex_map, c_count = check_cert_outputs(errors)
    if hex_map is None:
        for e in errors:
            sys.stderr.write(f"ERROR: {e}\n")
        return 1

    if args.require_docs:
        for doc in ("README.md", "paper.md", os.path.join("intro", "intro.md")):
            if not os.path.exists(os.path.join(PKG_DIR, doc)):
                errors.append(f"Missing required document: {doc}")

    r_count = check_readme_md(hex_map, errors)
    p_count = check_paper_md(hex_map, errors)
    i_count = check_intro_md(hex_map, errors)

    if errors:
        for e in errors:
            sys.stderr.write(f"ERROR: {e}\n")
        sys.stderr.write(f"OUTWARD DECIMAL CHECK FAILED ({len(errors)} inward/mismatch error(s))\n")
        return 1

    total = c_count + r_count + p_count + i_count
    print(
        f"OUTWARD DECIMAL CONTAINMENT PASS: {total} decimal/hex entries verified "
        f"(results={c_count}, README.md={r_count}, paper.md={p_count}, intro.md={i_count}; 0 inward endpoints)"
    )

    if args.self_test:
        return run_self_test(hex_map)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
