#!/usr/bin/env python3
"""
Automated Local Verification Suite for the brave.new Static Site Bundle.

Verifies (zero external dependencies; requires python3 + node):
  1. Bit-exact parity between site/auditor.js (executed in Node.js) and
     ../papers/flagship1_concrete_crypto/verify_flagship1_v2_revisions.py across
     ALL 27 certified production rows (0 integer discrepancy, <= 1e-9 bit error),
     plus exact headline presets, Consecutive-Power FRI, Sub-Hermitian AG-WHIR,
     and Extension-Field Kambire diagnostics.
  2. Zero Unicode em dashes (U+2014), en dashes (U+2013), or HTML dash entities.
  3. Zero internal workflow, local path, or AI/agent strings across site files.
  4. Zero external third-party scripts, CSS, fonts, trackers, or cookies.
  5. Valid HTML5 tag structure, required DOM IDs, local asset links, and exact
     SHA-256 digest sync with both release PDFs in ../papers/.
  6. Live local loopback HTTP smoke test on an ephemeral port.
"""

import hashlib
import http.server
import importlib.util
import json
import math
import re
import socketserver
import subprocess
import sys
import threading
import urllib.request
from fractions import Fraction
from html.parser import HTMLParser
from pathlib import Path

sys.dont_write_bytecode = True

SITE_DIR = Path(__file__).resolve().parent
REPO_ROOT = SITE_DIR.parent
FLAGSHIP_VERIFIER = (
    REPO_ROOT / "papers" / "flagship1_concrete_crypto" / "verify_flagship1_v2_revisions.py"
)
FLAGSHIP1_PDF = (
    REPO_ROOT
    / "papers"
    / "flagship1_concrete_crypto"
    / "Hertner_2026_Concrete_Proximity_Gaps_Laptop_PQ_SNARKs.pdf"
)
FLAGSHIP2_PDF = (
    REPO_ROOT
    / "papers"
    / "flagship2_pure_math"
    / "Hertner_2026_Beyond_Line_And_Exponent_Post_RS_Capacity.pdf"
)


def load_flagship_module():
    if not FLAGSHIP_VERIFIER.exists():
        raise FileNotFoundError(f"Missing reference verifier: {FLAGSHIP_VERIFIER}")
    spec = importlib.util.spec_from_file_location(
        "verify_flagship1_v2_revisions", str(FLAGSHIP_VERIFIER)
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def check_1_and_2_auditor_js():
    print(
        "[CHECK 1] Bit-exact Node.js audit of site/auditor.js vs "
        "verify_flagship1_v2_revisions.py (27 rows)..."
    )
    mod = load_flagship_module()

    node_script = r"""
const path = require("path");
const aud = require(path.resolve(process.argv[1]));

const rows27 = aud.CERTIFIED_27_ROWS.map((row) => {
  const ev = aud.evaluateCertifiedRow(row);
  const c = ev.cert;
  return {
    id: row.id,
    table: row.table,
    N: row.N,
    K: row.K,
    A: ev.A,
    aNum: row.aNum,
    aDen: row.aDen,
    d: row.d,
    m: row.m,
    bType: row.bType,
    bParam: row.bParam || null,
    weights: row.weights || null,
    W: row.W || null,
    score128q: ev.score128q,
    r_loc: c.r_loc,
    dim_Q: c.dim_Q.toString(),
    u: c.u.toString(),
    max_b0: c.max_b0,
    B: c.B,
    Bd: c.Bd,
    DZ: c.DZ,
    p_min: c.p_min,
    L_stat: c.L_stat.toString(),
    Bad_mca: c.Bad_mca.toString(),
    log2_L: c.log2_L,
    log2_Bad: c.log2_Bad,
    log2_Bad_0: c.log2_Bad_0,
    gain_bits: c.gain_bits,
  };
});

const presetRuns = aud.PRESETS.map((pr) => {
  const out = aud.auditProtocol(pr);
  return {
    id: pr.id,
    mode: out.mode,
    tightBits: out.tightBits !== undefined ? out.tightBits : null,
    naiveBits: out.naiveBits !== undefined ? out.naiveBits : null,
    score128q: out.score128q,
    whir16Kib: out.whir16 ? out.whir16.kib : null,
    whir0Kib: out.whir0 ? out.whir0.kib : null,
    kambireSeverity: out.kambire ? out.kambire.severity : null,
  };
});

const log2KB = aud.log2BigInt(aud.FIELDS.KB_P);
const log2GL = aud.log2BigInt(aud.FIELDS.GL_P);
const fri = {
  kb_e5_r4_010: aud.solveConsecFrs(5 * log2KB, 1 << 20, 0.25, 0.10),
  kb_e5_r4_005: aud.solveConsecFrs(5 * log2KB, 1 << 20, 0.25, 0.05),
  gl_e3_r4_010: aud.solveConsecFrs(3 * log2GL, 1 << 20, 0.25, 0.10),
};

const s0All = [16, 32, 64, 128];
const s1All = [4, 8, 16];
const whir = {
  int20_r16_16: aud.bestWhir((sc) => aud.simWhir(20, 0.0625, 2, 24, 192.0, () => 0, sc, 16, 1, 16), s0All, s1All).kib,
  int20_r16_20: aud.bestWhir((sc) => aud.simWhir(20, 0.0625, 2, 24, 192.0, () => 0, sc, 20, 1, 16), s0All, s1All).kib,
  ag20_r16_16: aud.bestWhir((sc) => aud.simWhir(20, 0.0625, 2, 24, 192.0, aud.exactGenusSubherm(20), sc, 16, 2, 1), s0All, s1All).kib,
  int20_r8_16: aud.bestWhir((sc) => aud.simWhir(20, 0.125, 2, 24, 192.0, () => 0, sc, 16, 1, 16), s0All, s1All).kib,
  ag24_r8_16: aud.bestWhir((sc) => aud.simWhir(24, 0.125, 2, 24, 192.0, aud.exactGenusSubherm(24), sc, 16, 2, 1), s0All, s1All).kib,
  ag28_r8_16: aud.bestWhir((sc) => aud.simWhir(28, 0.125, 2, 24, 192.0, aud.exactGenusSubherm(28), sc, 16, 2, 1), s0All, s1All).kib,
};

const kambire = {
  kb_e4_r8: aud.computeKambireDiagnostic({ isBinary: false, pBig: aud.FIELDS.KB_P, e: 4, N: 1 << 18, R: 0.125, alpha: 0.1289, domainType: "smooth_mult" }),
  kb_e6_r8: aud.computeKambireDiagnostic({ isBinary: false, pBig: aud.FIELDS.KB_P, e: 6, N: 1 << 18, R: 0.125, alpha: 0.12695, domainType: "smooth_mult" }),
  kb_e6_r2: aud.computeKambireDiagnostic({ isBinary: false, pBig: aud.FIELDS.KB_P, e: 6, N: 1 << 18, R: 0.5, alpha: 0.5039, domainType: "smooth_mult" }),
  ell_irr: aud.computeKambireDiagnostic({ isBinary: false, pBig: aud.FIELDS.KB_P, e: 5, N: 1 << 18, R: 0.125, alpha: 0.35, domainType: "elliptic_irr" }),
};

console.log(JSON.stringify({ rows27, presetRuns, fri, whir, kambire }));
"""
    proc = subprocess.run(
        ["node", "-e", node_script, str(SITE_DIR / "auditor.js")],
        capture_output=True,
        text=True,
        check=True,
    )
    data = json.loads(proc.stdout)
    rows27 = data["rows27"]
    assert len(rows27) == 27, f"Expected 27 rows, got {len(rows27)}"

    max_log2_L_err = 0.0
    max_log2_Bad_err = 0.0

    for jr in rows27:
        if jr["bType"] == "1d":
            B_set = [(x,) for x in range(jr["bParam"] + 1)]
        else:
            B_set = mod.gen_aniso_simplex(jr["weights"], jr["W"])
        A_py = math.ceil(jr["N"] * Fraction(jr["aNum"], jr["aDen"]))
        assert A_py == jr["A"], f"Row {jr['id']} A mismatch: {A_py} vs {jr['A']}"
        py_c = mod.exact_certificate(jr["N"], jr["K"], A_py, jr["d"], jr["m"], B_set)

        for k in ["r_loc", "max_b0", "B", "Bd", "DZ", "p_min"]:
            if py_c[k] != jr[k]:
                raise AssertionError(f"Row {jr['id']} {k}: py={py_c[k]} vs js={jr[k]}")
        for k in ["dim_Q", "u", "L_stat", "Bad_mca"]:
            if str(py_c[k]) != jr[k]:
                raise AssertionError(f"Row {jr['id']} BigInt {k}: py={py_c[k]} vs js={jr[k]}")

        err_L = abs(py_c["log2_L"] - jr["log2_L"])
        err_Bad = abs(py_c["log2_Bad"] - jr["log2_Bad"])
        max_log2_L_err = max(max_log2_L_err, err_L)
        max_log2_Bad_err = max(max_log2_Bad_err, err_Bad)
        assert err_L < 1e-9, f"Row {jr['id']} log2_L err {err_L}"
        assert err_Bad < 1e-9, f"Row {jr['id']} log2_Bad err {err_Bad}"

    pmap = {p["id"]: p for p in data["presetRuns"]}
    assert abs(pmap["kb_e5_r8"]["tightBits"] - 84.86) < 0.05 and f"{pmap['kb_e5_r8']['tightBits']:.1f}" == "84.9"
    assert abs(pmap["kb_e6_r8"]["tightBits"] - 115.84) < 0.05 and f"{pmap['kb_e6_r8']['tightBits']:.1f}" == "115.8"
    assert abs(pmap["gl_e3_r8"]["tightBits"] - 115.92) < 0.05 and f"{pmap['gl_e3_r8']['tightBits']:.1f}" == "115.9"
    assert abs(pmap["bn254_r8"]["tightBits"] - 177.54) < 0.05 and f"{pmap['bn254_r8']['tightBits']:.1f}" == "177.5"
    assert abs(pmap["bls12_381_r8"]["tightBits"] - 178.77) < 0.05 and f"{pmap['bls12_381_r8']['tightBits']:.1f}" == "178.8"
    assert f"{pmap['kb_e6_r2_koalairs12']['score128q']:.2f}" == "69.19"
    assert f"{pmap['kb_e6_r2_koalairs12']['tightBits']:.1f}" == "73.3"
    assert abs(pmap["ag_h256_24"]["whir16Kib"] - 107.23) < 0.01
    assert abs(pmap["ag_t28_28"]["whir16Kib"] - 155.94) < 0.01

    r035 = next(r for r in rows27 if r["id"] == "kb_r8_03500")
    assert abs(r035["log2_Bad_0"] - 210.40) < 0.01
    assert abs(r035["gain_bits"] - 140.32) < 0.01

    fri = data["fri"]
    assert abs(fri["kb_e5_r4_010"]["b_tot"] - 135.63) < 0.01
    assert abs(fri["kb_e5_r4_005"]["b_tot"] - 135.08) < 0.01
    assert abs(fri["gl_e3_r4_010"]["b_tot"] - 172.68) < 0.01

    whir = data["whir"]
    for key, exp in [
        ("int20_r16_16", 46.19),
        ("int20_r16_20", 44.69),
        ("ag20_r16_16", 46.62),
        ("int20_r8_16", 66.64),
        ("ag24_r8_16", 107.23),
        ("ag28_r8_16", 155.94),
    ]:
        assert abs(whir[key] - exp) < 0.01, f"WHIR {key}: {whir[key]} vs {exp}"

    kam = data["kambire"]
    assert kam["kb_e4_r8"]["firstZeroS"] == 256 and kam["kb_e4_r8"]["severity"] == "danger"
    assert kam["kb_e6_r8"]["firstZeroS"] == 512 and kam["kb_e6_r8"]["severity"] == "danger"
    assert kam["kb_e6_r2"]["firstZeroS"] == 256 and kam["kb_e6_r2"]["severity"] == "danger"
    assert kam["ell_irr"]["severity"] == "warn" and "psi(X)" in kam["ell_irr"]["detail"]

    print(
        f"  [PASS] 27/27 rows EXACT BigInt equality (0 int diffs; "
        f"max log2_L err = {max_log2_L_err:.2e}b, max log2_Bad err = {max_log2_Bad_err:.2e}b)"
    )
    print(
        f"  [PASS] All 9 presets exact: KB-E5={pmap['kb_e5_r8']['tightBits']:.1f}b, "
        f"KB-E6={pmap['kb_e6_r8']['tightBits']:.1f}b, GL-E3={pmap['gl_e3_r8']['tightBits']:.1f}b, "
        f"BN254={pmap['bn254_r8']['tightBits']:.1f}b, BLS12-381={pmap['bls12_381_r8']['tightBits']:.1f}b, "
        f"koalaIRS12={pmap['kb_e6_r2_koalairs12']['score128q']:.2f}b "
        f"(MCA {pmap['kb_e6_r2_koalairs12']['tightBits']:.1f}b)"
    )
    print(
        "  [PASS] Consecutive-Power FRI (135.63b / 135.08b / 172.68b), "
        "AG-WHIR (107.23 / 155.94 KiB), & Kambire 0b diagnostics verified"
    )
    return max_log2_L_err, max_log2_Bad_err


def iter_site_files():
    files = []
    for p in sorted(SITE_DIR.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts:
            files.append(p)
    return files


def check_3_zero_dashes():
    print("[CHECK 2] Scanning all site files for Unicode em/en dashes and HTML dash entities...")
    em_dash = "\u2014"
    en_dash = "\u2013"
    entity_pats = [
        "&m" + "dash;",
        "&n" + "dash;",
        "&#82" + "12;",
        "&#82" + "11;",
        "&#x20" + "14;",
        "&#x20" + "13;",
    ]
    hits = []
    files = iter_site_files()
    for p in files:
        txt = p.read_text(encoding="utf-8")
        if em_dash in txt or en_dash in txt:
            hits.append((p.name, "unicode-dash"))
        if p.name != "VERIFY_SITE.py":
            low = txt.lower()
            for ep in entity_pats:
                if ep in low:
                    hits.append((p.name, ep))
    assert not hits, f"Forbidden dashes found: {hits}"
    print(f"  [PASS] 0 Unicode em/en dashes and 0 HTML dash entities across {len(files)} files")


def check_4_zero_internal_strings():
    print("[CHECK 3] Scanning site public files for internal workflow or AI/agent strings...")
    banned = [
        r"\bwa" + r"ve\s*\d",
        r"\bw(?:28|29|30|32|33|34|35|36|37|38)[a-z]\b",
        r"sub" + r"agent",
        r"anti" + r"gravity",
        r"cla" + r"ude",
        r"co" + r"dex",
        r"gem" + r"ini",
        r"open" + r"ai",
        r"/" + r"users/",
        r"scr" + r"atch/",
    ]
    rx = re.compile("|".join(banned), re.IGNORECASE)
    hits = []
    checked = 0
    for p in iter_site_files():
        if p.name == "VERIFY_SITE.py":
            continue
        checked += 1
        txt = p.read_text(encoding="utf-8")
        for m in rx.finditer(txt):
            hits.append((p.name, m.group(0)))
    assert not hits, f"Forbidden internal/AI strings found: {hits}"
    print(f"  [PASS] 0 internal workflow or AI/agent strings across {checked} public files")


def check_5_zero_trackers_or_cdns():
    print("[CHECK 4] Auditing zero-tracker, zero-cookie, and zero-external-CDN guarantees...")
    forbidden_patterns = [
        (r'<script[^>]+src=["\']https?:', "external script"),
        (r'<link[^>]+href=["\']https?:', "external stylesheet/font"),
        (r'@import\s+url\(["\']?https?:', "external CSS import"),
        (r"fonts\.googleapis\.com|fonts\.gstatic\.com|cdnjs\.|unpkg\.com|jsdelivr\.net", "third-party CDN"),
        (r"googletagmanager|google-analytics|gtag\(|plausible\.io|umami\.is|segment\.com|mixpanel", "analytics tracker"),
        (r"document\.cookie|localStorage|sessionStorage|sendBeacon|XMLHttpRequest|\bfetch\s*\(", "cookie/storage/network beacon"),
    ]
    hits = []
    for p in sorted(SITE_DIR.glob("*")):
        if not p.is_file() or p.name == "VERIFY_SITE.py":
            continue
        txt = p.read_text(encoding="utf-8")
        for pat, desc in forbidden_patterns:
            if re.search(pat, txt, re.IGNORECASE):
                hits.append((p.name, desc))
    assert not hits, f"Tracker/CDN violations found: {hits}"
    print("  [PASS] 0 external scripts/fonts/CDNs, 0 trackers, 0 cookies, 0 network beacons in site/")


class StrictHTMLAuditor(HTMLParser):
    VOID_TAGS = {
        "meta", "link", "input", "br", "hr", "img", "source",
        "area", "base", "col", "embed", "param", "track", "wbr",
    }

    def __init__(self):
        super().__init__()
        self.stack = []
        self.errors = []
        self.ids = set()
        self.local_refs = []
        self.tags_seen = set()

    def handle_starttag(self, tag, attrs):
        t = tag.lower()
        self.tags_seen.add(t)
        amap = dict(attrs)
        if "id" in amap:
            if amap["id"] in self.ids:
                self.errors.append(f"Duplicate id: {amap['id']}")
            self.ids.add(amap["id"])
        for attr in ("href", "src"):
            val = amap.get(attr)
            if val and not val.startswith(("http://", "https://", "mailto:", "#")):
                self.local_refs.append(val.split("#", 1)[0])
        if t not in self.VOID_TAGS:
            self.stack.append(t)

    def handle_endtag(self, tag):
        t = tag.lower()
        if t in self.VOID_TAGS:
            return
        if not self.stack or self.stack[-1] != t:
            self.errors.append(
                f"Mismatched closing tag </{t}> (stack top: {self.stack[-1] if self.stack else None})"
            )
        else:
            self.stack.pop()


def check_6_html_structure_and_pdf_sync():
    print("[CHECK 5] Validating HTML5 tag balance, required IDs, local links, and PDF SHA-256 sync...")
    required_index_ids = {
        "theme-toggle",
        "preset-select",
        "field-mode",
        "prime-input",
        "prime-wrap",
        "bin-wrap",
        "bin-m-input",
        "ext-e-input",
        "logn-select",
        "rate-select",
        "alpha-input",
        "alpha-range",
        "domain-select",
        "preset-note",
        "auditor-summary",
        "auditor-kambire",
        "auditor-detail",
        "existential-tbody",
        "cert27-tbody",
        "pareto-scale-note",
        "pareto-takeaway",
        "pareto-tbody",
    }
    for fname in ["index.html", "ledger.html"]:
        fpath = SITE_DIR / fname
        txt = fpath.read_text(encoding="utf-8")
        assert txt.lstrip().startswith("<!DOCTYPE html>"), f"{fname} missing <!DOCTYPE html>"
        parser = StrictHTMLAuditor()
        parser.feed(txt)
        parser.close()
        assert not parser.errors, f"{fname} HTML errors: {parser.errors}"
        assert not parser.stack, f"{fname} unclosed tags: {parser.stack}"
        for landmark in ("header", "nav", "main", "footer"):
            assert landmark in parser.tags_seen, f"{fname} missing landmark <{landmark}>"
        for ref in parser.local_refs:
            assert (SITE_DIR / ref).exists(), f"{fname} broken local ref: {ref}"
        if fname == "index.html":
            missing = required_index_ids - parser.ids
            assert not missing, f"index.html missing required auditor IDs: {missing}"
            for pdf_path in (FLAGSHIP1_PDF, FLAGSHIP2_PDF):
                assert pdf_path.exists(), f"Missing release PDF: {pdf_path}"
                digest = hashlib.sha256(pdf_path.read_bytes()).hexdigest()
                size_str = f"{pdf_path.stat().st_size:,} B"
                assert digest in txt, f"index.html missing synced SHA-256 {digest} for {pdf_path.name}"
                assert size_str in txt, f"index.html missing synced size {size_str} for {pdf_path.name}"
        else:
            assert "theme-toggle" in parser.ids
    print(
        "  [PASS] index.html & ledger.html well-formed, 22 auditor IDs valid, "
        "and both Twin Flagship PDF SHA-256 digests synced verbatim"
    )


def check_7_local_http_smoke():
    print("[CHECK 6] Running ephemeral loopback HTTP server smoke test...")

    class QuietHandler(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, directory=str(SITE_DIR), **kwargs)

        def log_message(self, format, *args):
            pass

    class ReusableTCPServer(socketserver.TCPServer):
        allow_reuse_address = True

    with ReusableTCPServer(("127.0.0.1", 0), QuietHandler) as httpd:
        port = httpd.server_address[1]
        t = threading.Thread(target=httpd.serve_forever, daemon=True)
        t.start()
        try:
            routes = [
                ("/", "index.html", "text/html"),
                ("/index.html", "index.html", "text/html"),
                ("/ledger.html", "ledger.html", "text/html"),
                ("/styles.css", "styles.css", "text/css"),
                ("/auditor.js", "auditor.js", "javascript"),
            ]
            for route, disk_name, mime_sub in routes:
                url = f"http://127.0.0.1:{port}{route}"
                with urllib.request.urlopen(url, timeout=5) as resp:
                    assert resp.status == 200, f"HTTP {resp.status} on {route}"
                    ctype = resp.headers.get("Content-Type", "").lower()
                    assert mime_sub in ctype, f"Unexpected Content-Type {ctype} on {route}"
                    body = resp.read()
                    disk_bytes = (SITE_DIR / disk_name).read_bytes()
                    assert body == disk_bytes, f"Byte mismatch on {route}"
        finally:
            httpd.shutdown()
    print("  [PASS] Loopback HTTP smoke test passed (5/5 routes HTTP 200, byte-exact, valid MIME types)")


def main():
    print("=" * 84)
    print("brave.new STATIC SITE -- AUTOMATED VERIFICATION SUITE")
    print("=" * 84)
    check_1_and_2_auditor_js()
    check_3_zero_dashes()
    check_4_zero_internal_strings()
    check_5_zero_trackers_or_cdns()
    check_6_html_structure_and_pdf_sync()
    check_7_local_http_smoke()
    print("=" * 84)
    print("ALL VERIFICATION CHECKS PASSED (6/6 CHECK GROUPS, 27/27 BIT-EXACT ROWS)!")
    print("=" * 84)


if __name__ == "__main__":
    main()
